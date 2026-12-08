// examples/chapro_suite.c - Standalone multi-module verification tests for CHAPRO
//
// Exercises FIR/IIR filterbanks + WDRC/AGC, dual-instance (binaural) AFC re-entrancy,
// NFC, and SHA with zero external sigpro/arsc dependencies.

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "chapro.h"

static double
rms_db(const float *x, int start, int count)
{
    double sum = 0.0;
    int i;

    for (i = start; i < start + count; i++) {
        double v = x[i];
        sum += v * v;
    }
    double rms = sqrt(sum / count);
    return 20.0 * log10(rms > 1e-20 ? rms : 1e-20);
}

static int
check_finite(const float *x, int n, const char *label)
{
    int i;
    for (i = 0; i < n; i++) {
        if (!isfinite(x[i])) {
            fprintf(stderr, "FAIL (%s): non-finite sample at index %d\n", label, i);
            return 1;
        }
    }
    return 0;
}

static int
run_wdrc(int use_iir, double input_spl, double *out_spl)
{
    static const double sr = 24000.0;
    static const int cs = 32;
    static const int nsamp = 4800;
    static const double maxdB = 119.0;

    void *cp[NPTR] = {0};
    CHA_DSL dsl = {
        5.0, 50.0, maxdB, 0, 8,
        {317.1666, 502.9734, 797.6319, 1264.9, 2005.9, 3181.1, 5044.7},
        {15.0, 15.0, 15.0, 15.0, 15.0, 15.0, 15.0, 15.0},
        {2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0},
        {30.0, 30.0, 30.0, 30.0, 30.0, 30.0, 30.0, 30.0},
        {105.0, 105.0, 105.0, 105.0, 105.0, 105.0, 105.0, 105.0}
    };
    CHA_WDRC agc = {1.0, 50.0, sr, maxdB, 0.0, 105.0, 10.0, 105.0, 2.5, 4, 256, 0};
    float *x = (float *) calloc((size_t) nsamp, sizeof(float));
    float *y = (float *) calloc((size_t) nsamp, sizeof(float));
    float *tmp = (float *) calloc((size_t) cs, sizeof(float));
    float *cb = (float *) calloc((size_t) (cs * dsl.nchannel * 2), sizeof(float));
    int i, nk = nsamp / cs;
    double amp_pk;

    if (!x || !y || !tmp || !cb) {
        free(x); free(y); free(tmp); free(cb);
        return 1;
    }

    if (use_iir) {
        float z[64] = {0}, p[64] = {0}, g[16] = {0};
        int d[16] = {0};
        cha_iirfb_design(z, p, g, d, dsl.cross_freq, dsl.nchannel, agc.nz, sr, agc.td);
        cha_iirfb_prepare(cp, z, p, g, d, dsl.nchannel, agc.nz, sr, cs);
    } else {
        cha_firfb_prepare(cp, dsl.cross_freq, dsl.nchannel, sr, agc.nw, agc.wt, cs);
    }
    cha_agc_prepare(cp, &dsl, &agc);

    /* CHAPRO AGC uses full-scale = maxdB SPL (rms = 10^((spl - maxdB)/20)) */
    amp_pk = pow(10.0, (input_spl - maxdB) / 20.0) * M_SQRT2;
    for (i = 0; i < nsamp; i++) {
        x[i] = (float) (amp_pk * sin(2.0 * M_PI * 1000.0 * i / sr));
    }

    for (i = 0; i < nk; i++) {
        cha_agc_input(cp, x + i * cs, tmp, cs);
        if (use_iir) {
            cha_iirfb_analyze(cp, tmp, cb, cs);
            cha_agc_channel(cp, cb, cb, cs);
            cha_iirfb_synthesize(cp, cb, tmp, cs);
        } else {
            cha_firfb_analyze(cp, tmp, cb, cs);
            cha_agc_channel(cp, cb, cb, cs);
            cha_firfb_synthesize(cp, cb, tmp, cs);
        }
        cha_agc_output(cp, tmp, y + i * cs, cs);
    }

    if (check_finite(y, nsamp, use_iir ? "IIR+AGC" : "FIR+AGC") != 0) {
        free(x); free(y); free(tmp); free(cb);
        cha_cleanup(cp);
        return 1;
    }

    *out_spl = maxdB + rms_db(y, nsamp / 2, nsamp / 2);

    free(x); free(y); free(tmp); free(cb);
    cha_cleanup(cp);
    return 0;
}

static int
test_wdrc(void)
{
    double fir_lo = 0, fir_hi = 0, iir_lo = 0, iir_hi = 0;
    double fir_gain_lo, fir_gain_hi, iir_gain_lo, iir_gain_hi;

    if (run_wdrc(0, 45.0, &fir_lo) || run_wdrc(0, 85.0, &fir_hi)) return 1;
    if (run_wdrc(1, 45.0, &iir_lo) || run_wdrc(1, 85.0, &iir_hi)) return 1;

    fir_gain_lo = fir_lo - 45.0;
    fir_gain_hi = fir_hi - 85.0;
    iir_gain_lo = iir_lo - 45.0;
    iir_gain_hi = iir_hi - 85.0;

    printf("  FIR+AGC: 45 dB -> %.2f dB (%+.2f dB), 85 dB -> %.2f dB (%+.2f dB)\n",
           fir_lo, fir_gain_lo, fir_hi, fir_gain_hi);
    printf("  IIR+AGC: 45 dB -> %.2f dB (%+.2f dB), 85 dB -> %.2f dB (%+.2f dB)\n",
           iir_lo, iir_gain_lo, iir_hi, iir_gain_hi);

    if ((fir_gain_lo - fir_gain_hi) < 10.0) {
        fprintf(stderr, "FAIL: FIR+AGC compression too small (%.2f dB)\n", fir_gain_lo - fir_gain_hi);
        return 1;
    }
    if ((iir_gain_lo - iir_gain_hi) < 10.0) {
        fprintf(stderr, "FAIL: IIR+AGC compression too small (%.2f dB)\n", iir_gain_lo - iir_gain_hi);
        return 1;
    }
    /* Golden steady-state regression anchors (catch unintended gain/filterbank shifts) */
    if (fabs(fir_lo - 51.71) > 0.25 || fabs(fir_hi - 71.60) > 0.25) {
        fprintf(stderr, "FAIL: FIR+AGC golden drift (got %.2f / %.2f dB)\n", fir_lo, fir_hi);
        return 1;
    }
    if (fabs(iir_lo - 55.47) > 0.30 || fabs(iir_hi - 75.85) > 0.30) {
        fprintf(stderr, "FAIL: IIR+AGC golden drift (got %.2f / %.2f dB)\n", iir_lo, iir_hi);
        return 1;
    }
    return 0;
}

static int
test_impulse_delays(void)
{
    /* Verify exact peak-delay alignment and positive polarity for ciirfb and iirfb */
    static const double sr = 24000.0;
    static const int cs = 32;
    static const int nsamp = 512;
    int nk = nsamp / cs;
    int i, peak_ciir = 0, peak_iir = 0;
    float x[512] = {0}, y_ciir[512] = {0}, y_iir[512] = {0};
    float max_ciir = -1e9f, max_iir = -1e9f;

    x[0] = 1.0f;

    /* 1. Complex gammatone filterbank (ciirfb, target delay = 4.0 ms = 96 samples) */
    {
        void *cp[NPTR] = {0};
        double fc[CLS_MXCH] = {0}, bw[CLS_MXCH] = {0};
        float z[CLS_MXCH * 8] = {0}, p[CLS_MXCH * 8] = {0}, g[CLS_MXCH * 2] = {0};
        int d[CLS_MXCH] = {0};
        int nm = 5, po = 3, nh = (int) floor(log2(sr / 2000.0) * po);
        int nc = nm + nh;
        double lfbw = 1000.0 / nm;
        for (i = 0; i < nm - 1; i++) { fc[i] = lfbw * (i + 1); bw[i] = lfbw; }
        fc[nm - 1] = 1000.0;
        bw[nm - 1] = 1000.0 * (pow(2.0, 0.5 / po) - (nm - 0.5) / nm);
        for (i = nm; i < nc; i++) {
            fc[i] = 1000.0 * pow(2.0, (i - nm + 1.0) / po);
            bw[i] = 1000.0 * (pow(2.0, (i - nm + 1.5) / po) - pow(2.0, (i - nm + 0.5) / po));
        }
        cha_ciirfb_design(z, p, g, d, nc, fc, bw, sr, 4.0);
        cha_ciirfb_prepare(cp, z, p, g, d, nc, 4, sr, cs);
        for (i = 0; i < nk; i++) {
            float *cb = CHA_CB;
            cha_ciirfb_analyze(cp, x + i * cs, cb, cs);
            cha_ciirfb_synthesize(cp, cb, y_ciir + i * cs, cs);
        }
        cha_cleanup(cp);
    }

    /* 2. Real IIR filterbank (iirfb, target delay = 2.5 ms = 60 samples) */
    {
        void *cp[NPTR] = {0};
        double cross_freq[7] = {317.1666, 502.9734, 797.6319, 1264.9, 2005.9, 3181.1, 5044.7};
        float z[64] = {0}, p[64] = {0}, g[16] = {0};
        int d[16] = {0};
        float cb[32 * 8 * 2];
        cha_iirfb_design(z, p, g, d, cross_freq, 8, 4, sr, 2.5);
        cha_iirfb_prepare(cp, z, p, g, d, 8, 4, sr, cs);
        for (i = 0; i < nk; i++) {
            cha_iirfb_analyze(cp, x + i * cs, cb, cs);
            cha_iirfb_synthesize(cp, cb, y_iir + i * cs, cs);
        }
        cha_cleanup(cp);
    }

    for (i = 0; i < nsamp; i++) {
        if (y_ciir[i] > max_ciir) { max_ciir = y_ciir[i]; peak_ciir = i; }
        if (y_iir[i]  > max_iir)  { max_iir  = y_iir[i];  peak_iir  = i; }
    }

    printf("  Impulse peak alignment: ciirfb idx=%d (val=%.3f), iirfb idx=%d (val=%.3f)\n",
           peak_ciir, max_ciir, peak_iir, max_iir);

    if (abs(peak_ciir - 96) > 1 || max_ciir < 0.5f) {
        fprintf(stderr, "FAIL: ciirfb impulse peak drift (idx=%d, val=%.3f)\n", peak_ciir, max_ciir);
        return 1;
    }
    if (abs(peak_iir - 60) > 1 || max_iir < 0.5f) {
        fprintf(stderr, "FAIL: iirfb impulse peak drift (idx=%d, val=%.3f)\n", peak_iir, max_iir);
        return 1;
    }
    return 0;
}

static void
init_afc_instance(CHA_PTR cp, CHA_AFC *afc, double fbg)
{
    memset(afc, 0, sizeof(*afc));
    afc->afl = 42;
    afc->wfl = 9;
    afc->pfl = 20;
    afc->rho = 0.007513830;
    afc->eps = 0.000931434;
    afc->mu  = 0.004664711;
    afc->alf = 0.000010595;
    afc->pup = 8;
    afc->hdel = 0;
    afc->fbg = fbg;
    afc->sqm = 0;
    afc->nqm = 0;
    cha_afc_prepare(cp, afc);
}

static int
test_afc_reentrancy(void)
{
    static const double sr = 24000.0;
    static const int cs = 32;
    static const int nsamp = 2560;
    int nk = nsamp / cs;
    int i;

    void *cp_a[NPTR] = {0}, *cp_b[NPTR] = {0};
    void *cp_a_ref[NPTR] = {0}, *cp_b_ref[NPTR] = {0};
    CHA_AFC afc_a, afc_b, afc_a_ref, afc_b_ref;
    float *xa = (float *) calloc((size_t) nsamp, sizeof(float));
    float *xb = (float *) calloc((size_t) nsamp, sizeof(float));
    float *ya = (float *) calloc((size_t) nsamp, sizeof(float));
    float *yb = (float *) calloc((size_t) nsamp, sizeof(float));
    float *ya_ref = (float *) calloc((size_t) nsamp, sizeof(float));
    float *yb_ref = (float *) calloc((size_t) nsamp, sizeof(float));
    double max_diff_a = 0.0, max_diff_b = 0.0;

    if (!xa || !xb || !ya || !yb || !ya_ref || !yb_ref) {
        free(xa); free(xb); free(ya); free(yb); free(ya_ref); free(yb_ref);
        return 1;
    }

    for (i = 0; i < nsamp; i++) {
        xa[i] = (float) (0.05 * sin(2.0 * M_PI * 1000.0 * i / sr));
        xb[i] = (float) (0.08 * sin(2.0 * M_PI * 2300.0 * i / sr));
    }

    /* Reference sequential runs */
    init_afc_instance(cp_a_ref, &afc_a_ref, 0.5);
    for (i = 0; i < nk; i++) {
        cha_afc_input(cp_a_ref, xa + i * cs, ya_ref + i * cs, cs);
        cha_afc_output(cp_a_ref, ya_ref + i * cs, cs);
    }
    cha_cleanup(cp_a_ref);

    init_afc_instance(cp_b_ref, &afc_b_ref, 0.8);
    for (i = 0; i < nk; i++) {
        cha_afc_input(cp_b_ref, xb + i * cs, yb_ref + i * cs, cs);
        cha_afc_output(cp_b_ref, yb_ref + i * cs, cs);
    }
    cha_cleanup(cp_b_ref);

    /* Interleaved binaural runs (two active CHA_PTR instances simultaneously) */
    init_afc_instance(cp_a, &afc_a, 0.5);
    init_afc_instance(cp_b, &afc_b, 0.8);
    for (i = 0; i < nk; i++) {
        cha_afc_input(cp_a, xa + i * cs, ya + i * cs, cs);
        cha_afc_input(cp_b, xb + i * cs, yb + i * cs, cs);
        cha_afc_output(cp_a, ya + i * cs, cs);
        cha_afc_output(cp_b, yb + i * cs, cs);
    }
    cha_cleanup(cp_a);
    cha_cleanup(cp_b);

    if (check_finite(ya, nsamp, "AFC-A") || check_finite(yb, nsamp, "AFC-B")) {
        free(xa); free(xb); free(ya); free(yb); free(ya_ref); free(yb_ref);
        return 1;
    }

    for (i = 0; i < nsamp; i++) {
        double da = fabs((double) ya[i] - (double) ya_ref[i]);
        double db = fabs((double) yb[i] - (double) yb_ref[i]);
        if (da > max_diff_a) max_diff_a = da;
        if (db > max_diff_b) max_diff_b = db;
    }

    printf("  AFC binaural re-entrancy: max |diff_A| = %.3e, max |diff_B| = %.3e\n",
           max_diff_a, max_diff_b);

    free(xa); free(xb); free(ya); free(yb); free(ya_ref); free(yb_ref);

    if (max_diff_a > 0.0 || max_diff_b > 0.0) {
        fprintf(stderr, "FAIL: AFC dual-instance state leakage detected\n");
        return 1;
    }
    return 0;
}

static int
test_nfc_and_sha(void)
{
    static const double sr = 24000.0;
    static const int cs = 32;
    static const int nsamp = 2048;
    int nk = nsamp / cs;
    int i;

    float *x = (float *) calloc((size_t) nsamp, sizeof(float));
    float *y_nfc = (float *) calloc((size_t) nsamp, sizeof(float));
    float *y_sha = (float *) calloc((size_t) nsamp, sizeof(float));
    void *cp_nfc[NPTR] = {0};
    void *cp_sha[NPTR] = {0};
    CHA_NFC nfc = {0};
    CHA_SHA sha = {0};

    if (!x || !y_nfc || !y_sha) {
        free(x); free(y_nfc); free(y_sha);
        return 1;
    }

    for (i = 0; i < nsamp; i++) {
        x[i] = (float) (0.05 * sin(2.0 * M_PI * 1000.0 * i / sr));
    }

    nfc.cs = cs;
    nfc.nw = 128;
    nfc.wt = 0;
    nfc.sr = sr;
    nfc.lbf = 1500.0;
    nfc.ubf = 6000.0;
    cha_nfc_prepare(cp_nfc, &nfc);
    for (i = 0; i < nk; i++) {
        cha_nfc_process(cp_nfc, x + i * cs, y_nfc + i * cs, cs);
    }
    cha_cleanup(cp_nfc);

    sha.cs = cs;
    sha.nw = 128;
    sha.wt = 0;
    sha.sr = sr;
    sha.ref = 2e-5;
    sha.Gmax = 20.0;
    sha.Lmax = 105.0;
    sha.Lckp = 40.0;
    sha.Lekp = 10.0;
    sha.xr = 1;
    sha.hbw = 0;
    cha_sha_prepare(cp_sha, &sha);
    for (i = 0; i < nk; i++) {
        cha_sha_process(cp_sha, x + i * cs, y_sha + i * cs, cs);
    }
    cha_cleanup(cp_sha);

    if (check_finite(y_nfc, nsamp, "NFC") || check_finite(y_sha, nsamp, "SHA")) {
        free(x); free(y_nfc); free(y_sha);
        return 1;
    }

    double nfc_db = rms_db(y_nfc, nsamp / 2, nsamp / 2);
    double sha_db = rms_db(y_sha, nsamp / 2, nsamp / 2);
    printf("  NFC output RMS = %.2f dB, SHA output RMS = %.2f dB\n", nfc_db, sha_db);

    free(x); free(y_nfc); free(y_sha);

    if (nfc_db < -60.0 || sha_db < -60.0) {
        fprintf(stderr, "FAIL: unexpected silent NFC/SHA output\n");
        return 1;
    }
    return 0;
}

int
main(void)
{
    printf("CHAPRO Multi-Module Verification Suite (%s)\n", cha_version());
    if (test_impulse_delays() != 0) return 1;
    if (test_wdrc() != 0) return 1;
    if (test_afc_reentrancy() != 0) return 1;
    if (test_nfc_and_sha() != 0) return 1;
    printf("PASS: all CHAPRO multi-module checks succeeded.\n");
    return 0;
}
