// examples/icmp_demo.c - Standalone gammatone filterbank + instantaneous compression example
//
// Demonstrates and verifies the CHAPRO complex IIR gammatone filterbank
// (both single-precision ciirfb and double-precision dciirfb) followed by
// instantaneous compression (icmp) with no external sigpro/arsc dependencies.

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "chapro.h"

static void
init_gammatone_bands(CHA_CLS *cls, double sr, int nm, int po)
{
    double fmid = 1000.0;
    double lfbw = fmid / nm;
    int nh = (int) floor(log2(sr / 2000.0) * po);
    int nc = nh + nm;
    int i;

    if (nc > CLS_MXCH) {
        nc = CLS_MXCH;
    }
    cls->nc = nc;
    for (i = 0; i < (nm - 1); i++) {
        cls->fc[i] = lfbw * (i + 1);
        cls->bw[i] = lfbw;
    }
    cls->fc[nm - 1] = fmid;
    cls->bw[nm - 1] = fmid * (pow(2.0, 0.5 / po) - (nm - 0.5) / nm);
    for (i = nm; i < nc; i++) {
        cls->fc[i] = fmid * pow(2.0, (i - nm + 1.0) / po);
        cls->bw[i] = fmid * (pow(2.0, (i - nm + 1.5) / po) - pow(2.0, (i - nm + 0.5) / po));
    }
}

static void
init_compression_curve(CHA_CLS *cls, double max_gain_db)
{
    int k;

    cls->cm = 1;
    for (k = 0; k < cls->nc; k++) {
        cls->Lcs[k] = 0.0;
        cls->Lcm[k] = 50.0;
        cls->Lce[k] = 100.0;
        cls->Lmx[k] = 120.0;
        cls->Gcs[k] = max_gain_db;
        cls->Gcm[k] = max_gain_db * 0.5;
        cls->Gce[k] = 0.0;
        cls->Gmx[k] = 90.0;
    }
}

static double
rms_db_spl(const float *x, int start, int count, double ref_pa)
{
    double sum = 0.0;
    int i;

    for (i = start; i < start + count; i++) {
        double v = x[i];
        sum += v * v;
    }
    double rms = sqrt(sum / count);
    return 20.0 * log10((rms > 1e-20 ? rms : 1e-20) / ref_pa);
}

static int
run_tone_test(
    double sr,
    int cs,
    int ds,
    double max_gain_db,
    double input_spl_db,
    int use_double_fb,
    float *out_buf,
    int nsamp,
    double *out_spl_db
) {
    static const double ref_pa = 2e-5;
    static const double gd_ms = 4.0;
    static const int nm = 5;
    static const int po = 3;
    static const int no = 4;

    void *cp[NPTR] = {0};
    CHA_CLS cls = {0};
    float z[CLS_MXCH * 8] = {0};
    float p[CLS_MXCH * 8] = {0};
    float g[CLS_MXCH * 2] = {0};
    int d[CLS_MXCH] = {0};
    float *x;
    float *y;
    int i, nchunks;
    double amp_rms, amp_pk, freq = 1000.0;

    init_gammatone_bands(&cls, sr, nm, po);
    init_compression_curve(&cls, max_gain_db);

    cha_ciirfb_design(z, p, g, d, cls.nc, cls.fc, cls.bw, sr, gd_ms);
    if (use_double_fb) {
        cha_dciirfb_prepare(cp, z, p, g, d, cls.nc, no, sr, cs);
    } else {
        cha_ciirfb_prepare(cp, z, p, g, d, cls.nc, no, sr, cs);
    }
    cha_icmp_prepare(cp, &cls, sr, ref_pa, ds);

    x = (float *) calloc((size_t) nsamp, sizeof(float));
    y = (float *) calloc((size_t) nsamp, sizeof(float));
    if (!x || !y) {
        free(x);
        free(y);
        cha_cleanup(cp);
        return 1;
    }

    amp_rms = ref_pa * pow(10.0, input_spl_db / 20.0);
    amp_pk = amp_rms * M_SQRT2;
    for (i = 0; i < nsamp; i++) {
        x[i] = (float) (amp_pk * sin(2.0 * M_PI * freq * i / sr));
    }

    nchunks = nsamp / cs;
    for (i = 0; i < nchunks; i++) {
        float *cb = CHA_CB;
        if (use_double_fb) {
            cha_dciirfb_analyze(cp, x + i * cs, cb, cs);
            cha_icmp_process(cp, cb, cb, cs);
            cha_dciirfb_synthesize(cp, cb, y + i * cs, cs);
        } else {
            cha_ciirfb_analyze(cp, x + i * cs, cb, cs);
            cha_icmp_process(cp, cb, cb, cs);
            cha_ciirfb_synthesize(cp, cb, y + i * cs, cs);
        }
    }

    for (i = 0; i < nsamp; i++) {
        if (!isfinite(y[i])) {
            fprintf(stderr, "FAIL: non-finite sample at index %d\n", i);
            free(x);
            free(y);
            cha_cleanup(cp);
            return 1;
        }
        if (out_buf) {
            out_buf[i] = y[i];
        }
    }

    /* Measure steady-state output SPL over the second half of the signal */
    *out_spl_db = rms_db_spl(y, nsamp / 2, nsamp / 2, ref_pa);

    free(x);
    free(y);
    cha_cleanup(cp);
    return 0;
}

int
main(void)
{
    const double sr = 24000.0;
    const int ds = 24;
    const int nsamp = 4800; /* 200 ms, divisible by both 32 and 48 */
    double out_low = 0.0, out_high = 0.0, out_double = 0.0, out_cs48 = 0.0;
    double gain_low, gain_high, max_diff = 0.0;
    float *y_cs32 = (float *) calloc((size_t) nsamp, sizeof(float));
    float *y_cs48 = (float *) calloc((size_t) nsamp, sizeof(float));
    int i;

    printf("CHAPRO Gammatone + Instantaneous Compression Demo (%s)\n", cha_version());

    if (!y_cs32 || !y_cs48) {
        fprintf(stderr, "FAIL: memory allocation failed\n");
        free(y_cs32);
        free(y_cs48);
        return 1;
    }

    if (run_tone_test(sr, 32, ds, 20.0, 40.0, 0, y_cs32, nsamp, &out_low) != 0) {
        free(y_cs32);
        free(y_cs48);
        return 1;
    }
    if (run_tone_test(sr, 32, ds, 20.0, 90.0, 0, NULL, nsamp, &out_high) != 0) {
        free(y_cs32);
        free(y_cs48);
        return 1;
    }
    if (run_tone_test(sr, 48, ds, 20.0, 40.0, 0, y_cs48, nsamp, &out_cs48) != 0) {
        free(y_cs32);
        free(y_cs48);
        return 1;
    }
    if (run_tone_test(sr, 32, ds, 20.0, 40.0, 1, NULL, nsamp, &out_double) != 0) {
        free(y_cs32);
        free(y_cs48);
        return 1;
    }

    gain_low = out_low - 40.0;
    gain_high = out_high - 90.0;

    for (i = 0; i < nsamp; i++) {
        double diff = fabs((double) y_cs32[i] - (double) y_cs48[i]);
        if (diff > max_diff) {
            max_diff = diff;
        }
    }

    printf("  40 dB SPL 1 kHz tone -> %.2f dB SPL (gain = %+.2f dB)\n", out_low, gain_low);
    printf("  90 dB SPL 1 kHz tone -> %.2f dB SPL (gain = %+.2f dB)\n", out_high, gain_high);
    printf("  Double-precision fb  -> %.2f dB SPL (delta = %.4f dB)\n", out_double, fabs(out_double - out_low));
    printf("  Chunk-size invariance (cs=32 vs cs=48): max |diff| = %.3e\n", max_diff);

    free(y_cs32);
    free(y_cs48);

    /* Verify compressive gain reduction: low-level gain should significantly exceed high-level gain */
    if (!(gain_low > 8.0 && gain_low < 16.0)) {
        fprintf(stderr, "FAIL: unexpected low-level gain %.2f dB\n", gain_low);
        return 1;
    }
    if (!(gain_high > -2.0 && gain_high < 6.0)) {
        fprintf(stderr, "FAIL: unexpected high-level gain %.2f dB\n", gain_high);
        return 1;
    }
    if ((gain_low - gain_high) < 6.0) {
        fprintf(stderr, "FAIL: insufficient compression (gain_low - gain_high = %.2f dB)\n", gain_low - gain_high);
        return 1;
    }
    if (fabs(out_double - out_low) > 0.5) {
        fprintf(stderr, "FAIL: double-precision filterbank diverged by %.4f dB\n", fabs(out_double - out_low));
        return 1;
    }
    if (max_diff > 1e-5) {
        fprintf(stderr, "FAIL: chunk-size mismatch max_diff = %.3e\n", max_diff);
        return 1;
    }

    printf("PASS: gammatone + instantaneous compression checks succeeded.\n");
    return 0;
}
