// wasm/main.c - Emscripten WebAssembly entry points for CHAPRO
//
// Exposes:
//   - wasm_process_icmp: 4th-order complex gammatone filterbank (ciirfb/dciirfb) + ICMP
//   - wasm_process_wdrc: 8-band real IIR filterbank (iirfb) + WDRC/AGC

#include <math.h>
#include <stdlib.h>
#include "chapro.h"

/*
 * Compute frequency-dependent gain shaping multiplier for presets:
 *   profile 0 = Flat
 *   profile 1 = Mild sloping high-frequency loss
 *   profile 2 = Moderate sloping high-frequency loss
 */
static double
profile_gain_db(double freq_hz, double base_gain_db, int profile)
{
    double t;
    if (profile == 0 || base_gain_db <= 0.0) {
        return base_gain_db;
    }
    /* Smooth log-frequency ramp from 500 Hz (0.0) to 4000 Hz (1.0) */
    if (freq_hz <= 500.0) {
        t = 0.0;
    } else if (freq_hz >= 4000.0) {
        t = 1.0;
    } else {
        t = log2(freq_hz / 500.0) / 3.0;
    }
    if (profile == 1) {
        return base_gain_db * (0.35 + 0.65 * t);
    }
    /* profile 2: moderate sloping */
    {
        double g = base_gain_db * (0.20 + 1.15 * t);
        return (g > 60.0) ? 60.0 : g;
    }
}

static void
init_gammatone_bands(CHA_CLS *cls, double sr, int nm, int po)
{
    double fmid = 1000.0;
    double lfbw = fmid / nm;
    int nh = (int) floor(log2(sr / 2000.0) * po);
    int nc = nh + nm;
    int i;

    if (nc < nm) {
        nc = nm;
    }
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
init_compression_curve(CHA_CLS *cls, double max_gain_db, int profile)
{
    int k;

    cls->cm = 1;
    for (k = 0; k < cls->nc; k++) {
        double gcs = profile_gain_db(cls->fc[k], max_gain_db, profile);
        cls->Lcs[k] = 0.0;
        cls->Lcm[k] = 50.0;
        cls->Lce[k] = 100.0;
        cls->Lmx[k] = 120.0;
        cls->Gcs[k] = gcs;
        cls->Gcm[k] = gcs * 0.5;
        cls->Gce[k] = 0.0;
        cls->Gmx[k] = 90.0;
    }
}

/*
 * Process a 1-D mono float32 waveform through CHAPRO's 4th-order complex
 * gammatone filterbank (ciirfb or double-precision dciirfb) followed by
 * instantaneous compression (icmp).
 *
 * Returns the number of filterbank channels (> 0) on success, or <= 0 on error.
 */
int
wasm_process_icmp(
    const float *in,
    float *out,
    int n,
    double sr,
    double input_spl,
    double max_gain_db,
    double target_delay_ms,
    int downsample,
    int use_double_fb,
    int profile
) {
    static const double ref_pa = 2e-5;
    static const int cs = 32;
    static const int nm = 5;
    static const int po = 3;
    static const int no = 4;

    void *cp[NPTR] = {0};
    CHA_CLS cls = {0};
    float z[CLS_MXCH * 8] = {0};
    float p[CLS_MXCH * 8] = {0};
    float g[CLS_MXCH * 2] = {0};
    int d[CLS_MXCH] = {0};
    float *xin = NULL;
    float *yout = NULL;
    double sum_sq = 0.0;
    double rms, target_rms_pa, scale_to_pa;
    int npad, nchunks, i;

    if (!in || !out || n <= 0 || sr <= 2000.0) {
        return -1;
    }
    if (downsample < 1) {
        downsample = 1;
    }
    if (target_delay_ms < 0.5) {
        target_delay_ms = 0.5;
    }

    init_gammatone_bands(&cls, sr, nm, po);
    init_compression_curve(&cls, max_gain_db, profile);

    cha_ciirfb_design(z, p, g, d, cls.nc, cls.fc, cls.bw, sr, target_delay_ms);
    if (use_double_fb) {
        cha_dciirfb_prepare(cp, z, p, g, d, cls.nc, no, sr, cs);
    } else {
        cha_ciirfb_prepare(cp, z, p, g, d, cls.nc, no, sr, cs);
    }
    cha_icmp_prepare(cp, &cls, sr, ref_pa, downsample);

    npad = ((n + cs - 1) / cs) * cs;
    xin = (float *) calloc((size_t) npad, sizeof(float));
    yout = (float *) calloc((size_t) npad, sizeof(float));
    if (!xin || !yout) {
        free(xin);
        free(yout);
        cha_cleanup(cp);
        return -2;
    }

    for (i = 0; i < n; i++) {
        double v = in[i];
        sum_sq += v * v;
    }
    rms = sqrt(sum_sq / (double) n);
    if (rms < 1e-12) {
        for (i = 0; i < n; i++) {
            out[i] = 0.0f;
        }
        free(xin);
        free(yout);
        cha_cleanup(cp);
        return cls.nc;
    }

    target_rms_pa = ref_pa * pow(10.0, input_spl / 20.0);
    scale_to_pa = target_rms_pa / rms;

    for (i = 0; i < n; i++) {
        xin[i] = (float) (in[i] * scale_to_pa);
    }

    nchunks = npad / cs;
    for (i = 0; i < nchunks; i++) {
        float *cb = CHA_CB;
        if (use_double_fb) {
            cha_dciirfb_analyze(cp, xin + i * cs, cb, cs);
            cha_icmp_process(cp, cb, cb, cs);
            cha_dciirfb_synthesize(cp, cb, yout + i * cs, cs);
        } else {
            cha_ciirfb_analyze(cp, xin + i * cs, cb, cs);
            cha_icmp_process(cp, cb, cb, cs);
            cha_ciirfb_synthesize(cp, cb, yout + i * cs, cs);
        }
    }

    for (i = 0; i < n; i++) {
        out[i] = (float) (yout[i] / scale_to_pa);
    }

    free(xin);
    free(yout);
    cha_cleanup(cp);
    return cls.nc;
}

/*
 * Process a 1-D mono float32 waveform through CHAPRO's 8-channel real IIR
 * filterbank (iirfb) followed by multi-channel WDRC/AGC (agc).
 *
 * Returns the number of filterbank channels (> 0) on success, or <= 0 on error.
 */
int
wasm_process_wdrc(
    const float *in,
    float *out,
    int n,
    double sr,
    double input_spl,
    double max_gain_db,
    double attack_ms,
    double release_ms,
    double cr,
    int profile
) {
    static const int cs = 32;
    static const int nz = 4;
    static const double td_ms = 2.5;
    static const double maxdB = 119.0;
    static const double cross_ref[7] = {
        317.1666, 502.9734, 797.6319, 1264.9, 2005.9, 3181.1, 5044.7
    };
    static const double band_fc[8] = {
        220.0, 400.0, 635.0, 1005.0, 1595.0, 2525.0, 4005.0, 6500.0
    };

    void *cp[NPTR] = {0};
    CHA_DSL dsl = {0};
    CHA_WDRC agc = {0};
    float z[64] = {0}, p[64] = {0}, g[16] = {0};
    int d[16] = {0};
    float *xin = NULL;
    float *yout = NULL;
    float tmp[32];
    float cb[32 * 8 * 2];
    double sum_sq = 0.0;
    double rms, target_rms, scale;
    int nc, npad, nchunks, i, k;

    if (!in || !out || n <= 0 || sr <= 2000.0) {
        return -1;
    }
    if (attack_ms < 0.5) attack_ms = 0.5;
    if (release_ms < 5.0) release_ms = 5.0;
    if (cr < 1.0) cr = 1.0;

    /* Select crossovers strictly below 0.45 * sr */
    nc = 1;
    for (k = 0; k < 7; k++) {
        if (cross_ref[k] < 0.45 * sr) {
            dsl.cross_freq[nc - 1] = cross_ref[k];
            nc++;
        }
    }

    dsl.attack = attack_ms;
    dsl.release = release_ms;
    dsl.maxdB = maxdB;
    dsl.ear = 0;
    dsl.nchannel = nc;
    for (k = 0; k < nc; k++) {
        double g_tk = profile_gain_db(band_fc[k], max_gain_db, profile);
        dsl.tkgain[k] = g_tk;
        dsl.cr[k] = cr;
        dsl.tk[k] = 30.0;
        dsl.bolt[k] = 105.0;
    }

    agc.attack = 1.0;
    agc.release = 50.0;
    agc.fs = sr;
    agc.maxdB = maxdB;
    agc.tkgain = 0.0;
    agc.tk = 105.0;
    agc.cr = 10.0;
    agc.bolt = 105.0;
    agc.td = td_ms;
    agc.nz = nz;
    agc.nw = 256;
    agc.wt = 0;

    cha_iirfb_design(z, p, g, d, dsl.cross_freq, nc, nz, sr, td_ms);
    cha_iirfb_prepare(cp, z, p, g, d, nc, nz, sr, cs);
    cha_agc_prepare(cp, &dsl, &agc);

    npad = ((n + cs - 1) / cs) * cs;
    xin = (float *) calloc((size_t) npad, sizeof(float));
    yout = (float *) calloc((size_t) npad, sizeof(float));
    if (!xin || !yout) {
        free(xin);
        free(yout);
        cha_cleanup(cp);
        return -2;
    }

    for (i = 0; i < n; i++) {
        double v = in[i];
        sum_sq += v * v;
    }
    rms = sqrt(sum_sq / (double) n);
    if (rms < 1e-12) {
        for (i = 0; i < n; i++) {
            out[i] = 0.0f;
        }
        free(xin);
        free(yout);
        cha_cleanup(cp);
        return nc;
    }

    target_rms = pow(10.0, (input_spl - maxdB) / 20.0);
    scale = target_rms / rms;

    for (i = 0; i < n; i++) {
        xin[i] = (float) (in[i] * scale);
    }

    nchunks = npad / cs;
    for (i = 0; i < nchunks; i++) {
        cha_agc_input(cp, xin + i * cs, tmp, cs);
        cha_iirfb_analyze(cp, tmp, cb, cs);
        cha_agc_channel(cp, cb, cb, cs);
        cha_iirfb_synthesize(cp, cb, tmp, cs);
        cha_agc_output(cp, tmp, yout + i * cs, cs);
    }

    for (i = 0; i < n; i++) {
        out[i] = (float) (yout[i] / scale);
    }

    free(xin);
    free(yout);
    cha_cleanup(cp);
    return nc;
}

int
main(void)
{
    return 0;
}
