// wasm/main.c - Emscripten WebAssembly entry points for CHAPRO
//
// Exposes Gammatone filterbank (ciirfb / dciirfb) + instantaneous compression (icmp)
// for client-side browser audio processing.

#include <math.h>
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

/*
 * Process a 1-D mono float32 waveform through CHAPRO's 4th-order complex
 * gammatone filterbank (ciirfb or double-precision dciirfb) followed by
 * instantaneous compression (icmp).
 *
 * The input buffer is calibrated to `input_spl` dB SPL (re 20 uPa) prior to
 * compression, then converted back using the same calibration factor so
 * relative gain is preserved in normalized float units.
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
    int use_double_fb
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
    init_compression_curve(&cls, max_gain_db);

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

int
main(void)
{
    return 0;
}
