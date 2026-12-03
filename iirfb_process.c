// iirfb_process.c - IIR-filterbank processing functions

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include "chapro.h"

/***********************************************************/

static __inline void
filter_sos(float *x, float *y, int cs, float *coef, float *hist, int nsos)
{
#ifdef ARM_DSP
    struct {int nsos; float *hist; float *coef;} S = {nsos, hist, coef};
    arm_biquad_cascade_df1_f32(&S, x, y, cs);
#else
    float b0, b1, b2, a1, a2, x0, x1, x2, y0, y1, y2;
    int i, j;

    for (j = 0; j < nsos; j++) {
        b0 = *coef++;
        b1 = *coef++;
        b2 = *coef++;
        a1 = *coef++;
        a2 = *coef++;
        x1 = hist[0];
        x2 = hist[1];
        y1 = hist[2];
        y2 = hist[3];
        for (i = 0; i < cs; i++) {
            x0 = j ? y[i] : x[i];
            y0 = b0 * x0 + b1 * x1 + b2 * x2 + a1 * y1 + a2 * y2;
            x2 = x1;
            x1 = x0;
            y2 = y1;
            y1 = y0;
            y[i] = y0;
        }
        *hist++ = x1;
        *hist++ = x2;
        *hist++ = y1;
        *hist++ = y2;
    }
#endif // ARM_DSP
}

/***********************************************************/

// IIR-filterbank analysis
FUNC(void)
cha_iirfb_analyze(CHA_PTR cp, float *x, float *y, int cs)
{
    float   *bb, *xx, *yk, *yd, *bk, *zk, *zz;
    int     dk, i, k, m, w, r, idx0, nc, nn, nz, op, ncoef, nhist, *dd;

    bb = (float *) cp[_bb];
    dd = (int *) cp[_dd];
    zz = (float *) cp[_zz];
    yd = (float *) cp[_yd];
    xx = (float *) cp[_xx];
    nc = CHA_IVAR[_nc];
    op = CHA_IVAR[_op];
    nn = CHA_IVAR[_nn];
    idx0 = CHA_IVAR[_iir_idx];
    nz = op - 1;
    nhist = 2 * nz;
    ncoef = 5 * (nz / 2);
    memcpy(xx, x, cs * sizeof(float)); // input buffer
    /* loop over filterbank channel */
    for (k = 0; k < nc; k++) {
        yk = y + k * cs;
        bk = bb + k * ncoef;
        zk = zz + k * nhist;
        filter_sos(xx, yk, cs, bk, zk, nz / 2);
        /* delay via circular buffer */
        if (nn > 0) {
            m = k * nn;
            dk = dd[k];
            w = idx0;
            for (i = 0; i < cs; i++) {
                yd[m + w] = yk[i];
                r = w - dk;
                if (r < 0) {
                    r += nn;
                }
                yk[i] = yd[m + r];
                if (++w >= nn) {
                    w = 0;
                }
            }
        }
    }
    if (nn > 0) {
        CHA_IVAR[_iir_idx] = (idx0 + cs) % nn;
    }
}

// IIR-filterbank synthesis
FUNC(void)
cha_iirfb_synthesize(CHA_PTR cp, float *x, float *y, int cs)
{
    float   xsum;
    int     i, k, nc;

    nc = CHA_IVAR[_nc];
    for (i = 0; i < cs; i++) {
        xsum = 0;
        // loop over filterbank channel
        for (k = 0; k < nc; k++) {
            xsum += x[i + k * cs];
        }
        y[i] = xsum;
    }
}
