// dciirfb_process.c - complex-double filterbank processing functions

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "chapro.h"

#define GTFO            4

/***********************************************************/

static __inline void
filter_tf(float *x, float *y, int cs, double *coef, double *hist, int op)
{
    double xx, yyr, yyi, *zr, *zi, *br, *bi, *ar, *ai;
    int i, ir, ii, j, no;

    no = op - 1;
    br = coef;
    bi = br + op;
    ar = bi + op;
    ai = ar + op;
    zr = hist;
    zi = zr + op;
    /* loop over time */
    for (i = 0; i < cs; i++) {
        xx = x[i];
        yyr = (br[0] * xx) + zr[0];
        yyi = (bi[0] * xx) + zi[0];
         for (j = 1; j < no; j++) {
             zr[j - 1] = (br[j] * xx) - (ar[j] * yyr - ai[j] * yyi) + zr[j];
             zi[j - 1] = (bi[j] * xx) - (ar[j] * yyi + ai[j] * yyr) + zi[j];
         }
        zr[no - 1] = (br[no] * xx) - (ar[no] * yyr - ai[no] * yyi);
        zi[no - 1] = (bi[no] * xx) - (ar[no] * yyi + ai[no] * yyr);
        /* channel out */
        ir = i * 2;
        ii = ir + 1;
        y[ir] = (float) yyr;
        y[ii] = (float) yyi;
    }
}

/***********************************************************/

FUNC(void)
cha_dciirfb_analyze(CHA_PTR cp, float *x, float *y, int cs)
{
    double  *br, *zr, *bkr, *zkr;
    float   *ydr, *ydi, *yk;
    int      i, ir, ii, d, m, k, w, r, idx0, nc, ns, op, no, *dn;

    dn = (int *) cp[_dn];
    nc = CHA_IVAR[_nc];
    ns = CHA_IVAR[_ns];
    no = CHA_IVAR[_ciir_no];
    if (no <= 0) {
        no = GTFO;
    }
    idx0 = CHA_IVAR[_ciir_idx];
    ydr = (float *) cp[_ydr];
    ydi = ydr + ns * nc;
    op = no + 1;
    br = (double *) cp[_br];
    zr = (double *) cp[_zr];
    /* loop over filterbank channel */
    #pragma omp parallel for private(i, ir, ii, d, m, w, r, yk, bkr, zkr)
    for (k = 0; k < nc; k++) {
        yk = y + k * cs * 2;
        bkr = br + k * op * 4;
        zkr = zr + k * op * 4;
        filter_tf(x, yk, cs, bkr, zkr, op);
        if (dn && ns > 0) {
            d = dn[k];
            m = k * ns;
            w = idx0;
            for (i = 0; i < cs; i++) {
                ir = i * 2;
                ii = ir + 1;
                /* peak shift via circular buffer */
                ydr[m + w] = yk[ir];
                ydi[m + w] = yk[ii];
                r = w - d;
                if (r < 0) {
                    r += ns;
                }
                yk[ir] = ydr[m + r];
                yk[ii] = ydi[m + r];
                if (++w >= ns) {
                    w = 0;
                }
            }
        }
    }
    if (dn && ns > 0) {
        CHA_IVAR[_ciir_idx] = (idx0 + cs) % ns;
    }
}

// double CIIR-filterbank synthesis
FUNC(void)
cha_dciirfb_synthesize(CHA_PTR cp, float *x, float *y, int cs)
{
    float sm;
    int i, k, kr, nc;

    nc = CHA_IVAR[_nc];
    for (i = 0; i < cs; i++) {
        sm = 0;
        /* loop over filterbank channel */
        for (k = 0; k < nc; k++) {
            kr = (i + k * cs) * 2;
            sm += x[kr];
        }
        y[i] = sm;
    }
}
