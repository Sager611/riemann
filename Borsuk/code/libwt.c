// libwt: fast sampled fan evaluation.  worst(): index of the first (largest-distance) alive far pair whose endpoints
// fall in the same cone of the fan (apex c, directions E[5][4]); -1 if none.
#include <stdint.h>
long worst(int n, const float *S, const double *E, const double *c, const uint8_t *alive, long np, const int32_t *I, const int32_t *J, uint8_t *lab) {
    for (int i = 0; i < n; i++) {
        if (!alive[i]) { lab[i] = 255; continue; }
        double x0 = S[4*i] - c[0], x1 = S[4*i+1] - c[1], x2 = S[4*i+2] - c[2], x3 = S[4*i+3] - c[3];
        int best = 0; double bv = -1e300;
        for (int j = 0; j < 5; j++) { double v = x0*E[4*j] + x1*E[4*j+1] + x2*E[4*j+2] + x3*E[4*j+3]; if (v > bv) { bv = v; best = j; } }
        lab[i] = (uint8_t)best;
    }
    for (long k = 0; k < np; k++) { int a = I[k], b = J[k]; if (lab[a] != 255 && lab[a] == lab[b]) return k; }
    return -1;
}
// count of same-cone alive pairs with index < kmax (a smoother objective)
long count_same(int n, const float *S, const double *E, const double *c, const uint8_t *alive, long np, const int32_t *I, const int32_t *J, uint8_t *lab) {
    for (int i = 0; i < n; i++) {
        if (!alive[i]) { lab[i] = 255; continue; }
        double x0 = S[4*i] - c[0], x1 = S[4*i+1] - c[1], x2 = S[4*i+2] - c[2], x3 = S[4*i+3] - c[3];
        int best = 0; double bv = -1e300;
        for (int j = 0; j < 5; j++) { double v = x0*E[4*j] + x1*E[4*j+1] + x2*E[4*j+2] + x3*E[4*j+3]; if (v > bv) { bv = v; best = j; } }
        lab[i] = (uint8_t)best;
    }
    long cnt = 0;
    for (long k = 0; k < np; k++) { int a = I[k], b = J[k]; if (lab[a] != 255 && lab[a] == lab[b]) cnt++; }
    return cnt;
}
