// Random fuse network, quasi-static, one-at-a-time burning.
// Unit conductances. Top bus at potential 1, bottom bus at potential 0 (unit voltage);
// currents scale linearly with applied voltage.
// Node codes in na/nb: >=0 interior node index, -1 bottom bus, -2 top bus.
#include <stdlib.h>
#include <string.h>
#include <math.h>

static inline double pot(const double *x, int id) {
    return id >= 0 ? x[id] : (id == -1 ? 0.0 : 1.0);
}

// Returns failure voltage (max over the burn sequence of the voltage needed for the next burn).
// work: N*N doubles (inverse of the Dirichlet Laplacian, updated in place), xw: N doubles, ww: N doubles, alive: M chars
// order/vneed: optional outputs (may be NULL) of length M.
// info[0]=total burns, info[1]=burns up to and including the peak, info[2]=status (0 ok, 1 floating-node anomaly)
double simulate(int N, int M, const int *na, const int *nb, const double *thr,
                const double *Ginv0, const double *x0,
                double *work, double *xw, double *ww, char *alive,
                int *order, double *vneed, int *info)
{
    memcpy(work, Ginv0, (size_t)N * N * sizeof(double));
    memcpy(xw, x0, (size_t)N * sizeof(double));
    memset(alive, 1, (size_t)M);
    double Vmax = 0.0;
    int npeak = 0, k = 0, status = 0;
    for (;;) {
        int best = -1;
        double bestr = 0.0, maxi = 0.0;
        for (int b = 0; b < M; b++) {
            if (!alive[b]) continue;
            double cur = fabs(pot(xw, na[b]) - pot(xw, nb[b]));
            if (cur > maxi) maxi = cur;
            double r = cur / (thr[b] + 1e-300);
            if (r > bestr) { bestr = r; best = b; }
        }
        if (maxi < 1e-9 || best < 0) break;  // top and bottom disconnected
        double Vn = 1.0 / bestr;
        if (Vn > Vmax) { Vmax = Vn; npeak = k + 1; }
        if (order) order[k] = best;
        if (vneed) vneed[k] = Vn;
        int a = na[best], c = nb[best];
        double uw, drop;
        if (a >= 0 && c >= 0) {
            const double *ra = work + (size_t)a * N, *rc = work + (size_t)c * N;
            for (int i = 0; i < N; i++) ww[i] = ra[i] - rc[i];
            uw = ww[a] - ww[c];
            drop = xw[a] - xw[c];
        } else {
            int i0 = a >= 0 ? a : c;
            int other = a >= 0 ? c : a;
            const double *ri = work + (size_t)i0 * N;
            for (int i = 0; i < N; i++) ww[i] = ri[i];
            uw = ww[i0];
            drop = xw[i0] - pot(xw, other);
        }
        double d = 1.0 - uw;
        if (d < 1e-10) { status = 1; break; }
        double coef = drop / d, inv = 1.0 / d;
        for (int i = 0; i < N; i++) xw[i] += coef * ww[i];
        for (int i = 0; i < N; i++) {
            double s = inv * ww[i];
            double *row = work + (size_t)i * N;
            for (int j = 0; j < N; j++) row[j] += s * ww[j];
        }
        alive[best] = 0;
        k++;
    }
    if (info) { info[0] = k; info[1] = npeak; info[2] = status; }
    return Vmax;
}

// Batch: nsim threshold vectors (row-major nsim x M); writes failure voltages to out.
void simulate_batch(int nsim, int N, int M, const int *na, const int *nb, const double *thr,
                    const double *Ginv0, const double *x0, double *out, int *npeak_out, int *nburn_out)
{
    double *work = (double *)malloc((size_t)N * N * sizeof(double));
    double *xw = (double *)malloc((size_t)N * sizeof(double));
    double *ww = (double *)malloc((size_t)N * sizeof(double));
    char *alive = (char *)malloc((size_t)M);
    int info[3];
    for (int s = 0; s < nsim; s++) {
        out[s] = simulate(N, M, na, nb, thr + (size_t)s * M, Ginv0, x0, work, xw, ww, alive, NULL, NULL, info);
        if (npeak_out) npeak_out[s] = info[1];
        if (nburn_out) nburn_out[s] = info[2] ? -1 : info[0];
    }
    free(work); free(xw); free(ww); free(alive);
}

// Batch with burn flags: burned[s*M+b] = 1 if bond b burned at or before the peak in sim s.
void simulate_batch_flags(int nsim, int N, int M, const int *na, const int *nb, const double *thr,
                          const double *Ginv0, const double *x0, double *out, unsigned char *burned)
{
    double *work = (double *)malloc((size_t)N * N * sizeof(double));
    double *xw = (double *)malloc((size_t)N * sizeof(double));
    double *ww = (double *)malloc((size_t)N * sizeof(double));
    char *alive = (char *)malloc((size_t)M);
    int *order = (int *)malloc((size_t)M * sizeof(int));
    int info[3];
    for (int s = 0; s < nsim; s++) {
        out[s] = simulate(N, M, na, nb, thr + (size_t)s * M, Ginv0, x0, work, xw, ww, alive, order, NULL, info);
        unsigned char *row = burned + (size_t)s * M;
        memset(row, 0, (size_t)M);
        for (int k = 0; k < info[1]; k++) row[order[k]] = 1;
    }
    free(work); free(xw); free(ww); free(alive); free(order);
}

// Faster variant: instead of updating the full N x N inverse after every burn, keep the rank-one
// correction vectors w_j (and d_j) and apply them on demand:  Ginv_k = Ginv_0 + sum_j w_j w_j^T / d_j.
// W: Kcap*N doubles, dj: Kcap doubles. Falls back to status=2 if more than Kcap burns are needed.
double simulate_w(int N, int M, const int *na, const int *nb, const double *thr,
                  const double *Ginv0, const double *x0,
                  double *W, double *dj, int Kcap, double *xw, char *alive,
                  int *order, double *vneed, int *info)
{
    memcpy(xw, x0, (size_t)N * sizeof(double));
    memset(alive, 1, (size_t)M);
    double Vmax = 0.0;
    int npeak = 0, k = 0, status = 0;
    for (;;) {
        int best = -1;
        double bestr = 0.0, maxi = 0.0;
        for (int b = 0; b < M; b++) {
            if (!alive[b]) continue;
            double cur = fabs(pot(xw, na[b]) - pot(xw, nb[b]));
            if (cur > maxi) maxi = cur;
            double r = cur / (thr[b] + 1e-300);
            if (r > bestr) { bestr = r; best = b; }
        }
        if (maxi < 1e-9 || best < 0) break;
        double Vn = 1.0 / bestr;
        if (Vn > Vmax) { Vmax = Vn; npeak = k + 1; }
        if (order) order[k] = best;
        if (vneed) vneed[k] = Vn;
        if (k >= Kcap) { status = 2; break; }
        int a = na[best], c = nb[best];
        double *w = W + (size_t)k * N;
        double drop;
        if (a >= 0 && c >= 0) {
            const double *ra = Ginv0 + (size_t)a * N, *rc = Ginv0 + (size_t)c * N;
            for (int i = 0; i < N; i++) w[i] = ra[i] - rc[i];
            for (int j = 0; j < k; j++) {
                const double *wj = W + (size_t)j * N;
                double cj = (wj[a] - wj[c]) / dj[j];
                if (cj != 0.0) for (int i = 0; i < N; i++) w[i] += cj * wj[i];
            }
            drop = xw[a] - xw[c];
            dj[k] = 1.0 - (w[a] - w[c]);
        } else {
            int i0 = a >= 0 ? a : c;
            int other = a >= 0 ? c : a;
            const double *ri = Ginv0 + (size_t)i0 * N;
            for (int i = 0; i < N; i++) w[i] = ri[i];
            for (int j = 0; j < k; j++) {
                const double *wj = W + (size_t)j * N;
                double cj = wj[i0] / dj[j];
                if (cj != 0.0) for (int i = 0; i < N; i++) w[i] += cj * wj[i];
            }
            drop = xw[i0] - pot(xw, other);
            dj[k] = 1.0 - w[i0];
        }
        if (dj[k] < 1e-10) { status = 1; break; }
        double coef = drop / dj[k];
        for (int i = 0; i < N; i++) xw[i] += coef * w[i];
        alive[best] = 0;
        k++;
    }
    if (info) { info[0] = k; info[1] = npeak; info[2] = status; }
    return Vmax;
}

// Batch using the fast variant; burned may be NULL. Falls back to the dense variant if Kcap is exceeded.
void simulate_batch_w(int nsim, int N, int M, const int *na, const int *nb, const double *thr,
                      const double *Ginv0, const double *x0, double *out, int *npeak_out, int *nburn_out,
                      unsigned char *burned)
{
    int Kcap = M;
    double *W = (double *)malloc((size_t)Kcap * N * sizeof(double));
    double *dj = (double *)malloc((size_t)Kcap * sizeof(double));
    double *xw = (double *)malloc((size_t)N * sizeof(double));
    char *alive = (char *)malloc((size_t)M);
    int *order = (int *)malloc((size_t)M * sizeof(int));
    int info[3];
    for (int s = 0; s < nsim; s++) {
        out[s] = simulate_w(N, M, na, nb, thr + (size_t)s * M, Ginv0, x0, W, dj, Kcap, xw, alive, order, NULL, info);
        if (npeak_out) npeak_out[s] = info[1];
        if (nburn_out) nburn_out[s] = info[2] ? -1 : info[0];
        if (burned) {
            unsigned char *row = burned + (size_t)s * M;
            memset(row, 0, (size_t)M);
            for (int k = 0; k < info[1]; k++) row[order[k]] = 1;
        }
    }
    free(W); free(dj); free(xw); free(alive); free(order);
}

// Single run that also records each fuse's "exposure": the largest value of (its current x applied voltage)
// it ever experienced while intact. A fuse burns exactly when its exposure reaches its threshold.
// burned[b] = 0 never burned, 1 burned at or before the peak, 2 burned after the peak (final cascade).
double simulate_expo(int N, int M, const int *na, const int *nb, const double *thr,
                     const double *Ginv0, const double *x0, double *expo, unsigned char *burned, int *info)
{
    int Kcap = M;
    double *W = (double *)malloc((size_t)Kcap * N * sizeof(double));
    double *dj = (double *)malloc((size_t)Kcap * sizeof(double));
    double *xw = (double *)malloc((size_t)N * sizeof(double));
    char *alive = (char *)malloc((size_t)M);
    int *order = (int *)malloc((size_t)M * sizeof(int));
    memcpy(xw, x0, (size_t)N * sizeof(double));
    memset(alive, 1, (size_t)M);
    for (int b = 0; b < M; b++) expo[b] = 0.0;
    double Vmax = 0.0;
    int npeak = 0, k = 0, status = 0;
    for (;;) {
        int best = -1;
        double bestr = 0.0, maxi = 0.0;
        for (int b = 0; b < M; b++) {
            if (!alive[b]) continue;
            double cur = fabs(pot(xw, na[b]) - pot(xw, nb[b]));
            if (cur > maxi) maxi = cur;
            double r = cur / (thr[b] + 1e-300);
            if (r > bestr) { bestr = r; best = b; }
        }
        if (maxi < 1e-9 || best < 0) break;
        double Vn = 1.0 / bestr;
        if (Vn > Vmax) { Vmax = Vn; npeak = k + 1; }
        for (int b = 0; b < M; b++) {
            if (!alive[b]) continue;
            double e = fabs(pot(xw, na[b]) - pot(xw, nb[b])) * Vmax;
            if (e > expo[b]) expo[b] = e;
        }
        order[k] = best;
        int a = na[best], c = nb[best];
        double *w = W + (size_t)k * N;
        double drop;
        if (a >= 0 && c >= 0) {
            const double *ra = Ginv0 + (size_t)a * N, *rc = Ginv0 + (size_t)c * N;
            for (int i = 0; i < N; i++) w[i] = ra[i] - rc[i];
            for (int j = 0; j < k; j++) {
                const double *wj = W + (size_t)j * N;
                double cj = (wj[a] - wj[c]) / dj[j];
                if (cj != 0.0) for (int i = 0; i < N; i++) w[i] += cj * wj[i];
            }
            drop = xw[a] - xw[c];
            dj[k] = 1.0 - (w[a] - w[c]);
        } else {
            int i0 = a >= 0 ? a : c;
            int other = a >= 0 ? c : a;
            const double *ri = Ginv0 + (size_t)i0 * N;
            for (int i = 0; i < N; i++) w[i] = ri[i];
            for (int j = 0; j < k; j++) {
                const double *wj = W + (size_t)j * N;
                double cj = wj[i0] / dj[j];
                if (cj != 0.0) for (int i = 0; i < N; i++) w[i] += cj * wj[i];
            }
            drop = xw[i0] - pot(xw, other);
            dj[k] = 1.0 - w[i0];
        }
        if (dj[k] < 1e-10) { status = 1; break; }
        double coef = drop / dj[k];
        for (int i = 0; i < N; i++) xw[i] += coef * w[i];
        alive[best] = 0;
        k++;
    }
    memset(burned, 0, (size_t)M);
    for (int j = 0; j < k; j++) burned[order[j]] = (j < npeak) ? 1 : 2;
    if (info) { info[0] = k; info[1] = npeak; info[2] = status; }
    free(W); free(dj); free(xw); free(alive); free(order);
    return Vmax;
}
