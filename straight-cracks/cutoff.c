/* Cutoff solver adapted from the supplied fuse.c. */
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

static int simulate_cutoff(int N, int M, const int *na, const int *nb, const double *thr,
                  const double *Ginv0, const double *x0,
                  double *W, double *dj, int Kcap, double *xw, char *alive,
                  double cutoff, double *score, unsigned char *burned, double *upper, double *conductance, double *currents)
{
    memcpy(xw, x0, (size_t)N * sizeof(double));
    memset(alive, 1, (size_t)M);
    int k = 0;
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
        if (maxi < 1e-9 || best < 0) {
            if (conductance) *conductance = 0.;
            return 1;
        }
        double needed = 1.0 / bestr;
        double level = fmin(needed, cutoff);
        double lower_before = score ? score[best] : 0.;
        if (upper && needed < cutoff) {
            // On changing only the winner's threshold, the earliest competing
            // burn and the cutoff bound the right endpoint of its interval.
            double other = 0.;
            for (int e = 0; e < M; e++) if (alive[e] && e != best) {
                double current = fabs(pot(xw, na[e]) - pot(xw, nb[e]));
                other = fmax(other,current/(thr[e]+1e-300));
            }
            double duration = other > 0. ? fmin(cutoff,1./other) : cutoff;
            upper[best] = fmin(1.,duration*fabs(pot(xw,na[best])-pot(xw,nb[best])));
        }
        if (score) {
            for (int e = 0; e < M; e++) {
                if (!alive[e]) continue;
                double current = fabs(pot(xw, na[e]) - pot(xw, nb[e]));
                score[e] = fmax(score[e], current * level);
            }
        }
        if (needed >= cutoff) {
            if (currents) for (int e = 0; e < M; ++e)
                currents[e] = alive[e] ? fabs(pot(xw, na[e]) - pot(xw, nb[e])) : 0.;
            if (conductance) {
                *conductance = 0.;
                for (int e = 0; e < M; e++) if (alive[e] && nb[e] == -2)
                    *conductance += 1. - pot(xw, na[e]);
            }
            return 0;
        }
        if (upper) score[best] = lower_before;
        if (k >= Kcap) return -1;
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
        if (dj[k] < 1e-10) return -1;
        double coef = drop / dj[k];
        for (int i = 0; i < N; i++) xw[i] += coef * w[i];
        if (burned) burned[best] = 1;
        alive[best] = 0;
        k++;
    }
}

/* scores[s,e] is the highest current times the competition voltage for edge e
   before its removal or the cutoff decision. labels[s] indicates V < cutoff. */
int cutoff_batch(int samples, int N, int M, const int *na, const int *nb,
                 const double *thresholds, const double *inverse, const double *initial,
                 double cutoff, unsigned char *labels, double *scores, unsigned char *burns, double *uppers, double *conductances, double *currents) {
    double *W = malloc((size_t)M * N * sizeof(double));
    double *d = malloc((size_t)M * sizeof(double));
    double *x = malloc((size_t)N * sizeof(double));
    char *alive = malloc((size_t)M);
    int status = -1;
    if (!W || !d || !x || !alive) goto done;
    for (int s = 0; s < samples; s++) {
        double *score = scores ? scores + (size_t)s * M : NULL;
        if (score) memset(score, 0, (size_t)M * sizeof(double));
        unsigned char *burned = burns ? burns + (size_t)s * M : NULL;
        if (burned) memset(burned, 0, (size_t)M);
        double *upper = uppers ? uppers + (size_t)s * M : NULL;
        if (upper) for (int e = 0; e < M; e++) upper[e] = 1.;
        if (currents) memset(currents + (size_t)s*M,0,(size_t)M*sizeof(double));
        int label = simulate_cutoff(N, M, na, nb, thresholds + (size_t)s * M,
                                    inverse, initial, W, d, M, x, alive, cutoff, score, burned, upper, conductances ? conductances+s : NULL, currents ? currents + (size_t)s*M : NULL);
        if (label < 0) goto done;
        labels[s] = (unsigned char)label;
    }
    status = 0;
done:
    free(W); free(d); free(x); free(alive);
    return status;
}
