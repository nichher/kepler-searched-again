/* Raw HIRES frames to spectra: the slow loops of hires2/extract2.py and iodc/hires.py in C (binding: iodc/fast.py).

   The Python code is the reference. This file does the same operations in the same order, so that the results are the same to the last bit:
   sums are taken in the order in which numpy takes them (np_sum), and the file must be compiled with -ffp-contract=off (no fused
   multiply-add) and without -ffast-math. Medians are exact in any order. One thread; several frames at a time are run as processes (iodc/jobs.py). */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

int ioex_version(void) { return 1; }

static inline double clip0(double x) { return x < 0 ? 0.0 : x; }      /* np.clip(x, 0, None): nan stays nan */
static inline double min(double a, double b) { return a < b ? a : b; }
static inline double max(double a, double b) { return a > b ? a : b; }
static inline double clip(double x, double lo, double hi) { return x < lo ? lo : x > hi ? hi : x; }

/* numpy's sum of up to 128 numbers (pairwise_sum in numpy/_core/src/umath/loops_utils.h.src) */
static inline double np_sum(const double *a, int n) {
    if (n < 8) { double r = -0.0; for (int i = 0; i < n; i++) r += a[i]; return r; }
    double r[8]; int i;
    for (i = 0; i < 8; i++) r[i] = a[i];
    for (i = 8; i < n - n % 8; i += 8) for (int j = 0; j < 8; j++) r[j] += a[i + j];
    double s = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
    for (; i < n; i++) s += a[i];
    return s;
}

/* median of a[0..n-1], which is reordered; the mean of the two middle values for even n. No nan. */
static double median(double *a, int n) {
    int k = n / 2, lo = 0, hi = n - 1;
    while (hi - lo > 12) {      /* quickselect, median of three */
        int m = lo + (hi - lo) / 2; double x = a[lo], y = a[m], z = a[hi], p = x < y ? (y < z ? y : x < z ? z : x) : (x < z ? x : y < z ? z : y); int i = lo, j = hi;
        while (i <= j) {
            while (a[i] < p) i++;
            while (p < a[j]) j--;
            if (i <= j) { double t = a[i]; a[i] = a[j]; a[j] = t; i++; j--; }
        }
        if (k <= j) hi = j; else if (k >= i) lo = i; else { lo = hi = k; }
    }
    for (int i = lo + 1; i <= hi; i++) { double t = a[i]; int j = i - 1; while (j >= lo && a[j] > t) { a[j + 1] = a[j]; j--; } a[j + 1] = t; }
    if (n & 1) return a[k];
    double b = a[0]; for (int i = 1; i < k; i++) if (a[i] > b) b = a[i];
    return (b + a[k]) / 2.0;
}

double ioex_median(const double *a, int n) {
    double *t = malloc(n * sizeof *t), m = NAN; int bad = !t || n < 1;
    for (int i = 0; i < n && !bad; i++) { t[i] = a[i]; bad = isnan(a[i]); }
    if (!bad) m = median(t, n);
    free(t); return m;
}

/* hires.read: raw[ny][nx] (counts) -> electrons. Data columns x0..x1-1, overscan from column o0 to the end; flip: mirror the columns.
   pf: pixel flat to divide by, or NULL. add: add to im (rounded to single precision first, as for the sum of the quartz frames) instead of storing.
   sat: pixels above the limit, or NULL. Returns the number of pixels that are not finite, -1 without memory. */
long ioex_image(const float *raw, int ny, int nx, int x0, int x1, int o0, double gain, double limit, int flip, const double *pf, int add, double *im, uint8_t *sat) {
    int n = x1 - x0, no = nx - o0; long bad = 0; double *t = malloc(no * sizeof *t), *line = malloc(n * sizeof *line);
    if (!t || !line) { free(t); free(line); return -1; }
    for (int y = 0; y < ny; y++) {
        const float *r = raw + (size_t)y * nx, *d = r + x0; double *o = im + (size_t)y * n, over; int nan = 0;
        for (int i = 0; i < no; i++) { t[i] = r[o0 + i]; nan |= isnan(r[o0 + i]); }
        over = nan ? NAN : median(t, no);
        if (flip) for (int i = 0; i < n; i++) line[n - 1 - i] = ((double)d[i] - over) * gain;
        else for (int i = 0; i < n; i++) line[i] = ((double)d[i] - over) * gain;
        if (sat) { uint8_t *q = sat + (size_t)y * n; if (flip) for (int i = 0; i < n; i++) q[n - 1 - i] = (double)d[i] > limit; else for (int i = 0; i < n; i++) q[i] = (double)d[i] > limit; }
        if (pf) { const double *p = pf + (size_t)y * n; for (int i = 0; i < n; i++) line[i] /= p[i]; }
        for (int i = 0; i < n; i++) bad += !isfinite(line[i]);
        if (add) for (int i = 0; i < n; i++) o[i] += (double)(float)line[i]; else memcpy(o, line, n * sizeof *o);
    }
    free(t); free(line); return bad;
}

/* scipy.ndimage.median_filter along the first axis of a[nr][nc], odd window, mode 'nearest'. No nan. Returns 0, -1 without memory.
   LANES columns at a time, each with its window kept sorted: in one pass the oldest value is taken out and the newest put in, without branches. */
enum { LANES = 16 };
int ioex_medfilt(const double *a, int nr, int nc, int win, double *out) {
    int h = win / 2; double (*s)[LANES] = malloc(win * sizeof *s); if (!s) return -1;
    for (int x0 = 0; x0 < nc; x0 += LANES) {
        int nb = nc - x0 < LANES ? nc - x0 : LANES; double x[LANES] = {0}, old[LANES] = {0};
        #define ROW(i) (a + (size_t)((i) < 0 ? 0 : (i) >= nr ? nr - 1 : (i)) * nc + x0)
        for (int n = 0; n < win; n++) {
            const double *p = ROW(n - h); for (int j = 0; j < nb; j++) x[j] = p[j];
            for (int k = 0; k < n; k++) for (int j = 0; j < LANES; j++) { double v = s[k][j], y = x[j]; s[k][j] = v < y ? v : y; x[j] = v < y ? y : v; }
            memcpy(s[n], x, sizeof x);
        }
        for (int i = 0;; i++) {
            memcpy(out + (size_t)i * nc + x0, s[h], nb * sizeof(double));
            if (i == nr - 1) break;
            const double *p = ROW(i - h), *q = ROW(i + h + 1); int64_t gone[LANES] = {0};
            for (int j = 0; j < nb; j++) { old[j] = p[j]; x[j] = q[j]; }
            for (int k = 0; k < win - 1; k++) for (int j = 0; j < LANES; j++) {
                double u = s[k][j], n = s[k + 1][j], y = x[j]; gone[j] |= -(int64_t)(u == old[j]); double v = gone[j] ? n : u;
                s[k][j] = v < y ? v : y; x[j] = v < y ? y : v;
            }
            memcpy(s[win - 1], x, sizeof x);
        }
        #undef ROW
    }
    free(s); return 0;
}

/* Medians over blocks of rows: out[i][x] = median of a[r0 + i step ... + len][x], blocks cut at the end of the image. No nan.
   All columns at once with Batcher's sorting network (Knuth, The Art of Computer Programming 3, algorithm 5.2.2M). */
int ioex_blocks(const double *a, int nr, int nc, int r0, int step, int len, int nblock, double *out) {
    enum { L = 64 }; double (*t)[L] = calloc(len, sizeof *t); if (!t) return -1;      /* 64 columns at a time stay in the fastest memory */
    for (int i = 0; i < nblock; i++) for (int x0 = 0; x0 < nc; x0 += L) {
        int b = r0 + i * step, n = (b + len > nr ? nr : b + len) - b, top = 1, nx = nc - x0 < L ? nc - x0 : L; double *o = out + (size_t)i * nc + x0;
        for (int k = 0; k < n; k++) memcpy(t[k], a + (size_t)(b + k) * nc + x0, nx * sizeof(double));
        while (top < n) top *= 2;
        for (int p = top / 2; p > 0; p /= 2) for (int q = top / 2, r = 0, d = p;; d = q - p, q /= 2, r = p) {
            for (int k = 0; k + d < n; k++) if ((k & p) == r) {
                double *restrict u = t[k], *restrict v = t[k + d];
                for (int x = 0; x < L; x++) { double y = u[x], z = v[x]; u[x] = y < z ? y : z; v[x] = y < z ? z : y; }
            }
            if (q == p) break;
        }
        const double *m = t[n / 2], *l = t[(n - 1) / 2];
        for (int x = 0; x < nx; x++) o[x] = n & 1 ? m[x] : (l[x] + m[x]) / 2.0;
    }
    free(t); return 0;
}

/* extract2.trace_orders: follow one order from its place p in the middle block up and down; c[i] = centre in block i, or as it was (nan). */
void ioex_follow(const double *B, int nb, int nc, double p, double half, double *c) {
    for (int dir = 1; dir >= -1; dir -= 2) {
        double cur = p;
        for (int i = dir > 0 ? nb / 2 : nb / 2 - 1; i >= 0 && i < nb; i += dir) {
            int lo = (int)rint(cur - half), hi = (int)rint(cur + half) + 1, n = hi - lo; const double *b = B + (size_t)i * nc; double y[128], z[128];
            if (lo < 1 || hi > nc - 1 || n > 128) break;
            double u = min(b[lo - 1], b[lo]), v = min(b[hi - 1], b[hi]), m = min(u, v);
            for (int k = 0; k < n; k++) { y[k] = clip0(b[lo + k] - m); z[k] = y[k] * (lo + k); }
            double s = np_sum(y, n); if (s <= 0) break;
            double new = np_sum(z, n) / s; if (fabs(new - cur) > 1.5) break;
            c[i] = cur = new;
        }
    }
}

/* Largest value of sum_x a(x) b(x - s) over the shifts s = -lag..lag. */
double ioex_maxcorr(const double *a, const double *b, int n, int lag) {
    double best = -INFINITY;
    for (int s = -lag; s <= lag; s++) {
        const double *p = a + (s > 0 ? s : 0), *q = b + (s < 0 ? -s : 0); int m = n - abs(s), i = 0; double r[16] = {0}, t = 0;
        for (; i + 16 <= m; i += 16) for (int j = 0; j < 16; j++) r[j] += p[i + j] * q[i + j];
        for (; i < m; i++) t += p[i] * q[i];
        for (int j = 0; j < 16; j++) t += r[j];
        if (t > best) best = t;
    }
    return best;
}

enum { MAXW = 64 };

/* extract2.extract_order: one order of the image sci[nr][nc] along the trace cen[nr]. ok: pixels that may be used, or NULL for all finite ones.
   Returns the number of repaired pixels, -1 without memory, -2 for sizes that this code does not know (the caller then uses the Python code). */
int ioex_order(const double *sci, const uint8_t *ok, int nr, int nc, const double *cen, double ap, double bg0, double bg1, int nblock, int sub, double crsig, double mism, double rn, double *flux, double *err) {
    int h = (int)ceil(bg1) + 1, W = 2 * h + 1, nb = W * sub, nstep = nblock / 2, ncen = nr > nstep ? (nr - 1 - nstep) / nstep + 1 : 0, nrep = 0, rc = -1;
    if (W > MAXW || ncen < 2 || ap + 1 > h) return -2;
    for (int r = 0; r < nr; r++) if (!(fabs(cen[r]) < 1e6)) return -2;
    /* the profile is needed inside the aperture only */
    int b0 = (int)floor((-ap - 0.5 + h + 0.5) * sub - 0.5) - 1, b1 = (int)floor((ap + 0.5 + h + 0.5) * sub - 0.5) + 2, cap = 2 * nblock * W; b0 = b0 < 0 ? 0 : b0; b1 = b1 > nb - 1 ? nb - 1 : b1;
    size_t N = (size_t)nr * W; double *D = malloc(N * sizeof *D), *B = malloc(N * sizeof *B), *Y = malloc(N * sizeof *Y), *Ps = calloc((size_t)ncen * nb, sizeof *Ps), *f0 = malloc(nr * sizeof *f0), *t = malloc(cap * sizeof *t); int16_t *Q = malloc(N * sizeof *Q); uint8_t *G = malloc(N); int *cnt = malloc((nb + 1) * sizeof *cnt), *at = malloc((nb + 1) * sizeof *at);
    if (!D || !B || !Y || !Ps || !f0 || !t || !Q || !G || !cnt || !at) goto end;
    for (int r = 0; r < nr; r++) {
        int j0 = (int)rint(cen[r]); const double *line = sci + (size_t)r * nc; double *d = D + (size_t)r * W, *b = B + (size_t)r * W, *y = Y + (size_t)r * W, s[MAXW], u[MAXW], v[2][MAXW], o[2][MAXW], m[2], p[2]; uint8_t *g = G + (size_t)r * W; int16_t *q = Q + (size_t)r * W;
        for (int k = 0; k < W; k++) {
            int j = j0 + k - h, in = j >= 0 && j < nc, jc = j < 0 ? 0 : j >= nc ? nc - 1 : j;
            d[k] = line[jc]; g[k] = in && isfinite(line[jc]) && (!ok || ok[(size_t)r * nc + jc]); s[k] = j - cen[r];
        }
        /* background: medians of the two side windows, linear in between */
        for (int e = 0; e < 2; e++) {
            int n = 0;
            for (int k = 0; k < W; k++) { int i = g[k] && (e ? s[k] > bg0 && s[k] < bg1 : s[k] < -bg0 && s[k] > -bg1); o[e][k] = i ? s[k] : 0.0; if (i) v[e][n++] = d[k]; }
            m[e] = n ? median(v[e], n) : NAN; p[e] = n ? np_sum(o[e], W) / n : NAN;
        }
        if (!isfinite(m[0])) m[0] = m[1];
        if (!isfinite(m[1])) m[1] = m[0];
        if (isnan(m[0])) m[0] = 0;
        if (isnan(m[1])) m[1] = 0;
        if (!isfinite(p[0])) p[0] = -7.0;
        if (!isfinite(p[1])) p[1] = 7.0;
        double db = m[1] - m[0], dp = p[1] - p[0];
        for (int k = 0; k < W; k++) {
            b[k] = m[0] + db * (s[k] - p[0]) / dp; d[k] -= b[k];
            double w = clip(min(s[k] + 0.5, ap) - max(s[k] - 0.5, -ap), 0, 1); u[k] = g[k] ? w * d[k] : 0.0;
        }
        double f = f0[r] = np_sum(u, W);
        for (int k = 0; k < W; k++) {
            int c = (int)floor((s[k] + h + 0.5) * sub); c = c < 0 ? 0 : c > nb - 1 ? nb - 1 : c; y[k] = d[k] / f;
            q[k] = g[k] && f > 0 && isfinite(y[k]) && c >= b0 && c <= b1 ? c : -1;
        }
    }
    /* super-sampled profile: medians of (pixel / flux) in bins of 1/sub pixel over blocks of rows */
    for (int i = 0; i < ncen; i++) {
        int c = nstep + i * nstep, a = c - nblock < 0 ? 0 : c - nblock, e = c + nblock > nr ? nr : c + nblock; size_t k0 = (size_t)a * W, k1 = (size_t)e * W;
        memset(cnt, 0, (nb + 1) * sizeof *cnt);
        for (size_t k = k0; k < k1; k++) if (Q[k] >= 0) cnt[Q[k]]++;
        for (int j = 0, n = 0; j < nb; j++) { at[j] = n; n += cnt[j]; }
        for (size_t k = k0; k < k1; k++) if (Q[k] >= 0) t[at[Q[k]]++] = Y[k];
        for (int j = b0; j <= b1; j++) if (cnt[j]) Ps[(size_t)i * nb + j] = median(t + at[j] - cnt[j], cnt[j]);
    }
    for (int r = 0; r < nr; r++) {      /* two passes: cosmic rays and bad pixels are replaced by flux x profile, then weighted sums */
        const double *d = D + (size_t)r * W, *b = B + (size_t)r * W; const uint8_t *g = G + (size_t)r * W; int j0 = (int)rint(cen[r]), nbad = 0; double w[MAXW], P[MAXW], R[MAXW], u[MAXW], f = f0[r]; uint8_t bad[MAXW];
        double bi = clip((double)(r - nstep) / (double)nstep, 0, ncen - 1); int i0 = (int)floor(bi); i0 = i0 > ncen - 2 ? ncen - 2 : i0; double fb = bi - i0; const double *P0 = Ps + (size_t)i0 * nb, *P1 = P0 + nb;
        for (int k = 0; k < W; k++) {
            double s = (j0 + k - h) - cen[r], q = clip((s + h + 0.5) * sub - 0.5, 0, nb - 1), fq; int q0 = (int)floor(q); q0 = q0 > nb - 2 ? nb - 2 : q0; fq = q - q0;
            w[k] = clip(min(s + 0.5, ap) - max(s - 0.5, -ap), 0, 1);
            P[k] = (P0[q0] * (1 - fq) + P0[q0 + 1] * fq) * (1 - fb) + (P1[q0] * (1 - fq) + P1[q0 + 1] * fq) * fb;
        }
        for (int pass = 0; pass < 2; pass++) {
            nbad = 0;
            for (int k = 0; k < W; k++) {
                double M = f * P[k], V = clip0(M + b[k]) + rn * rn, x = d[k] - M, z = mism * M;
                bad[k] = w[k] > 0 && (!g[k] || x * x > crsig * crsig * (V + z * z)); nbad += bad[k] && g[k]; R[k] = bad[k] ? M : d[k]; u[k] = w[k] * R[k];
            }
            f = np_sum(u, W);
        }
        nrep += nbad;
        for (int k = 0; k < W; k++) u[k] = bad[k] ? w[k] * clip0(P[k]) : 0.0;
        flux[r] = np_sum(u, W) > 0.5 ? NAN : f;      /* most of the light had to be replaced */
        for (int k = 0; k < W; k++) { int j = j0 + k - h, jc = j < 0 ? 0 : j >= nc ? nc - 1 : j; u[k] = w[k] * w[k] * (isfinite(sci[(size_t)r * nc + jc]) && w[k] > 0 ? clip0(R[k] + b[k]) + rn * rn : 0.0); }
        err[r] = sqrt(np_sum(u, W));
    }
    rc = nrep;
end:
    free(D); free(B); free(Y); free(Ps); free(f0); free(t); free(Q); free(G); free(cnt); free(at); return rc;
}
