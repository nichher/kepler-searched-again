/* kfold_gapskip: event ranges of a fold that lie wholly inside a zero-weight run, for every phase.
 *
 * The screening fold (src/kfold_cuda_screen.cu) reads, for period P and phase i, the samples
 * (q0(i) + j*P) >> KF_SHIFT for events j = 0, 1, ..., with q0(i) = i*step + KF_HALF, i < n_phases.
 * A sample whose packed correlation and normalization are both zero adds exactly nothing to the FP32
 * accumulators (x + 0 == x bit for bit; the valid-sample count only counts normalization > 0). Stars
 * with long gaps (KBonus background sources: off-stamp quarters; any star: missing quarters) spend much
 * of the fold reading such samples. For a zero run [s, e) of samples, every phase's event j is inside
 * the run when
 *     (KF_HALF + j*P) >> KF_SHIFT >= s          (smallest position: phase 0)
 *     (qmax    + j*P) >> KF_SHIFT <= e - 1      (largest position: qmax = q0(n_phases - 1))
 * so events ja..jb (inclusive) can be skipped for all phases of this period. Events keep their index:
 * even events still go to accumulator 0 and odd ones to accumulator 1, in the original order, so the
 * sums, the certified bounds and therefore the screen's candidates are unchanged bit for bit.
 * No assumption on the duration list or period grid: the runs come from the data of each fold call.
 *
 * Shared by the CUDA kernel (KGS_FN = __device__ inline) and the CPU unit test tests/c/test_gapskip.c. */
#ifndef KFOLD_GAPSKIP_H
#define KFOLD_GAPSKIP_H
#include <stdint.h>

#ifndef KGS_FN
#define KGS_FN static inline
#endif
#ifndef KGS_SHIFT
#define KGS_SHIFT 40
#endif

#define KGS_MAX_RUNS 8        /* zero runs kept per fold call (the longest ones) */
#define KGS_MIN_RUN 512       /* shorter runs are not worth a segment */

typedef struct { int32_t start[KGS_MAX_RUNS], end[KGS_MAX_RUNS]; int32_t count; } kgs_runs;   /* [start, end) samples, ascending, disjoint */

/* Skip range of one run for one period: events *ja..*jb (inclusive); returns 0 when there is none.
 * P > 0; 0 <= s < e; qmax >= KF_HALF is the largest biased start position over the phases folded. */
KGS_FN int kgs_skip_range(int64_t P, int64_t qmax, int32_t s, int32_t e, int32_t *ja, int32_t *jb)
{
    const int64_t half = (int64_t)1 << (KGS_SHIFT - 1);
    /* j*P + half >= s << SHIFT   <=>   j >= ceil(((s << SHIFT) - half) / P), and j >= 0 */
    int64_t lo = ((int64_t)s << KGS_SHIFT) - half;
    int64_t a = lo <= 0 ? 0 : (lo + P - 1) / P;
    /* j*P + qmax < e << SHIFT   <=>   j <= floor(((e << SHIFT) - 1 - qmax) / P) */
    int64_t hi = ((int64_t)e << KGS_SHIFT) - 1 - qmax;
    if (hi < 0) return 0;
    int64_t b = hi / P;
    if (b < a || a > INT32_MAX) return 0;
    if (b > INT32_MAX) b = INT32_MAX;
    *ja = (int32_t)a; *jb = (int32_t)b;
    return 1;
}

/* Keep-segments of the event index from the per-run skip ranges first[r]..last[r] (last < first: none):
 * closed segments [kb[r], ke[r]) for r < nclosed, then an open last segment starting at *open (its end is
 * the fold's own end-of-data test; INT32_MAX: nothing left). Every event of a closed segment exists for
 * every phase (it precedes a sample of a run inside the data). Returns nclosed. Runs must be ascending and
 * disjoint, which makes the skip ranges ascending and disjoint too. */
KGS_FN int kgs_segments_from_ranges(const int32_t *first, const int32_t *last, int count,
                                    int32_t *kb, int32_t *ke, int32_t *open)
{
    int n = 0; int32_t next = 0;
    for (int r = 0; r < count; ++r) {
        int32_t ja = first[r];
        const int32_t jb = last[r];
        if (ja < next) ja = next;                 /* cannot happen for disjoint runs; keeps segments ordered */
        if (jb < ja) continue;
        kb[n] = next; ke[n] = ja; ++n;            /* may be empty (ja == next): harmless */
        if (jb == INT32_MAX) { *open = INT32_MAX; return n; }
        next = jb + 1;
    }
    *open = next;
    return n;
}

/* The same from the runs (CPU test and reference; the kernel computes the ranges one run per thread). */
KGS_FN int kgs_segments(const kgs_runs *runs, int64_t P, int64_t qmax, int32_t *kb, int32_t *ke, int32_t *open)
{
    int32_t first[KGS_MAX_RUNS], last[KGS_MAX_RUNS];
    for (int r = 0; r < runs->count; ++r)
        if (!kgs_skip_range(P, qmax, runs->start[r], runs->end[r], &first[r], &last[r])) { first[r] = 0; last[r] = -1; }
    return kgs_segments_from_ranges(first, last, runs->count, kb, ke, open);
}

/* Host side: the up to KGS_MAX_RUNS longest runs (>= KGS_MIN_RUN samples) of zero[i] != 0, ascending. */
static inline void kgs_find_runs(const unsigned char *zero, int32_t n, kgs_runs *out)
{
    int32_t bs[KGS_MAX_RUNS], be[KGS_MAX_RUNS]; int cnt = 0;
    for (int32_t i = 0; i < n;) {
        if (!zero[i]) { ++i; continue; }
        int32_t s = i; while (i < n && zero[i]) ++i;
        int32_t len = i - s;
        if (len < KGS_MIN_RUN) continue;
        if (cnt < KGS_MAX_RUNS) { bs[cnt] = s; be[cnt] = i; ++cnt; }
        else {                                   /* replace the shortest kept run if this one is longer */
            int m = 0; for (int k = 1; k < cnt; ++k) if (be[k] - bs[k] < be[m] - bs[m]) m = k;
            if (len > be[m] - bs[m]) { for (int k = m; k + 1 < cnt; ++k) { bs[k] = bs[k + 1]; be[k] = be[k + 1]; } bs[cnt - 1] = s; be[cnt - 1] = i; }
        }
    }
    out->count = cnt;                             /* kept in scan order = ascending (removal keeps order) */
    for (int k = 0; k < KGS_MAX_RUNS; ++k) { out->start[k] = k < cnt ? bs[k] : 0; out->end[k] = k < cnt ? be[k] : 0; }
}
#endif
