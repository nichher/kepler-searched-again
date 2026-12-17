/* kfold_screen_tile.h: integer index arithmetic of the period-tiled screening kernel
 * (screen_tile_kernel in src/kfold_cuda_screen.cu, enabled with KR_SCREEN_TILE=K). Kept apart so
 * that a host program can check the gather indices against the untiled kernel's without a GPU.
 *
 * Untiled kernel: phase i of period P reads, for events j = 0, 1, ... while i*step + j*P <= last,
 * sample (i*step + KF_HALF + j*P) >> KF_SHIFT. Tiled kernel: a block screens K consecutive periods;
 * for a chunk of T phases starting at `base` and an event j it copies the samples
 * [start_j, start_j + W) to shared memory once, start_j = (base*step + KF_HALF + j*Pmin) >> KF_SHIFT
 * (Pmin: smallest active period of the tile), and every (phase, period) of the chunk reads its sample
 * from there. With t = i - base and F = base*step + KF_HALF + j*P - (start_j << KF_SHIFT) >= 0:
 *   (i*step + KF_HALF + j*P) >> KF_SHIFT  ==  start_j + ((t*step + F) >> KF_SHIFT)
 * exactly (integer arithmetic). For a unit step, (t*step + F) >> KF_SHIFT == t + (F >> KF_SHIFT).
 * The event is valid for phase i iff i*step <= last - j*P, i.e. i <= floor((last - j*P) / step);
 * folded with the period's phase limit (i < end) into one threshold imax. */
#ifndef KFOLD_SCREEN_TILE_H
#define KFOLD_SCREEN_TILE_H
#include <stdint.h>
#include "kfold.h"

#ifdef __CUDACC__
#define KST_HD __host__ __device__ __forceinline__
#else
#define KST_HD static inline
#endif

/* first sample of the window of event j (Pmin: smallest active period of the tile; j*Pmin <= last) */
KST_HD int64_t kst_start(int64_t qbase, int j, kf_q Pmin)
{
    return (qbase + KF_HALF + (kf_q)j * Pmin) >> KF_SHIFT;
}

/* metadata of (event j, period P with m events at phase 0, end phases); qbase = base*step.
 * Valid only if j < m (then j*P <= last, no overflow). Returns imax (phase threshold, -1: none);
 * *F as above (for a unit step its integer part is the window offset of this period). */
KST_HD int kst_meta(int64_t qbase, int j, kf_q P, int m, int end, kf_q Pmin, kf_q last, kf_q step,
                    int unit, int64_t *F)
{
    *F = 0;
    if (j >= m || end <= 0) return -1;
    const kf_q jP = (kf_q)j * P;
    const kf_q R = last - jP;                     /* >= 0 since j <= last / P */
    if (R < 0) return -1;
    const kf_q lim = unit ? (R >> KF_SHIFT) : R / step;
    const kf_q imax = lim < (kf_q)end - 1 ? lim : (kf_q)end - 1;
    const int64_t start = kst_start(qbase, j, Pmin);
    *F = qbase + KF_HALF + jP - (start << KF_SHIFT);
    return (int)imax;
}

/* window index of phase base + t; ts = t*step */
KST_HD int kst_local_unit(int t, int r) { return t + r; }
KST_HD int kst_local(int64_t ts, int64_t F) { return (int)((ts + F) >> KF_SHIFT); }

/* Window width (samples) that covers every read of a tile: phases [base, base+T), events j < Mmax,
 * periods in [Pmin, Pmax]. The largest index read is floor((base*step + (T-1)*step + H + j*Pmax)/2^S),
 * at most start_j + floor(((T-1)*step + j*(Pmax-Pmin))/2^S) + 1, so the width is that + 1.
 * Returns -1 if it exceeds cap. */
static inline int64_t kst_window_width(int T, kf_q step, int Mmax, kf_q Pmin, kf_q Pmax, int64_t cap)
{
    unsigned __int128 span = (unsigned __int128)(uint64_t)(Mmax > 0 ? Mmax - 1 : 0) * (uint64_t)(Pmax - Pmin)
                           + (unsigned __int128)(uint64_t)(T - 1) * (uint64_t)step;
    unsigned __int128 w = (span >> KF_SHIFT) + 2;
    if (w > (unsigned __int128)cap) return -1;
    return (int64_t)w;
}
#endif
