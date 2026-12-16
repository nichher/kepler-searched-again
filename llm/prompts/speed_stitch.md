You are a performance engineer reviewing a scientific pipeline. Be concrete and skeptical; no generic advice.

Context. We run NASA's Kepler TPS (DR25) MATLAB code unmodified under GNU Octave 8.4 to stitch one star's
light curve (quarter stitching, gap filling, first CDPP duration), then a C/CUDA search. The GPU fold now
takes ~3 s per star, so the Octave stitch (~23 s per star, single-threaded) is the bottleneck. Hard rule:
the stitch output (detrended flux, gap/fill/outlier indices) must stay BIT-IDENTICAL to NASA's m-files,
including random-number-generator use; any port must be checkable bit-for-bit against the m-file.

Already done: C mex ports of fill_short_gaps (src/gapfill.c, which internally contains a bit-exact C port
of piecewise_robustfit_timeseries, gf_piecewise_robustfit, and of robustfit, gf_robustfit) and of
identify_astrophysical_events; median_filter mex; a no-op pause (NASA sleeps 1 s per star in CDPP progress
reporting). Star type: KBonus background sources, which are off their pixel stamp for whole quarters, so
~45 % of cadences are gaps (31,927 of 71,427) and long-gap filling is heavy.

Octave profiler, self time (s), calls, function, for one such star (total wall ~23 s):
PROF     4.11      31  fill_short_gaps
PROF     2.73   30733  median
PROF     1.74    2052  robustfit
PROF     1.64   27296  robustfit>wfit
PROF     0.68   29348  robustfit>madsigma
PROF     0.66       5  load
PROF     0.61    3238  betainc
PROF     0.61      10  identify_astrophysical_events
PROF     0.55    7909  repmat
PROF     0.53     360  median_filter
PROF     0.51   63955  sort
PROF     0.39   32937  binary \
PROF     0.38    2052  tcdf
PROF     0.32  293585  binary .*
PROF     0.31    2052  tcdf>tcdf_integer_df
PROF     0.28    2723  circshift
PROF     0.28    2567  var
PROF     0.27   29550  qr
PROF     0.27    1153  ifft
PROF     0.26    5006  common_size
PROF     0.25       1  @quarterStitchingClass/detrend_edges_of_data_blocks
PROF     0.24   46715  cellfun
PROF     0.24     433  piecewise_robustfit_timeseries>robust_poly_fit_chunk
PROF     0.21  347113  binary *
PROF     0.20      28  addpath
PROF     0.19  451588  binary -
PROF     0.18    3107  unique
PROF     0.18      12  get_segments_and_gap_fill_info>fill_data_or_gap_segments
PROF     0.17  288832  binary /
PROF     0.17   33452  anonymous@/home/claude/kepler-rewrite/tests/octave/shims/robustfit.m:0:0
PROF     0.16  356351  binary >
PROF     0.16   81451  binary .^
PROF     0.15    1619  normcdf
PROF     0.15    3143  isequal
PROF     0.15  349724  binary ==
PROF     0.15  190165  false
PROF     0.14  216084  abs
PROF     0.14    2175  mean
PROF     0.14     902  interp1
PROF     0.13   56382  find
PROF     0.13    2052  robustfit>robust_sigma
PROF     0.12  151282  size
PROF     0.12  149990  any
PROF     0.12    1228  identify_and_remove_phase_shifting_harmonics>frequency_modulated_signal
PROF     0.12  101210  max


Files attached: fill_gaps_in_time_series.m (long-gap path calls piecewise_robustfit_timeseries at two
sites), piecewise_robustfit_timeseries.m, perform_quarter_stitching.m, fill_missing_quarters_via_reflection.m,
our gapfill.c (C port) and gapfill.h.

Answer, in under 1,500 words:
1. Where the ~23 s actually goes (attribute the leaf costs to NASA call sites: e.g. which callers make the
   30,733 median calls and 2,052 robustfit calls). Say what you infer vs what the profile shows.
2. A ranked list of the 5 changes with the best saving per unit of effort that keep bit-exactness, each with:
   expected seconds saved, how to verify bit-exactness, and risks (e.g. Octave vs MATLAB semantics such as
   median of even-length vectors, QR/LAPACK differences, RNG state). Include whether exposing
   gf_piecewise_robustfit as a mex replacing piecewise_robustfit_timeseries.m is safe as called from
   fill_gaps_in_time_series (argument shapes, the all-false gap vector, chunk length rounding).
3. Anything structurally wasteful (work repeated across quarters or durations, recomputation, data copies)
   that a per-star batch mode (one Octave session for many stars) would or would not fix.
4. Bugs or exactness hazards you see in gapfill.c's piecewise/robustfit port (cite line numbers).
