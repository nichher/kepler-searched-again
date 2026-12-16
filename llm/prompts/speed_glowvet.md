# Speed review: glow/self-lensing search (glow_search.py, glow_batch.py) and the transit vetter (vet_periodic.py)

Context: we search Kepler long-cadence light curves (17 quarters, ~65k cadences per star) on rented many-core Linux
machines. Both programs run one star (or one candidate row) per process, single-threaded numpy/scipy/astropy
(OMP_NUM_THREADS=1), many processes in parallel.

Measured facts:
- glow_batch.py + glow_search.py: ~300 stars per hour per worker process on 48-core Vultr VMs (about 12 s wall per
  star per worker), including downloading the star's FITS files from the public MAST S3 mirror (fetch-threads=6).
  We do not know the split between download, FITS parsing and the search. ~93k stars remain in this survey.
- vet_periodic.py: 2-6 CPU-seconds per candidate row on GitHub-hosted runners (4 vCPU), 12-20 s on a laptop/arm board.
  Light curves come from the same MAST mirror and are cached per star during one batch.

What I want:
1. For each program, the most likely bottleneck from reading the code, and how I could confirm it cheaply
   (a one-line timing or profiler command I can run on one star).
2. Concrete speedups ranked by expected gain/effort, as unified diffs against the files given. Hard constraint:
   the outputs (candidate CSV rows, metrics.csv values, pass/fail) must stay identical for the same input, except
   last-digit floating-point noise you call out explicitly. No change to thresholds, grids, or which candidates
   are reported. Prefer removing repeated work (recomputed FFTs, repeated sorting, Python loops over cadences that
   can be vectorised exactly, re-reading FITS headers) and better I/O overlap.
3. Anything in the code that looks like a correctness bug (say so separately; do not fix it silently in a diff).
Keep the answer focused: at most ~8 suggestions per program.
