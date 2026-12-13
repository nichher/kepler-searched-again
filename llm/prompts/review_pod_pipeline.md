You are reviewing the batch pipeline of a scientific project, as an independent senior engineer.
Find real problems; do not pad the list. Every finding needs: severity (critical / high / medium / low),
file and line numbers, what goes wrong and when (a concrete scenario), and the smallest fix.

## The project
A validated rewrite of NASA's Kepler Transit Planet Search (TPS, DR25 configuration). NASA's
MATLAB code runs unmodified under GNU Octave 8.4; the slow parts are replaced by C ports that are
checked against NASA's code (bit-identical for gap filling; whitening within 1e-12). The pipeline
re-searches ~200,000 Kepler stars on rented Runpod GPU pods (community cloud, ~$0.22/hour each,
27-CPU cgroup quota), with a hard budget of $200 for the full run, so failure modes that waste pod
hours or silently lose / duplicate / corrupt results matter most.

## The pod pipeline (files below)
- `.github/workflows/runpod-pilot.yml` (settings in `pilot.conf`): "launch" splits a star list into
  shards, creates one pod per shard through Runpod's REST API, uploads the code (base64 chunks over
  the pod exec API, `scripts/runpod_lib.sh`) and starts `scripts/pilot_pod_run.sh` in the background.
  "collect" (run by hand, repeatedly) prints progress, copies each pod's results back over the exec
  API in 60 kB chunks, commits them to a results branch, and deletes pods that are done.
  Cost guards: `stopAt`, restart policy NEVER, `terminateOnExit`, and the container's main process
  exits 2 hours after `/root/done` appears unless results were collected first.
- `scripts/pilot_pod_run.sh`: installs Octave and tools, fetches NASA's code, builds the mex files and
  CUDA tools, runs a bit-exactness unit check, then runs one star per CPU of the quota with xargs.
- `scripts/search_star.sh` (pipeline v2; `pilot_star.sh` is v1): downloads the star's light curves
  from MAST, `tools/export_tps.py` converts them, Octave runs `tests/octave/pilot/stitch_dump.m`
  (NASA's TPS through quarter stitching and the first duration's positive-outlier haircut), then
  `tools/kr_search.cu` does whitening (src/whiten.c), the pixel-dropout check, NASA's de-emphasis
  weights and the GPU fold, and prints result lines. Results are appended under a flock.

## What to check
1. Correctness of results: lost, duplicated, truncated or mixed-up results (concurrency, partial
   writes, retries, the chunked transfer, reruns of collect, failure paths).
2. Cost: anything that can keep pods running (or create extra pods) after the work is done or failed;
   anything that makes a pod spend hours doing nothing useful.
3. Robustness at scale (200k stars, MAST downloads, disk, memory, 27 parallel Octave processes).
4. Faithfulness of `tools/kr_search.cu`'s de-emphasis and dropout logic to the NASA m-files included
   below (initialize_deemphasis_weights, collect_cadences_to_deemphasize, set_deemphasis_parameter,
   update_deemphasis_parameter_for_long_gaps, populate_deemphasis_weight, apply_deemphasis_weights,
   convert_deemphasis_parameter_to_weight, detect_pixel_sensitivity_dropouts). Note MATLAB semantics
   (1-based indices, colon ranges, min/max with NaN, vector orientation). DR25 uses
   pixelSensitivityDropoutThreshold = 1e6, deemphasizePeriodAfterTweakInCadences = 12,
   deemphasizePeriodAfterSafeModeInDays = 2, maxArOrderLimit = 25, maxCorrelationWindowXFactor = 5.
5. Security: secrets handling in the workflows; running untrusted downloaded data.
End with the three changes you would make first. Be concise.
