{{COMMON}}

## This review: the per-star pipeline and the rented-machine scripts, as of 2026-12-16
search_star.sh/star_common.sh run one star (download -> tools/export_tps.py -> Octave stitch -> kr_search) and write
$OUT/stars/KIC.txt, or a fail line. kbonus_star.sh/kbonus_download.sh are the KBonus variant (background stars:
MAST file -> tools/kbonus/kbonus_to_llc.py -> same pipeline). pilot_pod_run.sh runs a star list on one rented machine
(~90 stars in parallel, GPU slots). kbonus_vast_machine.sh and vast_bench.sh rent a Vast.ai machine, copy the repo, run
pilot_pod_run.sh, pull results every PULL_MIN minutes, and must destroy the machine on every exit path (it bills by the
hour). Look for: money leaks (a machine that can outlive the run or the self-destroy guard), silent data loss (results
overwritten, partial files counted as done, a failure reported as success, retry lists that miss stars), races between
parallel stars (shared temp files, locks, the download cache), quoting/word-splitting bugs on real paths, wrong exit
codes, set -e/pipefail gaps, and in export_tps.py: wrong cadence/quarter alignment, time-system mistakes (BKJD vs MJD
offsets), gap flags, the inverted-light-curve option, the KR_TABLE_BIN binary copy.
