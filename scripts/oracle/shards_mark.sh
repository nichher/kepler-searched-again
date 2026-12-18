#!/bin/bash
# After the run: decide, per configured part, which directory the upload step ships and under which artifact name.
# complete part  -> out/<PFX><N>        as artifact <PFX><N>          (only when out/<PFX><N>/DONE exists)
# anything else  -> out/FAILED-<PFX><N> as artifact FAILED-<PFX><N>    (logs only; created here if nothing exists, so a
#                                                                      cancelled/crashed part is still visibly absent)
# Writes NAME_<N>/DIR_<N> to $GITHUB_ENV. env: PARTS ARTIFACT_PREFIX
set -euo pipefail
envf=${GITHUB_ENV:-/dev/stdout}
: "${PARTS:?}" "${ARTIFACT_PREFIX:?}"
for p in $PARTS; do
  d=out/$ARTIFACT_PREFIX$p; f=out/FAILED-$ARTIFACT_PREFIX$p
  if [ -f "$d/DONE" ]; then
    echo "NAME_$p=$ARTIFACT_PREFIX$p" >> "$envf"; echo "DIR_$p=$d" >> "$envf"
  else
    rm -rf "${d:?}"
    if [ ! -d "$f" ]; then mkdir -p "$f"; echo "no output for part $p (job cancelled or crashed before the part finished)" > "$f/REASON"; fi
    echo "NAME_$p=FAILED-$ARTIFACT_PREFIX$p" >> "$envf"; echo "DIR_$p=$f" >> "$envf"
    echo "::warning::part $p did not complete: uploading logs only as FAILED-$ARTIFACT_PREFIX$p"
  fi
done
ls out || true
