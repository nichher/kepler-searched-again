#!/bin/bash
# After the run: decide, per configured part, which directory the upload step ships and under which artifact name.
# complete part  -> out/<PFX><N>        as artifact <PFX><N>          (only when DONE exists AND the manifest re-verifies now)
# anything else  -> out/FAILED-<PFX><N> as artifact FAILED-<PFX><N>    (logs only; created here if nothing exists, so a
#                                                                      cancelled/crashed part is still visibly absent)
# Writes NAME_<N>/DIR_<N> to $GITHUB_ENV. env: PARTS ARTIFACT_PREFIX
set -euo pipefail
envf=${GITHUB_ENV:-/dev/stdout}
: "${PARTS:?}" "${ARTIFACT_PREFIX:?}"
# Re-validate the staged part immediately before upload (the runner is persistent: anything could have touched the files
# since cbp_shard.sh wrote them): exact file set, every MANIFEST entry present, non-empty and hash-correct.
verify_part() {
  local d=$1 want got
  want="DONE
MANIFEST.sha256
data.tgz.enc
k.bin.enc"
  [ ! -L "$d" ] && [ -z "$(find "$d" ! -type f ! -type d)" ] || { echo "part dir $d contains symlinks or special files"; return 1; }
  got=$(cd "$d" && find . -mindepth 1 | sed 's|^\./||' | LC_ALL=C sort) || return 1
  [ "$got" = "$(printf '%s\n' "$want" | LC_ALL=C sort)" ] || { echo "part dir $d has unexpected file set: $(echo "$got" | tr '\n' ' ')"; return 1; }
  [ -s "$d/data.tgz.enc" ] && [ -s "$d/k.bin.enc" ] || { echo "part dir $d: empty data.tgz.enc or k.bin.enc"; return 1; }
  [ "$(awk '{print $2}' "$d/MANIFEST.sha256" | LC_ALL=C sort | tr '\n' ' ')" = "data.tgz.enc k.bin.enc " ] || { echo "part dir $d: MANIFEST does not list exactly data.tgz.enc and k.bin.enc"; return 1; }
  ( cd "$d" && sha256sum -c --quiet MANIFEST.sha256 ) || { echo "part dir $d: MANIFEST.sha256 check failed"; return 1; }
}
for p in $PARTS; do
  d=out/$ARTIFACT_PREFIX$p; f=out/FAILED-$ARTIFACT_PREFIX$p
  if [ -f "$d/DONE" ] && verify_part "$d"; then
    echo "NAME_$p=$ARTIFACT_PREFIX$p" >> "$envf"; echo "DIR_$p=$d" >> "$envf"
  else
    reason=
    if [ -f "$d/DONE" ]; then reason="staged part failed re-validation before upload (tampered or truncated after packaging)"; fi
    rm -rf "${d:?}"
    if [ -n "$reason" ]; then rm -rf "${f:?}"; mkdir -p "$f"; echo "$reason" > "$f/REASON"; fi
    if [ ! -d "$f" ]; then mkdir -p "$f"; echo "no output for part $p (job cancelled or crashed before the part finished)" > "$f/REASON"; fi
    echo "NAME_$p=FAILED-$ARTIFACT_PREFIX$p" >> "$envf"; echo "DIR_$p=$f" >> "$envf"
    echo "::warning::part $p did not complete: uploading logs only as FAILED-$ARTIFACT_PREFIX$p"
  fi
done
ls out || true
