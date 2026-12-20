#!/bin/bash
# vl_cmb_prepare.sh SRC OUT [PASSES] : turn combined-pass result batches into batches scripts/vet_live.sh can vet
# (VL_RESULTS_DIR=OUT). PRIVATE input: SRC is a DECRYPTED combined-pass tree (/home/claude/cmb_collect.sh output, or any
# directory holding .../results/<STAGE>/<machine>/batches/bNNNN.tgz). Each combined batch holds every pass of its stars
# (p_real/stars, p_flip/stars, ...); for each pass in PASSES (default "flip flipx": the inverted controls, the only ones
# allowed on public runners; add "real ext" only for a private machine) this writes
#   OUT/<STAGE>_<pass>/<machine>/batches/bNNNN.tgz   that pass's stars/<kic>.txt (search output format, as pilot-results)
#   OUT/<STAGE>_<pass>/<machine>/batches.txt         "bNNNN bytes sha256 nstars"
# Stage names ending in _flip / _flipx are vetted on the inverted light curve (vet_live.sh sets VET_TRANSFORM=invert).
# Source batches are checked against their machine's batches.txt sha256 first (a mismatch is skipped and reported).
# Tarballs are reproducible (sorted names, fixed mtime/owner, gzip -n). Prints counts only.
set -euo pipefail
SRC=${1:?usage: vl_cmb_prepare.sh SRC OUT [PASSES]}; OUT=${2:?out}; PASSES=${3:-flip flipx}
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
nb=0; nx=0; bad=0
while IFS= read -r t; do
  mdir=$(dirname "$(dirname "$t")"); mach=$(basename "$mdir"); stage=$(basename "$(dirname "$mdir")"); b=$(basename "$t" .tgz)
  want=$(awk -v b="$b" '$1 == b {print $3}' "$mdir/batches.txt" 2>/dev/null || true)
  if [ -n "$want" ] && [ "$want" != "$(sha256sum < "$t" | cut -c1-64)" ]; then echo "skip $stage/$mach/$b: sha256 mismatch" >&2; bad=$((bad + 1)); continue; fi
  rm -rf "$W/x"; mkdir -p "$W/x"; tar xzf "$t" -C "$W/x"
  for p in $PASSES; do
    [ -d "$W/x/p_$p/stars" ] && [ -n "$(ls -A "$W/x/p_$p/stars")" ] || continue
    d=$OUT/${stage}_$p/$mach; mkdir -p "$d/batches"
    (cd "$W/x/p_$p" && find stars -name '*.txt' | sort | tar --owner=0 --group=0 --numeric-owner --mtime=@0 -cf - -T - ) | gzip -n > "$d/batches/$b.tgz"
    n=$(tar tzf "$d/batches/$b.tgz" | grep -c '^stars/.*\.txt$' || true)
    awk -v b="$b" '$1 != b' "$d/batches.txt" 2>/dev/null > "$W/bt" || true
    echo "$b $(stat -c %s "$d/batches/$b.tgz") $(sha256sum < "$d/batches/$b.tgz" | cut -c1-64) $n" >> "$W/bt"; sort "$W/bt" > "$d/batches.txt"
    nx=$((nx + 1))
  done
  nb=$((nb + 1))
done < <(find "$SRC" -path '*/results/*/batches/b*.tgz' -not -path '*/quarantine/*' | sort)
echo "vl_cmb_prepare: $nb source batches, $nx pass batches written to $OUT (passes: $PASSES), $bad skipped (sha256)"
