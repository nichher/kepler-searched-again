#!/bin/bash
# TPS veto validation (docs/tps_veto.md), one shard of stars on a free runner.
# Usage: scripts/tps_veto_shard.sh SET KIC[,KIC...] OUTDIR
#   SET cmp:     full search with NASA's veto loop on (KR_TPS_VETO=1, first pass only: KR_PASSES=1, as the NASA
#                comparison); the raw first-pass "fold" lines are the veto-off result, "vfold" lines the veto-on one.
#   SET planets | inj | flip: no search (KR_NO_FOLD=1); the vetoes evaluated at the ephemerides listed in
#                data/tps_veto/checks_<SET>.txt (KR_VETO_CHECK; "vcheck" lines). inj re-injects the listed signal
#                (KR_INJECT, 6th column), flip searches the flux-inverted light curve (KR_INVERT=1).
# Results: OUTDIR/stars/<KIC>.txt (scripts/star_common.sh format). Stars with a result are skipped (resumable).
set -u
SET=$1; KICS=$2; OUT=$3
export LC_ALL=C
for kic in ${KICS//,/ }; do
  [ -f "$OUT/stars/$kic.txt" ] && head -1 "$OUT/stars/$kic.txt" | grep -qE "^status $kic (ok|fallback no-fold)" && continue
  case "$SET" in
    cmp) KR_TPS_VETO=1 KR_PASSES=1 bash scripts/search_star.sh "$kic" "$OUT" ;;
    planets|inj|flip)
      f=data/tps_veto/checks_$SET.txt
      chk=$(mktemp); awk -v k="$kic" '$1 == k { print $2, $3, $4, $5 }' "$f" > "$chk"
      spec=$(awk -v k="$kic" '$1 == k { print $6; exit }' "$f")
      extra=(); [ "$SET" = inj ] && extra=(KR_INJECT="$spec"); [ "$SET" = flip ] && extra=(KR_INVERT=1)
      env KR_NO_FOLD=1 KR_VETO_CHECK="$chk" "${extra[@]}" FORCE=1 bash scripts/search_star.sh "$kic" "$OUT"
      rm -f "$chk" ;;
    *) echo "unknown set $SET" >&2; exit 2 ;;
  esac
  echo "done $SET $kic $(date -u +%FT%TZ) $(head -1 "$OUT/stars/$kic.txt" 2>/dev/null | cut -c1-80)"
done
