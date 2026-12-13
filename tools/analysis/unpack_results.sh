#!/bin/bash
# Unpacks the result batches of one stage (a results/<stage> directory of branch pilot-results)
# into flat files in OUTDIR:
#   status.txt   one line per star: "KIC ok|fail|fallback ..." (the result file's first line)
#   fold.txt     fold / peak / tce / best / star lines of the stars whose status is ok
#   fallback.txt the same lines for stars whose search needs NASA's path (status fallback)
#   check.txt    gap-filling check lines, "KIC <line>"
#   missing.txt  stars of finished pods without any result file (the retry list)
# Usage: tools/analysis/unpack_results.sh RESULTS_STAGE_DIR OUTDIR
set -euo pipefail
src=$1; out=$2; tmp=$(mktemp -d)
mkdir -p "$out"; : > "$out/status.txt"; : > "$out/fold.txt"; : > "$out/fallback.txt"; : > "$out/check.txt"
for t in "$src"/*/batches/*.tgz; do [ -e "$t" ] && tar xzf "$t" -C "$tmp"; done
[ -d "$tmp/stars" ] && for f in "$tmp"/stars/*.txt; do
  awk -v so="$out/status.txt" -v fo="$out/fold.txt" -v fb="$out/fallback.txt" -v co="$out/check.txt" '
    NR == 1 { k = $2; st = $3; sub(/^status /, ""); print >> so; next }
    /^check / { sub(/^check /, ""); print k, $0 >> co; next }
    { if (st == "ok") print >> fo; else if (st == "fallback") print >> fb }' "$f"
done
cat "$src"/*/missing.txt 2>/dev/null | sort -u > "$out/missing.txt" || true
mkdir -p "$out/fail"; [ -d "$tmp/fail" ] && cp "$tmp"/fail/* "$out/fail/" 2>/dev/null || true
echo "$(wc -l < "$out/status.txt") stars: ok $(awk '$2 == "ok"' "$out/status.txt" | wc -l), fail $(awk '$2 == "fail"' "$out/status.txt" | wc -l), fallback $(awk '$2 == "fallback"' "$out/status.txt" | wc -l); missing $(wc -l < "$out/missing.txt")"
rm -rf "$tmp"
