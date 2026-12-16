#!/bin/bash
# Commit glow full-run shard outputs to branch pilot-results under results/glow/<stage>/ (docs/glow_full_run.md).
# Usage: scripts/glow_commit_results.sh SRC_DIR REPO_DIR
#   SRC_DIR: holds one directory per stage (the vultr-glow-<stage> artifact layout: <stage>/status.txt, ...)
#   REPO_DIR: a checkout of pilot-results whose origin can be pushed (actions/checkout with the job's token).
# candidates.csv.gz over 45 MB is split into candidates.csv.gz.part00, part01, ... (cat them back together):
# GitHub refuses files over 100 MB. Pushes with fetch + rebase retries: other jobs push to pilot-results too.
set -uo pipefail
SRC=$1 REPO=$2
HERE=$(cd "$(dirname "$0")" && pwd)
cd "$REPO" || exit 1
if [ -n "$(git diff --name-only --diff-filter=U)" ]; then echo "ERROR: $REPO has unmerged files; not committing" >&2; git status --short | head >&2; exit 1; fi
git config user.name "github-actions[bot]"; git config user.email "41898+github-actions[bot]@users.noreply.github.com"
n=0
for d in "$SRC"/*/; do
  st=$(basename "$d")
  [[ "$st" =~ ^[A-Za-z0-9._-]+$ ]] || { echo "skip $st"; continue; }
  [ -f "$d/status.txt" ] || { echo "skip $st: no status.txt"; continue; }
  D=results/glow/$st; mkdir -p "$D"
  for f in status.txt batch_summary.json vm_run.txt vultr_vm.log batch.log; do
    [ -f "$d/$f" ] && cp "$d/$f" "$D/"
  done
  [ -f "$D/batch.log" ] && [ "$(stat -c %s "$D/batch.log")" -gt 5000000 ] && { tail -c 5000000 "$D/batch.log" > "$D/batch.log.tail"; rm "$D/batch.log"; }
  c=$d/candidates.csv.gz; [ -f "$c" ] || { [ -f "$d/candidates.csv" ] && gzip -c "$d/candidates.csv" > "$d/candidates.csv.gz"; }
  rm -f "$D"/candidates.csv.gz "$D"/candidates.csv.gz.part*
  if [ -f "$c" ]; then
    if [ "$(stat -c %s "$c")" -gt 45000000 ]; then split -b 45000000 -d "$c" "$D/candidates.csv.gz.part"; else cp "$c" "$D/"; fi
  fi
  echo "$st: $(wc -l < "$D/status.txt") stars, $(ls "$D" | tr '\n' ' ')"
  n=$((n + 1))
done
[ "$n" -gt 0 ] || { echo "no stage directories in $SRC"; exit 1; }
git add results/glow
# tracked CSV logs changed in this checkout (ledger.csv in a vast run's res/) ride along in the commit, so the
# rebase below needs no --autostash: an autostash pop conflict on ledger.csv left unmerged files that silently
# blocked every later commit and pushed conflict markers into ledger.csv
git ls-files -m -- '*.csv' | xargs -r git add --
git diff --cached --quiet && { echo "nothing new"; exit 0; }
git commit -qm "glow results $(ls "$SRC" | tr '\n' ' ')$(date -u +%FT%TZ)" || { echo "ERROR: commit failed" >&2; git status --short | head >&2; exit 1; }
source "$HERE/res_git.sh"   # res_resolve: union of append-only CSV rows on a rebase conflict
for i in 1 2 3 4 5 6; do
  git push -q origin HEAD:pilot-results && { echo "pushed to pilot-results"; exit 0; }
  sleep $(( i * 5 )); git fetch -q origin pilot-results || continue
  if ! git rebase -q origin/pilot-results; then
    res_resolve || { git status --short | head >&2; git rebase --abort; echo "ERROR: rebase conflict" >&2; exit 1; }
  fi
done
echo "ERROR: could not push to pilot-results" >&2; exit 1
