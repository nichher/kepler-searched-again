#!/bin/bash
# Push vet results made off-GitHub (scripts/vet_live.sh with VL_LOCAL_OUT, e.g. on a Vast CPU machine) to branch
# vet-live: each SRC/<stage>/<pod>/bNNNN.csv becomes out/<stage>/<pod>/bNNNN.csv unless a result is already there.
# Usage: vet_push_local.sh SRC MESSAGE   (run in a checkout whose origin can be pushed)
set -uo pipefail
SRC=$1 MSG=$2 W=/tmp/vetlive-push
git config user.name >/dev/null || git config user.name "kepler-rewrite bot"
git config user.email >/dev/null || git config user.email "actions@users.noreply.github.com"
for i in 1 2 3 4 5 6; do
  git fetch -q --depth=1 origin +vet-live:refs/vp/live || { sleep $((i * 5)); continue; }
  git worktree remove -f "$W" 2>/dev/null; rm -rf "$W"; git worktree prune
  git worktree add -q --detach "$W" refs/vp/live || return 1 2>/dev/null || exit 1
  n=0
  while IFS= read -r f; do
    k=${f#"$SRC"/}; [ -e "$W/out/$k" ] && continue
    mkdir -p "$W/out/$(dirname "$k")"; cp "$f" "$W/out/$k"; n=$((n + 1))
  done < <(find "$SRC" -name 'b*.csv')
  [ $n -gt 0 ] || { echo "vet-live: nothing new"; exit 0; }
  git -C "$W" add out && git -C "$W" commit -qm "$MSG: $n batches" && git -C "$W" push -q origin HEAD:refs/heads/vet-live \
    && { echo "vet-live: pushed $n batches"; exit 0; }
  sleep $((RANDOM % (5 * i) + 2))
done
echo "vet-live: push failed" >&2; exit 1
