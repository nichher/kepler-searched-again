#!/bin/bash
# Push a stage's finished star results to branch nasa-results (nasa/STAGE/stars, nasa/STAGE/fail), rebasing on races.
# usage: nasa_publish.sh STATE_DIR STAGE REPO_URL     env: GH_TOKEN (github.token; never printed, passed as an http header only)
set -uo pipefail
S=${1:?state}; STAGE=${2:?stage}; URL=${3:?url}
hdr="AUTHORIZATION: basic $(printf 'x-access-token:%s' "$GH_TOKEN" | base64 -w0)"
g() { git -c "http.extraheader=$hdr" "$@"; }
P=$S/pub
if [ ! -d "$P/.git" ]; then
  rm -rf "$P"; mkdir -p "$P"; cd "$P" && git init -q && git remote add origin "$URL"
  git config user.name "kepler-rewrite bot"; git config user.email "actions@users.noreply.github.com"
  if g fetch -q --depth 1 origin nasa-results 2>/dev/null; then git checkout -q -B nasa-results FETCH_HEAD; else git checkout -q --orphan nasa-results; fi
fi
cd "$P" || exit 1
mkdir -p "nasa/$STAGE/stars" "nasa/$STAGE/fail"
cp "$S/stars/"*.txt "nasa/$STAGE/stars/" 2>/dev/null; cp "$S/fail/"*.log "nasa/$STAGE/fail/" 2>/dev/null
cp "$S/list.txt" "nasa/$STAGE/list.txt" 2>/dev/null
git add -A nasa; git diff --cached --quiet && { echo "publish: nothing new"; exit 0; }
git commit -qm "nasa $STAGE: $(ls nasa/$STAGE/stars | wc -l) star results $(date -u +%FT%TZ)" || exit 1
for i in 1 2 3 4 5; do
  g push -q origin HEAD:nasa-results && { echo "publish: pushed $(ls nasa/$STAGE/stars | wc -l) stars of $STAGE"; exit 0; }
  sleep $((i * 5)); g fetch -q --depth 50 origin nasa-results 2>/dev/null && git rebase -q FETCH_HEAD 2>/dev/null || { git rebase --abort 2>/dev/null; }
done
echo "publish: push failed" >&2; exit 1
