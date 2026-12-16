# Worktree of branch pilot-results in ./res (source it in a GitHub Actions job after checkout).
#   res_setup         -> ./res checked out at origin/pilot-results (created if missing)
#   res_push MESSAGE  -> commit everything under ./res and push; 0 when pushed or nothing to push
res_setup() {
  git config user.name "kepler-rewrite bot"; git config user.email "actions@users.noreply.github.com"
  if git fetch -q origin pilot-results 2>/dev/null; then git worktree add -q -B pilot-results res origin/pilot-results
  else git worktree add -q --detach res && (cd res && git checkout -q --orphan pilot-results && git rm -rqf . >/dev/null 2>&1; true); fi
}
res_push() {
  ( cd res && git add -A . && { git diff --cached --quiet && echo "nothing new to commit" && exit 0
      git commit -qm "$1" || exit 1
      for i in 1 2 3 4; do
        git push -q origin HEAD:pilot-results && exit 0
        sleep $((i * 5)); git fetch -q origin pilot-results || continue
        if ! git rebase -q origin/pilot-results; then
          # resolve only a real conflict stop; any other rebase failure: report and give up
          if [ -d "$(git rev-parse --git-path rebase-merge)" ] || [ -d "$(git rev-parse --git-path rebase-apply)" ]; then
            res_resolve || { git status --short | head -20 >&2; git rebase --abort; exit 1; }
          else git status --short | head -20 >&2; exit 1; fi
        fi
      done; exit 1; } )
}
# Rebase conflicts: append-only CSV logs (ledger.csv, ...) take the union of both sides' rows, header
# first, CR/trailing blanks normalized, exact duplicates dropped; both sides must exist and have the same
# header (else it stays a conflict: no silent mixing of schemas). Results folders never overlap between
# runs (folder names carry the run id). Anything else stays a conflict and the push gives up (the
# workflow then keeps the results as an artifact).
res_resolve() {
  local f n=0 gd; gd=$(git rev-parse --git-dir)
  while [ -d "$(git rev-parse --git-path rebase-merge)" ] || [ -d "$(git rev-parse --git-path rebase-apply)" ]; do
    for f in $(git diff --name-only --diff-filter=U); do
      case "$f" in
        *.csv)
          git show :2:"$f" > "$gd/res_a" 2>/dev/null && git show :3:"$f" > "$gd/res_b" 2>/dev/null \
            || { echo "res_resolve: $f deleted on one side" >&2; return 1; }
          sed -i 's/\r$//; s/[ \t]*$//' "$gd/res_a" "$gd/res_b"
          [ "$(head -1 "$gd/res_a")" = "$(head -1 "$gd/res_b")" ] || { echo "res_resolve: $f headers differ" >&2; return 1; }
          { cat "$gd/res_a"; tail -n +2 "$gd/res_b"; } | awk 'NF && !seen[$0]++' > "$f" && git add "$f" ;;
        *) echo "res_resolve: cannot resolve $f" >&2; return 1 ;;
      esac
    done
    GIT_EDITOR=true git rebase --continue >/dev/null 2>&1 || { n=$((n + 1)); [ "$n" -gt 20 ] && return 1; }
  done
  return 0
}
