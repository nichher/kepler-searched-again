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
        git rebase -q origin/pilot-results || res_resolve || { git rebase --abort; exit 1; }
      done; exit 1; } )
}
# Rebase conflicts: append-only CSV logs (ledger.csv, ...) take the union of both sides' lines (header
# first, order kept); results folders never overlap between runs. Anything else stays a conflict.
res_resolve() {
  local f n=0
  while [ -d .git/rebase-merge ] || [ -d "$(git rev-parse --git-dir)/rebase-merge" ]; do
    for f in $(git diff --name-only --diff-filter=U); do
      case "$f" in
        *.csv) { git show :2:"$f"; git show :3:"$f" | tail -n +2; } | awk '!seen[$0]++' > "$f.u" && mv "$f.u" "$f" && git add "$f" ;;
        *) echo "res_resolve: cannot resolve $f" >&2; return 1 ;;
      esac
    done
    GIT_EDITOR=true git rebase --continue >/dev/null 2>&1 || { n=$((n + 1)); [ "$n" -gt 20 ] && return 1; }
  done
  return 0
}
