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
        sleep $((i * 5)); git fetch -q origin pilot-results && git rebase -q origin/pilot-results || exit 1
      done; exit 1; } )
}
