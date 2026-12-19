#!/bin/bash
# Vet search results as they land: scripts/vet_live.sh WORKER_NAME PROCS STOP_EPOCH
#
# Until STOP_EPOCH (unix seconds) this loop looks at branch pilot-results for result batches
# (results/<stage>/<pod>/batches/bNNNN.tgz) of the stages in VL_STAGES and vets each one once, shared with
# any number of other workers through branch vet-live (an orphan results branch):
#   claims/<stage>/<pod>/bNNNN       "worker epoch time": being vetted; older than VL_STALE_MIN (90) minutes
#                                    without a result counts as abandoned and may be taken over
#   out/<stage>/<pod>/bNNNN.csv      vet_periodic.py metrics of the batch's robust candidates (header only if none)
# A claim is a commit pushed to vet-live; a rejected push means someone else moved first, so we fetch and pick
# again. Results are pushed the same way (fetch, reset to the remote tip, re-apply, push): paths are unique per
# batch, so concurrent workers never conflict. Per batch: tools/analysis/batch_candidates.py (the rows
# pilot_report.py would give), robust == 1 rows only, vet_periodic.py in PROCS processes; plots are dropped
# (too big for git) and the batch's light curves are deleted afterwards (each star is in one batch only, and
# a hosted runner's disk would fill up in a few hours).
#
# Runs inside a checkout of this repo (git commands use its remote "origin" and its credentials).
# Environment (all optional):
#   VL_STAGES   stages to vet (default: vetlive.conf's VL_STAGES)    VET_ARGS  vet_periodic.py options (vetlive.conf)
#   VL_STATE    work dir (default ${RUNNER_TEMP:-/tmp}/vetlive)      VL_CACHE  light-curve cache (default $VL_STATE/lc)
#   PY          python with numpy/scipy/astropy/matplotlib (python3) VL_NICE   nice level of the vetting (0)
#   VL_IDLE_S   sleep when nothing is waiting (240)                  VL_STALE_MIN  claim timeout, minutes (90)
set -uo pipefail
WORKER=$1; PROCS=$2; STOP=$3
ROOT=$(cd "$(dirname "$0")/.." && pwd); cd "$ROOT"
# vetlive.conf gives the defaults; VL_STAGES / VET_ARGS already in the environment win
env_stages=${VL_STAGES:-}; env_args=${VET_ARGS-unset}
[ -f vetlive.conf ] && source vetlive.conf
VL_STAGES=${env_stages:-${VL_STAGES:-}}; [ "$env_args" = unset ] || VET_ARGS=$env_args
VL_STATE=${VL_STATE:-${RUNNER_TEMP:-/tmp}/vetlive}; VL_CACHE=${VL_CACHE:-$VL_STATE/lc}
PY=${PY:-python3}; VL_NICE=${VL_NICE:-0}; VL_IDLE_S=${VL_IDLE_S:-240}; VL_STALE_MIN=${VL_STALE_MIN:-90}
VL_STAGES=${VL_STAGES:?no stages}; VET_ARGS=${VET_ARGS:-}
LIVE=$VL_STATE/live                       # worktree of vet-live (shares this repo's remote and credentials)
mkdir -p "$VL_STATE" "$VL_CACHE"
# PROCS processes of one thread each: numpy's BLAS threads would only fight over the same cores
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
log() { echo "[$(date -u +%H:%M:%S) $WORKER] $*" >&2; }
git config user.name >/dev/null || git config user.name "kepler-rewrite bot"
git config user.email >/dev/null || git config user.email "actions@users.noreply.github.com"

# --- git plumbing -------------------------------------------------------------------------------
# pilot-results is ~1 GB of tarballs: fetch its tree only (blobs on demand, partial clone), newest commit only
fetch_results() { git fetch -q --filter=blob:none --depth=1 origin +pilot-results:refs/vl/res; }
# vet-live: newest commit only; every write starts from the remote tip, so no history is needed
fetch_live() {
  if git fetch -q --depth=1 origin +vet-live:refs/vl/live 2>/dev/null; then return 0; fi
  git ls-remote --exit-code -q origin refs/heads/vet-live >/dev/null 2>&1 && return 1    # a network error
  # first worker ever: create the orphan branch (a concurrent creator wins the push race, we retry)
  local t; t=$(printf 'Live vetting of search batches (scripts/vet_live.sh): claims/ = in progress, out/ = vet_periodic.py metrics.\n' |
               git hash-object -w --stdin)
  t=$(printf '100644 blob %s\tREADME.md\n' "$t" | git mktree)
  git push -q origin "$(git commit-tree "$t" -m 'vet-live: start')":refs/heads/vet-live 2>/dev/null
  git fetch -q --depth=1 origin +vet-live:refs/vl/live
}
# live_commit MSG CMD...: run CMD in the vet-live worktree reset to the remote tip, commit, push; retried on
# rejection by redoing CMD on the new tip. CMD returns 3 when there is nothing to do any more (gives 3).
live_commit() {
  local msg=$1 i rc; shift
  for i in 1 2 3 4 5 6 7 8; do
    fetch_live || { sleep $((i * 5)); continue; }
    git -C "$LIVE" checkout -q -f --detach refs/vl/live && git -C "$LIVE" clean -qfdx
    ( cd "$LIVE" && "$@" ); rc=$?
    [ $rc = 3 ] && return 3; [ $rc = 0 ] || return 1
    git -C "$LIVE" add -A . && git -C "$LIVE" commit -qm "$msg" || return 1
    git -C "$LIVE" push -q origin HEAD:refs/heads/vet-live 2>/dev/null && return 0
    sleep $((RANDOM % (3 * i) + 1))
  done
  return 1
}

# --- claims and results (run inside the vet-live worktree by live_commit) -----------------------------------
do_claim() {   # KEY: claim it unless done or claimed (fresh) by someone else since we looked
  [ -e "out/$1.csv" ] && return 3
  if [ -e "claims/$1" ] && [ $(( $(date +%s) - $(awk '{print $2}' "claims/$1") )) -lt $((VL_STALE_MIN * 60)) ]; then return 3; fi
  mkdir -p "claims/$(dirname "$1")"; echo "$WORKER $(date +%s) $(date -u +%FT%TZ)" > "claims/$1"
}
do_result() { # KEY CSV: add the result (unless someone else's is there already) and drop the claim
  [ -e "out/$1.csv" ] || { mkdir -p "out/$(dirname "$1")"; cp "$2" "out/$1.csv"; }
  git rm -q --ignore-unmatch "claims/$1" >/dev/null
}
do_release() { # KEY: drop our claim after a failure, so another worker tries it
  [ -e "claims/$1" ] && [ "$(awk '{print $1}' "claims/$1")" = "$WORKER" ] || return 3
  git rm -q "claims/$1" >/dev/null
}

# --- one batch ---------------------------------------------------------------------------------------
# vet_batch KEY OUTCSV: KEY = stage/pod/bNNNN; writes the metrics CSV; prints "n pass seconds"
vet_batch() {
  local key=$1 out=$2 w=$VL_STATE/work stage pod b t0 n i
  stage=${key%%/*}; b=${key##*/}; pod=${key#*/}; pod=${pod%/*}
  rm -rf "$w"; mkdir -p "$w/stage/$pod/batches" "$w/vet"
  t0=$(date +%s)
  git cat-file blob "refs/vl/res:results/$stage/$pod/batches/$b.tgz" > "$w/stage/$pod/batches/$b.tgz" || return 1
  # integrity: the pod's batches.txt lists each batch's sha256 (absent line: not listed yet, go on)
  local want; want=$(git cat-file blob "refs/vl/res:results/$stage/$pod/batches.txt" 2>/dev/null | awk -v b="$b" '$1 == b {print $3}')
  if [ -n "$want" ] && [ "$want" != "$(sha256sum < "$w/stage/$pod/batches/$b.tgz" | cut -d' ' -f1)" ]; then log "$key: sha256 mismatch"; return 1; fi
  bash tools/analysis/unpack_results.sh "$w/stage" "$w/un" > /dev/null || return 1
  $PY tools/analysis/batch_candidates.py "$w/un" --tce "$VL_STATE/tce.csv" --koi "$VL_STATE/koi.csv" --out "$w/cands.csv" || return 1
  # VL_SIBLINGS=1 (default): every detection of each star of the batch (known ones too: the search masked them all) as
  # vet_periodic.py --siblings rows, so each candidate is vetted with its star's earlier passes cut out (v2.6.5); the
  # candidate rows get a 'pass' column (= pass_). VL_SIBLINGS=0: as before.
  SIBARG=""
  if [ "${VL_SIBLINGS:-1}" != 0 ]; then
    $PY - "$w/un" "$w/sib.csv" <<'PYS' || return 1
import csv, sys
sys.path.insert(0, 'tools/analysis')
import kr_common as kc
status, lines = kc.read_results([sys.argv[1]])
with open(sys.argv[2], 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['kic', 'pass', 'period_d', 'epoch_mjd', 'duration_h'])
    for k in status:
        if status[k][0] != 'ok': continue
        for d in kc.passes(lines.get(k, []), 6):
            if d['det']: w.writerow([k, d['ps'], d['P'], d['E'], d['dur']])
PYS
    awk -F, 'BEGIN { OFS = "," } { sub(/\r$/, "") } NR == 1 { for (i = 1; i <= NF; i++) if ($i == "pass_") c = i; print $0, "pass"; next } { print $0, $c }' \
      "$w/cands.csv" > "$w/cands_p.csv" && mv "$w/cands_p.csv" "$w/cands.csv" || return 1
    SIBARG="--siblings $w/sib.csv"
  fi
  # robust rows only, dealt round-robin to PROCS input files
  awk -F, -v p="$PROCS" -v d="$w/vet" 'NR == 1 { h = $0; for (i = 1; i <= NF; i++) if ($i == "robust") c = i; next }
    $c == 1 { f = d "/in" (n % p) ".csv"; if (!(f in seen)) { print h > f; seen[f] = 1 }; print >> f; n++ }
    END { print n + 0 > d "/n" }' "$w/cands.csv"
  n=$(cat "$w/vet/n")
  # false-alarm stages: vet the light curve the search saw (vet_periodic.py VET_TRANSFORM; FREEZE 2026-12-16)
  case "$stage" in fainv*) export VET_TRANSFORM=invert ;; fascr*) export VET_TRANSFORM=scramble ;; *) unset VET_TRANSFORM ;; esac
  if [ "$n" -gt 0 ]; then
    ls "$w"/vet/in*.csv | sed 's/.*in\([0-9]*\)\.csv/\1/' | nice -n "$VL_NICE" xargs -P "$PROCS" -I{} sh -c \
      "$PY tools/analysis/vet_periodic.py '$w/vet/in{}.csv' --outdir '$w/vet/o{}' --cache '$VL_CACHE' $VET_ARGS $SIBARG > '$w/vet/log{}' 2>&1 || tail -3 '$w/vet/log{}'"
  fi
  # merge the shards (union of columns; a fixed header when nothing was vetted) and refuse a batch where most rows
  # failed with an error (a MAST outage, a broken environment): that would publish noise as a result
  $PY - "$w/vet" "$out" "$n" <<'EOF' || return 1
import collections, csv, glob, sys
d, out, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
rows, keys = [], []
for f in sorted(glob.glob(f'{d}/o*/metrics.csv')):
    for r in csv.DictReader(open(f)):
        rows.append(r); keys += [k for k in r if k not in keys]
err = sum(r.get('fails', '').startswith('error') for r in rows)
if len(rows) != n or (n and err > n / 2):
    top = collections.Counter(r['fails'] for r in rows if r.get('fails', '').startswith('error')).most_common(1)
    sys.exit(f'{len(rows)} of {n} rows vetted, {err} errors ({top[0][0] if top else "-"}): not published')
with open(out, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=keys or ['kic', 'period_d', 'pass', 'fails', 'warn', 'vet_cfg']); w.writeheader(); w.writerows(rows)
print(n, sum(r.get('pass') == '1' for r in rows))
EOF
  # drop this batch's light curves: every star is searched (so vetted) in one batch only
  for i in $(awk '{print $1}' "$w/un/status.txt"); do rm -rf "$VL_CACHE/$(printf %09d "$i")"; done
  echo "$(( $(date +%s) - t0 ))" > "$w/secs"
}

# --- main loop -------------------------------------------------------------------------------------
# Local mode (VL_LOCAL_OUT=DIR, e.g. on a rented Vast CPU machine that holds no GitHub token): branch vet-live is
# only read (to skip batches already vetted); claims and results go to DIR/claims and DIR/out, shared by the
# workers on this machine under a lock; scripts/vet_push_local.sh (run where pushing is allowed) publishes DIR/out.
if [ -n "${VL_LOCAL_OUT:-}" ]; then
  mkdir -p "$VL_LOCAL_OUT/out" "$VL_LOCAL_OUT/claims"
  fetch_live() { git fetch -q --depth=1 origin +vet-live:refs/vl/live 2>/dev/null || git rev-parse -q --verify refs/vl/live >/dev/null || return 0; }
  live_commit() { local msg=$1; shift; ( flock 9; cd "$VL_LOCAL_OUT" && "$@" ) 9> "$VL_LOCAL_OUT/.lock"; }
  do_result() { [ -e "out/$1.csv" ] || { mkdir -p "out/$(dirname "$1")"; cp "$2" "out/$1.csv"; }; rm -f "claims/$1"; }
  do_release() { [ -e "claims/$1" ] && [ "$(awk '{print $1}' "claims/$1")" = "$WORKER" ] || return 3; rm -f "claims/$1"; }
  live_done() { { git rev-parse -q --verify refs/vl/live >/dev/null && git ls-tree -r --name-only refs/vl/live -- out/
                  ( cd "$VL_LOCAL_OUT" && find out -name '*.csv' ); } | sed -nE 's#^out/(.+)\.csv$#\1 done#p'
                ( cd "$VL_LOCAL_OUT" && find claims -type f ) | while read -r p; do
                  t=$(awk '{print $2}' "$VL_LOCAL_OUT/$p"); [ $((now - ${t:-0})) -lt $((VL_STALE_MIN * 60)) ] && echo "${p#claims/} claimed"; done; }
else
  live_done() { git ls-tree -r --name-only refs/vl/live -- out/ | sed -nE 's#^out/(.+)\.csv$#\1 done#p'
                git ls-tree -r refs/vl/live -- claims/ | while read -r _ _ sha p; do
                  t=$(git cat-file blob "$sha" | awk '{print $2}')
                  [ $((now - ${t:-0})) -lt $((VL_STALE_MIN * 60)) ] && echo "${p#claims/} claimed"; done; }
fi

fetch_results && fetch_live || { log "cannot fetch pilot-results / vet-live"; exit 1; }
# a fresh worktree each start (a self-hosted runner may keep a stale one from an earlier job)
if [ -z "${VL_LOCAL_OUT:-}" ]; then
  git worktree remove -f "$LIVE" 2>/dev/null; rm -rf "$LIVE"; git worktree prune
  git worktree add -q --detach "$LIVE" refs/vl/live || exit 1
fi
git fetch -q --filter=blob:none --depth=1 origin +data:refs/vl/data &&
  git cat-file blob refs/vl/data:data/dr25_tce.csv > "$VL_STATE/tce.csv" &&
  git cat-file blob refs/vl/data:data/dr25_koi.csv > "$VL_STATE/koi.csv" || { log "cannot read DR25 lists from branch data"; exit 1; }
declare -A failed=()                                     # batches that failed here: not retried by this worker
log "stages: $VL_STAGES; $PROCS processes; stop at $(date -u -d @"$STOP" +%FT%TZ)"
while [ "$(date +%s)" -lt "$STOP" ]; do
  fetch_results && fetch_live || { sleep 30; continue; }
  now=$(date +%s)
  waiting=$(
    { for s in $VL_STAGES; do git ls-tree -r --name-only refs/vl/res -- "results/$s/"; done |
        sed -nE 's#^results/(.+)/batches/(b[0-9]+)\.tgz$#\1/\2 all#p'
      live_done
    } | awk '{ s[$1] = s[$1] " " $2 } END { for (k in s) if (s[k] == " all") print k }')
  for k in "${!failed[@]}"; do waiting=$(grep -vxF "$k" <<< "$waiting"); done
  if [ -z "$waiting" ]; then log "nothing waiting; sleep $VL_IDLE_S s"; sleep "$VL_IDLE_S"; continue; fi
  key=$(shuf -n1 <<< "$waiting")                          # random pick: concurrent workers rarely collide
  live_commit "claim $key by $WORKER" do_claim "$key"; rc=$?
  [ $rc = 0 ] || { [ $rc = 1 ] && log "claim $key: push failed"; continue; }
  log "vetting $key ($(wc -l <<< "$waiting") waiting)"
  res=$VL_STATE/result.csv; rm -f "$res"
  np=$(vet_batch "$key" "$res" 2> "$VL_STATE/err" | tail -1); ok=$?; cat "$VL_STATE/err" >&2
  if [ $ok = 0 ] && [ -s "$res" ]; then
    set -- $np; secs=$(cat "$VL_STATE/work/secs")
    msg="vetted $key n=$1 pass=$2 s=$secs procs=$PROCS worker=$WORKER"
    if live_commit "$msg" do_result "$key" "$res"; then log "$msg"; else log "push of $key failed: claim goes stale"; fi
  else
    # the reason goes into the commit message: job logs are not readable until a job ends
    why=$(grep -v '^ *$' "$VL_STATE/err" 2>/dev/null | tail -1 | tr -cd '[:print:]' | cut -c1-150)
    failed[$key]=1; log "$key failed ($why); claim released"
    live_commit "release $key by $WORKER: $why" do_release "$key"
  fi
done
log "stop time reached"
