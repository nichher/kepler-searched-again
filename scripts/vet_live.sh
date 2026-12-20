#!/bin/bash
# Vet search results as they land: scripts/vet_live.sh WORKER_NAME PROCS STOP_EPOCH
#
# Until STOP_EPOCH (unix seconds) this loop looks at branch pilot-results for result batches
# (results/<stage>/<pod>/batches/bNNNN.tgz) of the stages in VL_STAGES and vets each one once, shared with
# any number of other workers through branch vet-live (an orphan results branch):
#   claims/<stage>/<pod>/bNNNN       "worker epoch time": being vetted; older than VL_STALE_MIN (90) minutes
#                                    without a result counts as abandoned and may be taken over
#   out/<stage>/<pod>/bNNNN.csv.enc  vet_periodic.py metrics of the batch's robust candidates (header only if none),
#   out/<stage>/<pod>/bNNNN.csv.key  ENCRYPTED (from 2026-12-20): scripts/vl_encrypt.sh, keys/cmb_pub.pem, the re-vet /
#                                    combined-pass scheme; decrypt locally with scripts/vl_collect.sh (private key)
#   out/<stage>/<pod>/bNNNN.st       plain status only: rows vetted, errors, seconds, procs, worker, code, sha256
#   (out/<stage>/<pod>/bNNNN.csv     plaintext results published before 2026-12-20 (main06-09, cov1/2 ...): left as they are)
# Nothing star-level is published in plain any more: not in out/, commit messages (batch key, rows, errors, seconds)
# or the job log (errors are printed with 5-9 digit numbers, i.e. KIC IDs, replaced by <id>).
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
#   VL_LIVE_BRANCH  claims/results branch (vet-live)                 VL_ENCRYPT  1 (default); 0 only with VL_LOCAL_OUT
#   VL_RESULTS_DIR  read the batches from DIR/<stage>/<pod>/batches/bNNNN.tgz (+ batches.txt) instead of branch
#               pilot-results: the combined pass, whose results exist only as encrypted artifacts (decrypt locally with
#               /home/claude/cmb_collect.sh, then scripts/vl_cmb_prepare.sh; stages <STAGE>_<pass>, e.g. cmbfullv1_flip).
#               Only the flip/flipx controls may be vetted on a public runner; real/ext passes on a private machine only.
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
VL_LIVE_BRANCH=${VL_LIVE_BRANCH:-vet-live}; VL_ENCRYPT=${VL_ENCRYPT:-1}; VL_RESULTS_DIR=${VL_RESULTS_DIR:-}
if [ "$VL_ENCRYPT" = 0 ] && [ -z "${VL_LOCAL_OUT:-}" ]; then echo "vet_live.sh: VL_ENCRYPT=0 is for local mode only (results are published)" >&2; exit 1; fi
[ -z "$VL_RESULTS_DIR" ] || VL_RESULTS_DIR=$(cd "$VL_RESULTS_DIR" && pwd) || exit 1
LIVE=$VL_STATE/live                       # worktree of vet-live (shares this repo's remote and credentials)
mkdir -p "$VL_STATE" "$VL_CACHE"
VL_STATE=$(cd "$VL_STATE" && pwd); VL_CACHE=$(cd "$VL_CACHE" && pwd); LIVE=$VL_STATE/live
# PROCS processes of one thread each: numpy's BLAS threads would only fight over the same cores
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
log() { echo "[$(date -u +%H:%M:%S) $WORKER] $*" >&2; }
# redact: 5-9 digit numbers (KIC IDs) out of anything that goes to the job log or a commit message
redact() { sed -E ':a; s/(^|[^0-9A-Za-z_])[0-9]{5,9}([^0-9]|$)/\1<id>\2/; ta'; }
git config user.name >/dev/null || git config user.name "kepler-rewrite bot"
git config user.email >/dev/null || git config user.email "actions@users.noreply.github.com"

# --- git plumbing -------------------------------------------------------------------------------
# pilot-results is ~1 GB of tarballs: fetch its tree only (blobs on demand, partial clone), newest commit only
fetch_results() { [ -n "$VL_RESULTS_DIR" ] && return 0; git fetch -q --filter=blob:none --depth=1 origin +pilot-results:refs/vl/res; }
# res_list STAGE: batch paths "results/<stage>/<pod>/batches/bNNNN.tgz"; res_cat PATH: a file of the results tree
res_list() { if [ -n "$VL_RESULTS_DIR" ]; then (cd "$VL_RESULTS_DIR" && find "$1" -path '*/batches/b*.tgz' 2>/dev/null | sed 's#^#results/#')
             else git ls-tree -r --name-only refs/vl/res -- "results/$1/"; fi; }
res_cat() { if [ -n "$VL_RESULTS_DIR" ]; then cat "$VL_RESULTS_DIR/${1#results/}"; else git cat-file blob "refs/vl/res:$1"; fi; }
# vet-live: newest commit only; every write starts from the remote tip, so no history is needed
fetch_live() {
  if git fetch -q --depth=1 origin +$VL_LIVE_BRANCH:refs/vl/live 2>/dev/null; then return 0; fi
  git ls-remote --exit-code -q origin "refs/heads/$VL_LIVE_BRANCH" >/dev/null 2>&1 && return 1    # a network error
  # first worker ever: create the orphan branch (a concurrent creator wins the push race, we retry)
  local t; t=$(printf 'Live vetting of search batches (scripts/vet_live.sh): claims/ = in progress, out/ = vet_periodic.py metrics (encrypted: scripts/vl_collect.sh).\n' |
               git hash-object -w --stdin)
  t=$(printf '100644 blob %s\tREADME.md\n' "$t" | git mktree)
  git push -q origin "$(git commit-tree "$t" -m 'vet-live: start')":refs/heads/$VL_LIVE_BRANCH 2>/dev/null
  git fetch -q --depth=1 origin +$VL_LIVE_BRANCH:refs/vl/live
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
    git -C "$LIVE" push -q origin "HEAD:refs/heads/$VL_LIVE_BRANCH" 2>/dev/null && return 0
    sleep $((RANDOM % (3 * i) + 1))
  done
  return 1
}

# --- claims and results (run inside the vet-live worktree by live_commit) -----------------------------------
do_claim() {   # KEY: claim it unless done or claimed (fresh) by someone else since we looked
  [ -e "out/$1.csv" ] || [ -e "out/$1.csv.enc" ] && return 3
  if [ -e "claims/$1" ] && [ $(( $(date +%s) - $(awk '{print $2}' "claims/$1") )) -lt $((VL_STALE_MIN * 60)) ]; then return 3; fi
  mkdir -p "claims/$(dirname "$1")"; echo "$WORKER $(date +%s) $(date -u +%FT%TZ)" > "claims/$1"
}
put_result() { # KEY CSV: the result files (encrypted + plain status from $VL_STATE/enc.*; plaintext only if VL_ENCRYPT=0)
  [ -e "out/$1.csv" ] || [ -e "out/$1.csv.enc" ] && return 0
  mkdir -p "out/$(dirname "$1")"
  if [ "$VL_ENCRYPT" = 0 ]; then cp "$2" "out/$1.csv"; return 0; fi
  cp "$VL_STATE/enc.enc" "out/$1.csv.enc" && cp "$VL_STATE/enc.key" "out/$1.csv.key" && cp "$VL_STATE/enc.st" "out/$1.st"
}
do_result() { # KEY CSV: add the result (unless someone else's is there already) and drop the claim
  put_result "$1" "$2" || return 1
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
  res_cat "results/$stage/$pod/batches/$b.tgz" > "$w/stage/$pod/batches/$b.tgz" || return 1
  # integrity: the pod's batches.txt lists each batch's sha256 (absent line: not listed yet, go on)
  local want; want=$(res_cat "results/$stage/$pod/batches.txt" 2>/dev/null | awk -v b="$b" '$1 == b {print $3}')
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
  # combined pass (VL_RESULTS_DIR, scripts/vl_cmb_prepare.sh): <STAGE>_flip / <STAGE>_flipx searched the inverted curve
  case "$stage" in fainv*|*_flip|*_flipx) export VET_TRANSFORM=invert ;; fascr*) export VET_TRANSFORM=scramble ;; *) unset VET_TRANSFORM ;; esac
  if [ "$n" -gt 0 ]; then
    ls "$w"/vet/in*.csv | sed 's/.*in\([0-9]*\)\.csv/\1/' | nice -n "$VL_NICE" xargs -P "$PROCS" -I{} sh -c \
      "$PY tools/analysis/vet_periodic.py '$w/vet/in{}.csv' --outdir '$w/vet/o{}' --cache '$VL_CACHE' $VET_ARGS $SIBARG > '$w/vet/log{}' 2>&1 || tail -3 '$w/vet/log{}' >&2"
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
print(n, sum(r.get('pass') == '1' for r in rows), err)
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
  fetch_live() { git fetch -q --depth=1 origin +$VL_LIVE_BRANCH:refs/vl/live 2>/dev/null || git rev-parse -q --verify refs/vl/live >/dev/null || return 0; }
  live_commit() { local msg=$1; shift; ( flock 9; cd "$VL_LOCAL_OUT" && "$@" ) 9> "$VL_LOCAL_OUT/.lock"; }
  do_result() { put_result "$1" "$2" || return 1; rm -f "claims/$1"; }
  do_release() { [ -e "claims/$1" ] && [ "$(awk '{print $1}' "claims/$1")" = "$WORKER" ] || return 3; rm -f "claims/$1"; }
  live_done() { { git rev-parse -q --verify refs/vl/live >/dev/null && git ls-tree -r --name-only refs/vl/live -- out/
                  ( cd "$VL_LOCAL_OUT" && find out -name '*.csv' -o -name '*.csv.enc' ); } | sed -nE 's#^out/(.+)\.csv(\.enc)?$#\1 done#p'
                ( cd "$VL_LOCAL_OUT" && find claims -type f ) | while read -r p; do
                  t=$(awk '{print $2}' "$VL_LOCAL_OUT/$p"); [ $((now - ${t:-0})) -lt $((VL_STALE_MIN * 60)) ] && echo "${p#claims/} claimed"; done; }
else
  live_done() { git ls-tree -r --name-only refs/vl/live -- out/ | sed -nE 's#^out/(.+)\.csv(\.enc)?$#\1 done#p'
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
    { for s in $VL_STAGES; do res_list "$s"; done |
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
  np=$(vet_batch "$key" "$res" 2> "$VL_STATE/err" | tail -1); ok=$?; redact < "$VL_STATE/err" >&2
  if [ $ok = 0 ] && [ -s "$res" ] && [ "$VL_ENCRYPT" != 0 ]; then
    # encrypt before anything is published; a failure here publishes nothing (the batch is released)
    rm -f "$VL_STATE"/enc.*
    if es=$(bash scripts/vl_encrypt.sh "$res" "$VL_STATE/enc" 2> "$VL_STATE/err"); then
      set -- $np; e3=${3:-0}; set -- $es
      echo "key=$key rows=${np%% *} errors=$e3 secs=$(cat "$VL_STATE/work/secs") procs=$PROCS worker=$WORKER code=$(git rev-parse --short=12 HEAD) sha256=$1 bytes=$2" > "$VL_STATE/enc.st"
    else ok=1; fi
  fi
  if [ $ok = 0 ] && [ -s "$res" ]; then
    set -- $np; secs=$(cat "$VL_STATE/work/secs")
    # no pass count in plain (a batch of one or two rows would give the rows' verdicts away)
    msg="vetted $key n=$1 errors=${3:-0} s=$secs procs=$PROCS worker=$WORKER"
    if live_commit "$msg" do_result "$key" "$res"; then log "$msg"; else log "push of $key failed: claim goes stale"; fi
  else
    # the reason goes into the commit message: job logs are not readable until a job ends
    why=$(grep -v '^ *$' "$VL_STATE/err" 2>/dev/null | tail -1 | tr -cd '[:print:]' | redact | cut -c1-150)
    failed[$key]=1; log "$key failed ($why); claim released"
    live_commit "release $key by $WORKER: $why" do_release "$key"
  fi
done
log "stop time reached"
