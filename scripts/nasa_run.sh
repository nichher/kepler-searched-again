#!/bin/bash
# Resumable NASA-path run on a self-hosted runner (oracle / laptop / rockpro64 workflows).  usage: nasa_run.sh CONF
# CONF is a KEY=VALUE file parsed as data (scripts/oracle/conf.sh): STAGE LIST NJOBS OCT_TIMEOUT KR_INVERT KR_FAST_TPS
#   MAX_TRIES (default 2: attempts per star before it is left as failed) PUBLISH_MIN (default 15; 0 = no branch push).
# What it guarantees (pattern of oracle-shards b49234ad: per-star accounting, loud failure):
#  * results live in $NASA_STATE_ROOT/$STAGE (default ~/.kr-nasa-state/$STAGE), OUTSIDE the runner's temp dir and never
#    wiped: a re-run of the same stage skips every star whose result starts "status KIC ok" (scripts/star_common.sh keeps it);
#  * on a fresh disk the finished stars are first restored from the branch nasa-results (nasa/$STAGE/stars/);
#  * partial/fail results are kept in prev/ and retried, at most MAX_TRIES attempts per star in total;
#  * each finished star is pushed to branch nasa-results every PUBLISH_MIN minutes by a background loop and once more at the
#    end (needs GH_TOKEN = github.token and `contents: write`; no push if GH_TOKEN is unset -> warning only);
#  * the run FAILS (exit 1, FAILED marker, ::error:: list) unless every star of LIST has status ok;
#  * output for the artifact step: $RUNNER_TEMP/nasa-out/ (FAILED file iff incomplete).
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd); root=$(dirname "$here")
cd "$root"
. "$here/oracle/conf.sh"
read_conf "${1:?conf file}" STAGE LIST NJOBS OCT_TIMEOUT KR_INVERT KR_FAST_TPS MAX_TRIES PUBLISH_MIN || exit 1
: "${STAGE:?}" "${LIST:?}"
case "$STAGE" in *[!A-Za-z0-9_-]*|'') echo "::error::bad STAGE '$STAGE'"; exit 1;; esac
MAX_TRIES=${MAX_TRIES:-2}; PUBLISH_MIN=${PUBLISH_MIN:-15}
STATE=${NASA_STATE_ROOT:-$HOME/.kr-nasa-state}/$STAGE
OUT=$STATE; ART=${RUNNER_TEMP:-/tmp}/nasa-out
mkdir -p "$OUT/stars" "$OUT/prev" "$OUT/fail"; rm -rf "$ART"; mkdir -p "$ART"
REPO_URL=${REPO_URL:-https://github.com/${GITHUB_REPOSITORY:-nichher/kepler-tps-rewrite}}

grep -o '^[0-9]*' "$LIST" | sort -u > "$STATE/list.txt"
total=$(wc -l < "$STATE/list.txt")
[ "$total" -gt 0 ] || { echo "::error::LIST $LIST has no stars"; exit 1; }

# 1. restore from the results branch if this disk has nothing for the stage (runner replaced / disk lost)
if [ -z "$(ls -A "$OUT/stars" 2>/dev/null)" ]; then
  d=$(mktemp -d); if git clone -q --depth 1 -b nasa-results "$REPO_URL" "$d" 2>/dev/null && [ -d "$d/nasa/$STAGE/stars" ]; then
    cp "$d/nasa/$STAGE/stars/"*.txt "$OUT/stars/" 2>/dev/null; cp "$d/nasa/$STAGE/fail/"*.log "$OUT/fail/" 2>/dev/null
    echo "restored $(ls "$OUT/stars" | wc -l) star results of stage $STAGE from branch nasa-results"
  fi; rm -rf "$d"
fi

# 2. decide what to run: ok stays; partial/fail are retried while attempts < MAX_TRIES
is_ok() { head -1 "$OUT/stars/$1.txt" 2>/dev/null | grep -qE "^status $1 ok( |$)"; }
: > "$STATE/todo.txt"; skipped=0; giveup=0
while read -r k; do
  if is_ok "$k"; then skipped=$((skipped + 1)); continue; fi
  if [ -f "$OUT/stars/$k.txt" ]; then
    tries=$(ls "$OUT/prev/$k."*.txt 2>/dev/null | wc -l)
    if [ $((tries + 1)) -ge "$MAX_TRIES" ]; then giveup=$((giveup + 1)); echo "$k: $((tries + 1)) attempts already ($(head -1 "$OUT/stars/$k.txt" | cut -c1-80)); not retried"; continue; fi
    mv -f "$OUT/stars/$k.txt" "$OUT/prev/$k.$(date +%s).txt"
  fi
  echo "$k" >> "$STATE/todo.txt"
done < "$STATE/list.txt"
todo=$(wc -l < "$STATE/todo.txt")
echo "stage $STAGE: $total stars in $LIST; $skipped already ok (skipped), $giveup out of attempts, $todo to run"

# 3. settings, memory-aware parallelism (3 GB per star + 3 GB spare, one core free)
export LC_ALL=C KR_FAST_TPS=${KR_FAST_TPS:-1} KR_MEX_LOG=1 OCT_TIMEOUT=${OCT_TIMEOUT:-5400} KR_INVERT=${KR_INVERT:-0}
export WORK_ROOT=${RUNNER_TEMP:-/tmp}/work-$STAGE OUT
rm -rf "$WORK_ROOT"; mkdir -p "$WORK_ROOT"      # scratch only (the finished results are in $OUT)
memjobs=$(awk '/MemAvailable/ { print int(($2 / 1024 - 3000) / 3000) }' /proc/meminfo)
n=${NJOBS:-$(( $(nproc) / 2 - 1 ))}; [ "$n" -gt "$memjobs" ] && n=$memjobs; [ "$n" -lt 1 ] && n=1
[ "$n" -gt "$todo" ] && [ "$todo" -gt 0 ] && n=$todo

publish() {   # push new/changed results to branch nasa-results; never fatal
  [ "$PUBLISH_MIN" -gt 0 ] || return 0
  [ -n "${GH_TOKEN:-}" ] || { echo "::warning::GH_TOKEN unset: results not pushed to nasa-results"; return 0; }
  "$here/nasa_publish.sh" "$OUT" "$STAGE" "$REPO_URL" || echo "::warning::publish to nasa-results failed (results stay in $OUT)"
}
pubpid=""
if [ "$PUBLISH_MIN" -gt 0 ] && [ "$todo" -gt 0 ]; then
  ( while sleep $((PUBLISH_MIN * 60)); do publish; done ) & pubpid=$!
fi
trap '[ -z "$pubpid" ] || kill "$pubpid" 2>/dev/null' EXIT

# 4. run
start=$(date +%s)
if [ "$todo" -gt 0 ]; then
  echo "running $todo stars, $n at a time (nproc $(nproc), MemAvailable-based cap $memjobs)"
  nice -n 19 xargs -P "$n" -I{} bash -c 'scripts/nasa_star.sh {} "$OUT" || true' < "$STATE/todo.txt"
fi
el=$(( $(date +%s) - start ))
[ -z "$pubpid" ] || { kill "$pubpid" 2>/dev/null; pubpid=""; }

# 5. accounting (every star of the list classified; nothing is "assumed fine")
nok=0; npart=0; nfail=0; nmiss=0; : > "$ART/FAILED.tmp"
while read -r k; do
  f=$OUT/stars/$k.txt
  if [ ! -f "$f" ]; then nmiss=$((nmiss + 1)); echo "$k missing (no result file)" >> "$ART/FAILED.tmp"
  elif is_ok "$k"; then nok=$((nok + 1))
  else
    st=$(head -1 "$f" | awk '{ print $3 }'); [ "$st" = partial ] && npart=$((npart + 1)) || nfail=$((nfail + 1))
    echo "$k $(head -1 "$f" | cut -c1-120)" >> "$ART/FAILED.tmp"
  fi
done < "$STATE/list.txt"
{ echo "stage $STAGE total $total ok $nok partial $npart fail $nfail missing $nmiss; this run: $todo started, $n parallel, wall ${el}s"
  echo "per-star search_s (ok stars, this disk):"
  for k in $(cat "$STATE/list.txt"); do is_ok "$k" && awk -v k="$k" '$1 == "star" { print k, $5 }' "$OUT/stars/$k.txt"; done | sort -k2 -n | awk '{ a[NR] = $2 } END { if (NR) printf "n %d min %.0f median %.0f max %.0f\n", NR, a[1], a[int((NR + 1) / 2)], a[NR] }'
  python3 -I -c 'import numpy, astropy; print("numpy", numpy.__version__, "astropy", astropy.__version__)' 2>/dev/null
} | tee "$ART/SUMMARY.txt"
mkdir -p "$ART/stars" "$ART/fail"; cp "$OUT/stars/"*.txt "$ART/stars/" 2>/dev/null; cp "$OUT/fail/"*.log "$ART/fail/" 2>/dev/null; cp "$STATE/list.txt" "$ART/"
publish
if [ $((npart + nfail + nmiss)) -gt 0 ]; then
  mv "$ART/FAILED.tmp" "$ART/FAILED"
  echo "::error::stage $STAGE INCOMPLETE: $npart partial, $nfail failed, $nmiss missing of $total (see FAILED in the artifact)"; cat "$ART/FAILED"
  exit 1
fi
rm -f "$ART/FAILED.tmp"; echo "stage $STAGE complete: all $total stars ok"
