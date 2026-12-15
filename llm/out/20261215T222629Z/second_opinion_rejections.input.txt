# Second opinion on three rejected code-review findings

Context: a single-owner public GitHub repo re-runs NASA's Kepler transit search (TPS). An earlier code review
made findings; we rejected three of them (in part). You are an independent reviewer. For EACH item below, judge
from the code shown whether our rejection is sound. If it is not, give ONE concrete change you recommend and the
concrete failure it prevents (a scenario that can actually happen with this code), not a general best practice.
Be short: at most ~150 words per item. Format:

## Item N
Verdict: REJECTION SOUND | REJECTION WRONG | PARTLY WRONG
Reason: ...
Recommended change (if any): ...

---------------------------------------------------------------------------------------------------------------
## Item 1 - vultr-nasa review finding 7 (part)

Finding: "Namespace leftover-cleanup tags by repository/workflow, and require an expired lease timestamp before
destroying a 'leftover' instance."

Our rejection: we rejected namespacing by repository because the Vultr account is used only by this repo.
(Context: the in-job cleanup step destroys every instance tagged kr-auto with a kr-nasa-* label except this
run's own label, with no age check; the job runs in GitHub concurrency group `vultr-nasa` with
cancel-in-progress false, so only one nasa job runs at a time. A scheduled reaper on main destroys kr-nasa-* /
kr-gpuprobe-* instances older than 6 h; no job lives past 350 min.) Please also say whether the "expired lease
timestamp" half of the finding is needed given the concurrency group.

### scripts/vultr_nasa.sh (lines 1-58, 110-124, 213-243)
```bash
     1	#!/bin/bash
     2	# Runner side of .github/workflows/vultr.yml, ACTION=nasa: rent ONE Vultr CPU VM, run NASA's TPS there
     3	# (scripts/vultr_nasa_vm.sh), bring the results back, ALWAYS destroy the VM. docs/vultr_nasa.md.
     4	# Usage: scripts/vultr_nasa.sh settings|cleanup|create|start|poll|fetch|destroy
     5	# VULTR_API_KEY is read only by the API steps (settings, cleanup, create, destroy). It is sent to
     6	# api.vultr.com on curl's stdin (never on a command line), never printed, never sent to the VM.
     7	# State between steps: $GITHUB_ENV (VM_ID, KEY_ID, VM_IP, ...) and $RUNNER_TEMP.
     8	set -uo pipefail
     9	T=${RUNNER_TEMP:-/tmp}
    10	LABEL=kr-nasa-${GITHUB_RUN_ID:-local}-${GITHUB_RUN_ATTEMPT:-1}   # instance label = ssh key name
    11	TAG=kr-auto
    12	KEYF=$T/kr_vm_key
    13	SSHO=(-i "$KEYF" -o BatchMode=yes -o StrictHostKeyChecking=accept-new -o UserKnownHostsFile="$T/kr_known_hosts"
    14	      -o ConnectTimeout=20 -o ServerAliveInterval=30 -o ServerAliveCountMax=4 -o LogLevel=ERROR)
    15	setenv() { echo "$1=$2" >> "${GITHUB_ENV:-/dev/null}"; export "$1=$2"; }
    16	# the key stays a shell variable: not exported to curl, jq, ssh or anything else this script starts
    17	export -n VULTR_API_KEY 2>/dev/null || true
    18	die() { echo "ERROR: $*" >&2; exit 1; }
    19	
    20	# api METHOD PATH [JSON]: body on stdout; HTTP >= 300 -> only Vultr's error text on stderr, return 1;
    21	# the last HTTP code is in $T/api.code (000 = no answer). The response body file is removed (a create
    22	# reply holds the VM's root password, which is never needed: we log in with our own key).
    23	# Retries: GET and DELETE on network errors, 429 and 5xx; POST only on 429, because a POST whose answer
    24	# was lost may have created something (callers then look it up by label instead of posting again).
    25	# API_TRIES / API_MAX_TIME shorten this in the destroy step, which runs against a deadline.
    26	api() {
    27	  local m=$1 p=$2 d=${3:-} code try args
    28	  [ -n "${VULTR_API_KEY:-}" ] || die "VULTR_API_KEY is not set"
    29	  for try in $(seq 1 "${API_TRIES:-5}"); do
    30	    args=(-sS --max-time "${API_MAX_TIME:-60}" -X "$m" -o "$T/api.body" -w '%{http_code}' -H @-)
    31	    [ -n "$d" ] && args+=(-H 'Content-Type: application/json' --data "$d")
    32	    code=$(printf 'Authorization: Bearer %s\n' "$VULTR_API_KEY" | curl "${args[@]}" "https://api.vultr.com/v2/$p") || code=000
    33	    echo "$code" > "$T/api.code"
    34	    case "$code" in
    35	      2??) cat "$T/api.body" 2>/dev/null; rm -f "$T/api.body"; return 0;;
    36	      429) sleep $(( try * 5 ));;
    37	      000|5??) [ "$m" = POST ] && break; sleep $(( try * 5 ));;
    38	      *) break;;
    39	    esac
    40	  done
    41	  echo "api $m $p: HTTP $code $(jq -r '.error? // empty' "$T/api.body" 2>/dev/null | head -c 300)" >&2
    42	  rm -f "$T/api.body"; return 1
    43	}
    44	lastcode() { cat "$T/api.code" 2>/dev/null || echo 000; }
    45	balance() { api GET account | jq -r '"account: balance \(.account.balance) (negative = credit left), pending charges \(.account.pending_charges)"' || true; }
    46	ours() {     # instances of this automation: tag kr-auto and label kr-nasa-*; "id label status created"
    47	  api GET "instances?per_page=500" | jq -r --arg t "$TAG" \
    48	    '.instances[]? | select(((.tags // []) | index($t)) and (.label | startswith("kr-nasa-"))) | "\(.id) \(.label) \(.status) \(.date_created)"'
    49	}
    50	destroy_id() {   # destroy one instance, retrying while it is still being built (locked)
    51	  local id=$1 i
    52	  for i in $(seq 1 15); do
    53	    api DELETE "instances/$id" > /dev/null && { echo "destroyed instance $id"; return 0; }
    54	    if ! api GET "instances/$id" > /dev/null 2>&1 && [ "$(lastcode)" = 404 ]; then echo "instance $id is gone"; return 0; fi
    55	    sleep 20
    56	  done
    57	  echo "could not destroy instance $id" >&2; return 1
    58	}
   110	cmd_cleanup() {   # leftovers of earlier crashed runs (never this run's)
   111	  local id label rest n=0 bad=0 key
   112	  while read -r id label rest; do
   113	    [ -n "$id" ] || continue
   114	    [ "$id" = LISTFAIL ] && die "could not list instances: not creating a VM without checking for leftovers"
   115	    [ "$label" = "$LABEL" ] && continue
   116	    echo "leftover instance from an earlier run: $label ($id, $rest)"
   117	    destroy_id "$id" && n=$((n + 1)) || bad=$((bad + 1))
   118	  done < <(ours || echo "LISTFAIL")
   119	  for key in $(api GET "ssh-keys?per_page=500" | jq -r --arg l "$LABEL" '.ssh_keys[]? | select((.name | startswith("kr-nasa-")) and .name != $l) | .id'); do
   120	    api DELETE "ssh-keys/$key" > /dev/null && echo "deleted leftover ssh key $key"
   121	  done
   122	  echo "cleanup: destroyed $n leftover instance(s)"
   123	  [ "$bad" = 0 ] || die "$bad leftover instance(s) could not be destroyed: not creating another VM"
   124	}
   213	cmd_destroy() {   # if: always(); destroys by id and by label, deletes the key, then proves nothing is left
   214	  local id rest rc=0 left i keys
   215	  API_TRIES=3 API_MAX_TIME=20   # each call at most ~1.5 min; the step has 15 min (the scheduled reaper is the backstop)
   216	  rm -f "$KEYF" "$KEYF.pub" "$T/kr_known_hosts"
   217	  if [ -n "${VM_ID:-}" ]; then destroy_id "$VM_ID" || rc=1; fi
   218	  while read -r id rest; do   # a create that answered after the step died, or any other copy of this run
   219	    [ -n "$id" ] && [ "$id" != "${VM_ID:-}" ] && { echo "also destroying $id ($rest)"; destroy_id "$id" || rc=1; }
   220	  done < <(ours | awk -v l="$LABEL" '$2 == l')
   221	  for id in $({ echo "${KEY_ID:-}"; api GET "ssh-keys?per_page=500" | jq -r --arg l "$LABEL" '.ssh_keys[]? | select(.name == $l) | .id'; } | sort -u); do
   222	    api DELETE "ssh-keys/$id" > /dev/null && echo "deleted ssh key $id"
   223	  done
   224	  keys=$(api GET "ssh-keys?per_page=500" | jq -r --arg l "$LABEL" '.ssh_keys[]? | select(.name == $l) | .id') || keys="?"
   225	  [ -z "$keys" ] || { echo "WARNING: ssh key $LABEL still registered ($keys): the next run or the reaper deletes it" >&2; }
   226	  for i in 1 2 3 4 5 6; do   # a destroyed instance can take a moment to leave the list
   227	    sleep 10
   228	    left=$(ours) || { echo "ERROR: could not list instances to check" >&2; exit 1; }
   229	    [ -z "$left" ] && break
   230	  done
   231	  echo "== instances with tag $TAG now:"; [ -n "$left" ] && echo "$left" || echo "(none)"
   232	  if [ -n "${VM_START:-}" ] && [ -n "${PRICE:-}" ]; then
   233	    awk -v s="$VM_START" -v n="$(date +%s)" -v p="$PRICE" 'BEGIN { h = (n - s) / 3600; printf "VM ran %.2f h: about $%.2f\n", h, h * p }'
   234	  fi
   235	  balance
   236	  [ -z "$left" ] || { echo "ERROR: instances with tag $TAG remain: destroy them in the Vultr console" >&2; exit 1; }
   237	  exit $rc
   238	}
   239	
   240	case "${1:-}" in
   241	  settings|cleanup|create|start|poll|fetch|destroy) "cmd_$1";;
   242	  *) die "usage: $0 settings|cleanup|create|start|poll|fetch|destroy";;
   243	esac
```

### .github/workflows/vultr-reaper.yml (on main)
```yaml
name: Vultr reaper (scheduled; destroys this repo's VMs that outlived their job)
# Backstop for .github/workflows/vultr.yml (ACTION=nasa) and the GPU probe: their own destroy step runs inside
# the job and can be lost with the runner. A job is killed after 350 min, so an instance labelled kr-nasa-* or
# kr-gpuprobe-* that is older than 6 h belongs to no running job: destroy it, and delete kr-nasa-* ssh keys of
# the same age. Touches nothing else on the account. Costs nothing.
on:
  schedule:
    - cron: '17,47 * * * *'
  workflow_dispatch:
permissions:
  contents: read
jobs:
  reap:
    runs-on: ubuntu-24.04
    timeout-minutes: 15
    env:
      VULTR_API_KEY: ${{ secrets.VULTR_API_KEY }}
    steps:
      - name: Destroy expired instances and keys
        run: |
          set -uo pipefail
          [ -n "${VULTR_API_KEY:-}" ] || { echo "no VULTR_API_KEY: nothing to do"; exit 0; }
          api() { printf 'Authorization: Bearer %s\n' "$VULTR_API_KEY" | curl -sS --max-time 30 -X "$1" -H @- -o /tmp/b -w '%{http_code}' "https://api.vultr.com/v2/$2"; }
          cut=$(date -u -d '6 hours ago' +%s); rc=0
          code=$(api GET 'instances?per_page=500'); [ "$code" = 200 ] || { echo "list failed: HTTP $code"; exit 1; }
          jq -r '.instances[]? | select(.label | test("^kr-(nasa|gpuprobe)-")) | "\(.id) \(.label) \(.date_created)"' /tmp/b > /tmp/inst
          echo "== instances of this repo: $(grep -c . /tmp/inst)"; cat /tmp/inst
          while read -r id label created; do
            [ "$(date -u -d "$created" +%s)" -lt "$cut" ] || continue
            echo "expired: $label ($id, created $created)"
            for i in 1 2 3 4 5; do c=$(api DELETE "instances/$id"); case "$c" in 2??|404) echo "  destroyed ($c)"; break;; esac; echo "  HTTP $c"; sleep 30; done
            case "$c" in 2??|404) ;; *) rc=1;; esac
          done < /tmp/inst
          code=$(api GET 'ssh-keys?per_page=500'); [ "$code" = 200 ] || { echo "key list failed: HTTP $code"; exit 1; }
          jq -r '.ssh_keys[]? | select(.name | startswith("kr-nasa-")) | "\(.id) \(.name) \(.date_created)"' /tmp/b > /tmp/keys
          while read -r id name created; do
            [ "$(date -u -d "$created" +%s)" -lt "$cut" ] || continue
            c=$(api DELETE "ssh-keys/$id"); echo "expired key $name: HTTP $c"
          done < /tmp/keys
          rm -f /tmp/b; exit $rc
```

---------------------------------------------------------------------------------------------------------------
## Item 2 - vultr-nasa review finding 5 (part)

Finding: "Keep the binding MAX_USD cap in a protected secret / environment, not in mutable repo config
(vultr.conf)."

Our rejection: the account's free credit is the real spending cap, and the repo is single-owner (only the owner
can push to the vultr-run trigger branch; forks get no secrets and cannot trigger a push workflow here).

### vultr.conf
```bash
# Settings for .github/workflows/vultr.yml (push to branch vultr-run). docs/vultr_nasa.md.
# ACTION=list: read-only listing (free). ACTION=nasa: rent ONE CPU VM, NASA's TPS on LIST, VM always destroyed.
ACTION=list
# --- ACTION=nasa only ---
PLAN=voc-g-32c-128gb-640s-amd      # 32 vCPU, 128 GB, ~$1.315/h (RAM for ~30 stars side by side)
LIST=data/lists/nasa_cmp150.txt
STAGE=nasacmp1
RUN_MIN=270                        # minutes the search may run on the VM (max 270)
MAX_USD=8                          # refuse to start if price/h * (RUN_MIN + 30) / 60 is above this
# NJOBS=30                         # stars at a time (default: vCPUs - 2, capped by RAM at 3 GB per star)
# REGION=ewr                       # default: first region that has PLAN available (US east first)
OCT_TIMEOUT=9000                   # seconds per star (the slowest NASA-path star on Vast took 5,489 s)
KR_INVERT=0
```
### scripts/vultr_nasa.sh (lines 59-108: conf and the price guard)
```bash
    59	conf() {
    60	  [ -f vultr.conf ] || die "vultr.conf missing"
    61	  source vultr.conf
    62	  PLAN=${PLAN:-voc-g-32c-128gb-640s-amd}; RUN_MIN=${RUN_MIN:-270}; MAX_USD=${MAX_USD:-8}
    63	  [[ "${STAGE:-}" =~ ^[A-Za-z0-9._-]+$ ]] || die "STAGE must be set (letters, digits, . _ -)"
    64	  [[ "${LIST:-}" =~ ^data/[A-Za-z0-9._/-]+$ ]] && [ -f "$LIST" ] || die "LIST must be a file under data/ ($LIST)"
    65	  [[ "$RUN_MIN" =~ ^[0-9]+$ ]] && [ "$RUN_MIN" -ge 10 ] && [ "$RUN_MIN" -le 270 ] \
    66	    || die "RUN_MIN must be 10..270 (setup 30 + search + poll/fetch/destroy must end well inside 350 min)"
    67	  [ -z "${NJOBS:-}" ] || [[ "$NJOBS" =~ ^[0-9]+$ ]] || die "NJOBS must be a number"
    68	  [[ "$MAX_USD" =~ ^[0-9]+([.][0-9]+)?$ ]] || die "MAX_USD must be a number"
    69	  [[ "$PLAN" =~ ^[a-z0-9-]+$ ]] || die "bad PLAN"
    70	}
    71	
    72	cmd_settings() {
    73	  conf
    74	  local plan price est os region r prefer locs
    75	  setenv JOB_START "$(date +%s)"
    76	  # the VM's search must end by then: setup (<= 30 min) + RUN_MIN, leaving ~25 min for fetch and destroy
    77	  setenv DEADLINE $(( JOB_START + (RUN_MIN + 30) * 60 ))
    78	  setenv STAGE "$STAGE"; setenv LIST "$LIST"; setenv PLAN "$PLAN"; setenv RUN_MIN "$RUN_MIN"; setenv LABEL "$LABEL"
    79	  balance
    80	  plan=$(for t in voc vc2 vhf vhp; do api GET "plans?type=$t&per_page=500"; done | jq -s -c --arg p "$PLAN" '[.[].plans[]? | select(.id == $p)][0] // empty')
    81	  [ -n "$plan" ] || die "plan $PLAN not found"
    82	  price=$(jq -r 'if (.hourly_cost | type) == "number" and .hourly_cost > 0 then .hourly_cost
    83	                  elif (.monthly_cost | type) == "number" and .monthly_cost > 0 then .monthly_cost / 730
    84	                  else empty end' <<< "$plan")
    85	  [[ "$price" =~ ^[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$ ]] && awk -v h="$price" 'BEGIN { exit !(h > 0) }' \
    86	    || die "no usable price for plan $PLAN ('$price'): not starting"
    87	  # billed time: setup (30) + RUN_MIN + poll, fetch and destroy (30): the job's 350-minute limit at most
    88	  est=$(awk -v h="$price" -v m="$RUN_MIN" 'BEGIN { printf "%.2f", h * (m + 60) / 60 }')
    89	  echo "plan $PLAN: $(jq -r '"\(.vcpu_count) vCPU, \(.ram) MB RAM"' <<< "$plan"), \$$(printf '%.3f' "$price")/h; RUN_MIN $RUN_MIN -> at most ~\$$est (MAX_USD $MAX_USD)"
    90	  awk -v e="$est" -v m="$MAX_USD" 'BEGIN { exit !(e <= m) }' || die "estimated \$$est is above MAX_USD=$MAX_USD: not starting"
    91	  setenv PRICE "$price"
    92	  os=$(api GET "os?per_page=500" | jq -r '[.os[] | select(.arch == "x64" and (.name | test("^Ubuntu 24\\.04")))][0].id // empty')
    93	  [ -n "$os" ] || die "Ubuntu 24.04 x64 not in Vultr's OS list"
    94	  echo "OS: Ubuntu 24.04 x64 (id $os)"; setenv OS_ID "$os"
    95	  # region: REGION from vultr.conf, else the first of the plan's locations (US east first: the light curves
    96	  # come from STScI's S3 bucket in us-east-1) that reports the plan as available now
    97	  locs=$(jq -r '.locations[]' <<< "$plan")
    98	  prefer="${REGION:-} ewr atl mia ord dfw sjc lax sea $locs"
    99	  region=""
   100	  for r in $prefer; do
   101	    grep -qx "$r" <<< "$locs" || continue
   102	    if api GET "regions/$r/availability" | jq -e --arg p "$PLAN" '.available_plans | index($p)' > /dev/null; then region=$r; break; fi
   103	  done
   104	  [ -n "$region" ] || die "plan $PLAN is not available in any of its regions now ($(echo $locs))"
   105	  echo "region: $region"; setenv REGION "$region"
   106	  echo "list: $LIST ($(grep -c '^[0-9]' "$LIST") stars), stage $STAGE, NJOBS ${NJOBS:-auto}, OCT_TIMEOUT ${OCT_TIMEOUT:-9000}"
   107	  echo "search ends by $(date -u -d "@$DEADLINE" +%FT%TZ) at the latest"
   108	}
```
### .github/workflows/vultr.yml
```yaml
name: Vultr (read-only listing, or ACTION=nasa - NASA path on one rented CPU VM)
# Push to branch vultr-run. vultr.conf at the repo root says what to do:
#   ACTION=list  read-only listing of account, instances and plans (costs nothing)
#   ACTION=nasa  rent ONE CPU VM (PLAN), run NASA's own TPS on LIST there, bring out/<STAGE>/stars back as
#                artifact vultr-nasa-results, ALWAYS destroy the VM. Spends money: docs/vultr_nasa.md.
on:
  push:
    branches: [vultr-run]
permissions:
  contents: read
jobs:
  conf:
    runs-on: ubuntu-24.04
    timeout-minutes: 5
    outputs:
      action: ${{ steps.c.outputs.action }}
    steps:
      - uses: actions/checkout@v4
        with:
          persist-credentials: false
      - id: c
        name: Read vultr.conf
        run: |
          ACTION=list; [ -f vultr.conf ] && source vultr.conf
          case "${ACTION:-list}" in list|nasa) ;; *) echo "unknown ACTION=$ACTION (list or nasa)"; exit 1;; esac
          echo "ACTION=${ACTION:-list}"; echo "action=${ACTION:-list}" >> "$GITHUB_OUTPUT"

  list:
    needs: conf
    if: needs.conf.outputs.action == 'list'
    runs-on: ubuntu-24.04
    timeout-minutes: 30
    env:
      VULTR_API_KEY: ${{ secrets.VULTR_API_KEY }}
    steps:
      - uses: actions/checkout@v4
        with:
          persist-credentials: false
      - name: Account, GPU and CPU plans (read-only)
        run: |
          # header on curl's stdin, so the key never appears on a command line
          api() { printf 'Authorization: Bearer %s\n' "$VULTR_API_KEY" | curl -sS --max-time 60 -H @- "https://api.vultr.com/v2/$1"; }
          echo "== account"; api account | jq '{balance: .account.balance, pending_charges: .account.pending_charges, acls: .account.acls}'
          echo "== instances"; api instances | jq -r '.instances[]? | "\(.id) \(.label) \(.plan) \(.status) tags \((.tags // []) | join(","))"'
          echo "== GPU plans (cheapest 25)"
          api "plans?type=vcg&per_page=500" | jq -r '[.plans[] | {id, vcpu_count, ram, gpu_type, gpu_vram_gb, monthly_cost, hourly: (.monthly_cost / 730), locs: (.locations | length)}] | sort_by(.hourly) | .[:25][] | "\(.id)  vcpu \(.vcpu_count)  ram \(.ram)  \(.gpu_type) \(.gpu_vram_gb)GB  $\(.hourly | . * 1000 | round / 1000)/h  regions \(.locs)"'
          echo "== CPU plans with >= 16 vCPU (cheapest per vCPU, 20)"
          for t in vc2 vhf vhp voc; do api "plans?type=$t&per_page=500"; done | jq -s -r '[.[].plans[]? | select(.vcpu_count >= 16) | {id, vcpu_count, ram, hourly: (.monthly_cost / 730), pcpu: (.monthly_cost / 730 / .vcpu_count), locs: (.locations | length)}] | sort_by(.pcpu) | .[:20][] | "\(.id)  vcpu \(.vcpu_count)  ram \(.ram)  $\(.hourly | . * 1000 | round / 1000)/h  ($\(.pcpu | . * 10000 | round / 10000)/vCPU-h)  regions \(.locs)"'
          echo "== bare metal (cheapest 10)"
          api "plans-metal?per_page=500" | jq -r '[.plans_metal[]? | {id, cpu_threads, ram, hourly: (.monthly_cost / 730), locs: (.locations | length)}] | sort_by(.hourly) | .[:10][] | "\(.id)  threads \(.cpu_threads)  ram \(.ram)  $\(.hourly | . * 1000 | round / 1000)/h  regions \(.locs)"'

  nasa:
    needs: conf
    if: needs.conf.outputs.action == 'nasa'
    runs-on: ubuntu-24.04
    timeout-minutes: 350
    # one paid run at a time: a second push waits (so its leftover cleanup never hits a VM still in use)
    concurrency: {group: vultr-nasa, cancel-in-progress: false}
    steps:
      - uses: actions/checkout@v4
        with:
          persist-credentials: false
      - name: Settings, price check, region and OS
        env:
          VULTR_API_KEY: ${{ secrets.VULTR_API_KEY }}
        run: scripts/vultr_nasa.sh settings
      - name: Destroy leftovers of earlier runs (tag kr-auto)
        timeout-minutes: 15
        env:
          VULTR_API_KEY: ${{ secrets.VULTR_API_KEY }}
        run: scripts/vultr_nasa.sh cleanup
      - name: Create the VM (fresh ssh key)
        timeout-minutes: 40
        env:
          VULTR_API_KEY: ${{ secrets.VULTR_API_KEY }}
        run: scripts/vultr_nasa.sh create
      - name: Start the NASA-path run on the VM (detached)
        timeout-minutes: 5
        run: scripts/vultr_nasa.sh start
      - name: Wait for the search (progress every 60 s)
        run: scripts/vultr_nasa.sh poll
      - name: Fetch results and summary
        if: always()
        timeout-minutes: 10
        run: scripts/vultr_nasa.sh fetch
      # destroy right after fetch: the results are on the runner, the upload does not need the VM
      - name: Destroy the VM and the ssh key, prove none is left
        if: always()
        timeout-minutes: 15
        env:
          VULTR_API_KEY: ${{ secrets.VULTR_API_KEY }}
        run: scripts/vultr_nasa.sh destroy
      - name: Keep results
        if: always()
        timeout-minutes: 10
        uses: actions/upload-artifact@v4
        with:
          name: vultr-nasa-results
          path: ${{ runner.temp }}/out
          if-no-files-found: warn
```

---------------------------------------------------------------------------------------------------------------
## Item 3 - vet-v22 review finding 2

Finding: "half_z does not compare mission halves: the split is the median of the observed accepted transit
times. It should split at a fixed temporal midpoint of the usable mission time and require events on both
sides."

Our rejection: the median split gives equal counts and so the most statistical power against a depth that
changes with time; a fixed calendar midpoint would leave one side nearly empty for stars observed in only part
of the mission. A test shows the median split still catches a signal that stops halfway through (with and
without a missing quarter). The check fails a candidate (label half-mission) when half_z > 4; it is meant to
catch stellar/neighbour variability or systematics that mimic a transit in part of the data.
Note: in this code `tr` holds one tuple (n, depth, err, quarter) per transit window with >= 50 % coverage;
`keep` is the clip mask from the depth-consistency test (at most max(1, 2 %) transits dropped).

### tools/analysis/vet_periodic.py (lines 299-345)
```python
   299	        out['cen_offset_pix'] = np.nan
   300	    # v2.2 consistency (stellar or neighbour variability passes the box tests): depth in the two halves of
   301	    # the mission, in the four seasons (each season puts the star on another CCD, with another aperture),
   302	    # and a box of the same duration at phase 0.5 (a sinusoid shows as a brightening there, a signal at
   303	    # half the period as an equal dip). Per-transit errors scaled by sqrt(null_chi2red) as in the verdict.
   304	    # v2.3: on the transits kept by the clip above (one bad transit is tolerated here too; half_z_all and
   305	    # season_p_all keep the unclipped values), seasons from the quarter of each transit's own cadences
   306	    # (a transit made of two quarters' cadences is left out of the season test).
   307	    if not _sub and len(tr) >= 2:
   308	        n_ = np.array([x[0] for x in tr]); d_ = np.array([x[1] for x in tr]); e_ = np.array([x[2] for x in tr])
   309	        q_ = np.array([x[3] for x in tr])
   310	        s2 = out.get('null_chi2red', np.nan); e_ = e_ * math.sqrt(max(1.0, s2) if np.isfinite(s2) else 1.0)
   311	        tc = ep + n_ * P
   312	        usable = np.isfinite(d_) & np.isfinite(e_) & (e_ > 0)
   313	
   314	        def wm(sel):
   315	            sel = sel & usable
   316	            if not sel.any():
   317	                return np.nan, np.nan
   318	            w = 1 / e_[sel] ** 2
   319	            return np.sum(w * d_[sel]) / np.sum(w), 1 / math.sqrt(np.sum(w))
   320	
   321	        def groups(sub):
   322	            # halves: split at the median time of the transits used (equal counts: the split with the most
   323	            # power against a depth that changes with time; a fixed calendar midpoint would leave one side
   324	            # nearly empty for stars observed in part of the mission)
   325	            sub = sub & usable
   326	            if sub.sum() < 2:
   327	                return np.nan, np.nan, np.nan
   328	            h = np.median(tc[sub]); d1, e1 = wm(sub & (tc < h)); d2, e2 = wm(sub & (tc >= h)); dall, _ = wm(sub)
   329	            hz = abs(d1 - d2) / math.hypot(e1, e2) if np.isfinite(d1 + d2) else np.nan
   330	            chi, k, sd = 0.0, 0, []
   331	            for sn in range(4):
   332	                ds, es = wm(sub & (q_ >= 0) & (q_ % 4 == sn))
   333	                if np.isfinite(ds):
   334	                    chi += ((ds - dall) / es) ** 2; k += 1; sd.append(ds)
   335	            sp = float(stats.chi2.sf(chi, k - 1)) if k >= 2 else np.nan
   336	            smf = min(sd) / dall if k >= 2 and dall > 0 else np.nan
   337	            return hz, sp, smf
   338	        hz, sp, smf = groups(keep.copy())
   339	        hza, spa, _ = groups(np.ones(len(d_), bool))
   340	        r = lambda x, n: round(x, n) if np.isfinite(x) else np.nan
   341	        out['half_z'] = r(hz, 2); out['half_z_all'] = r(hza, 2)
   342	        out['season_p'] = float('%.3g' % sp) if np.isfinite(sp) else np.nan
   343	        out['season_p_all'] = float('%.3g' % spa) if np.isfinite(spa) else np.nan
   344	        out['season_minfrac'] = r(smf, 3)
   345	        c2 = dict(c); c2['epoch_mjd'] = ep + P / 2
```
### tests/py/test_vet_periodic.py (fake light curve: 4 quarters of 88 d at 93-d spacing; and the half tests)
```python
     1	#!/usr/bin/env python3
     2	"""vet_periodic on synthetic light curves (no network): a real 400 ppm transit passes, and the
     3	centroid statistic is about 1 when the centroid is pure noise (it was ~sqrt(n_tr) too large)."""
     4	import math, os, sys
     5	import numpy as np
     6	sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
     7	import vet_periodic as vp  # noqa: E402
     8	
     9	
    10	def fake_lc(seed, depth=400e-6, P=5.0, ep=55000.3, dur_h=3.0, cen_shift=0.0, other=None, red=0.0):
    11	    rng = np.random.default_rng(seed)
    12	    t = np.concatenate([55000 + 93 * q + np.arange(0, 88, vp.CAD) for q in range(4)])
    13	    qt = np.concatenate([np.full(np.arange(0, 88, vp.CAD).size, q) for q in range(4)])
    14	    ph = (t - ep + 0.5 * P) % P - 0.5 * P
    15	    intr = np.abs(ph) < 0.5 * dur_h / 24
    16	    pdc = 1 + 150e-6 * rng.standard_normal(t.size); pdc[intr] -= depth
    17	    if red:   # correlated noise on ~1 h scales (AR(1)): the out-of-transit scatter alone underestimates it
    18	        x = np.zeros(t.size); a = math.exp(-vp.CAD / (1 / 24)); g = rng.standard_normal(t.size) * red * math.sqrt(1 - a * a)
    19	        for i in range(1, t.size):
    20	            x[i] = a * x[i - 1] + g[i]
    21	        pdc += x
    22	    if other:   # a second planet (P2, ep2, dur2_h, depth2)
    23	        P2, ep2, d2, dep2 = other
    24	        pdc[np.abs((t - ep2 + 0.5 * P2) % P2 - 0.5 * P2) < 0.5 * d2 / 24] -= dep2
    25	    sap = pdc + 20e-6 * rng.standard_normal(t.size)
    26	    cx = 500 + 1e-3 * rng.standard_normal(t.size); cy = 300 + 1e-3 * rng.standard_normal(t.size)
    27	    cx[intr] += cen_shift
    28	    return dict(t=t, pdc=pdc, sap=sap, q=np.zeros(t.size, int), qt=qt, cx=cx, cy=cy)
    29	
    30	
    31	def run(lc, P=5.0, ep=55000.3, dur_h=3.0, others=()):
    32	    vp.load_lc = lambda files: {k: v.copy() for k, v in lc.items()}
    33	    out, _ = vp.vet(dict(kic='1', period_d=P, epoch_mjd=ep, duration_h=dur_h), [], others)
    34	    vp.verdict(out, 3)
    35	    return out
    36	
    37	
    38	def test_transit_passes():
    39	    o = run(fake_lc(1))
    40	    assert o['n_tr'] > 60, o
    95	# ---- v2.3 (review of v2.2) ----------------------------------------------------------------------------
    96	def window(lc, tc, dur_h=3.0):
    97	    return np.abs(lc['t'] - tc) < 0.5 * dur_h / 24
    98	
    99	
   100	def test_v23_one_flare_clipped_from_half_and_season():
   101	    # a real 400 ppm planet; one transit sits on a 3,000 ppm flare. The depth test clips it (one bad transit
   102	    # is tolerated); the half-mission and season checks must use the same clipped set (v2.2 failed
   103	    # half-mission and seasonal on it). odd-even (v2.1, unclipped) still fails on this flare: not changed here.
   104	    lc = fake_lc(7)
   105	    lc['pdc'][window(lc, 55000.3 + 3 * 5.0)] += 6000e-6
   106	    o = run(lc)
   107	    assert o['n_clip'] >= 1, o
   108	    assert o['half_z_all'] > 4 and o['season_p_all'] < 1e-3, o          # what v2.2 saw
   109	    assert o['half_z'] < 4 and o['season_p'] > 1e-3, o
   110	    assert not {'half-mission', 'seasonal'} & set(o['fails'].split()), o
   111	
   112	
   113	def test_v23_half_split_catches_a_signal_that_stops():
   114	    # the transit is there only in the first two quarters: half-mission fails, with full coverage and with
   115	    # the second quarter missing (the split is at the median time of the transits used)
   116	    for drop_q1 in (False, True):
   117	        lc = fake_lc(8)
   118	        late = lc['t'] > 55000 + 93 * 2 - 2
   119	        ph = (lc['t'] - 55000.3 + 2.5) % 5.0 - 2.5
   120	        lc['pdc'][late & (np.abs(ph) < 1.5 / 24)] += 400e-6      # undo the transit in quarters 2-3
   121	        if drop_q1:
   122	            lc['q'][lc['qt'] == 1] = 1
   123	        o = run(lc)
   124	        assert o['half_z'] > 4 and 'half-mission' in o['fails'], (drop_q1, o)
   125	
   126	
   127	def test_v23_few_transits_half_split():
   128	    # 3 to 6 transits of a constant 2,000 ppm planet: halves defined (1 vs 2 for three), nothing fails
   129	    for P, ep in ((120.0, 55040.3), (90.0, 55010.3), (70.0, 55010.3)):
   130	        o = run(fake_lc(9, depth=2000e-6, P=P, ep=ep), P=P, ep=ep)
   131	        assert 3 <= o['n_tr'] <= 6 and np.isfinite(o['half_z']), (P, o)
   132	        assert not {'half-mission', 'seasonal', 'antiphase', 'half-period'} & set(o['fails'].split()), (P, o)
   133	
```
