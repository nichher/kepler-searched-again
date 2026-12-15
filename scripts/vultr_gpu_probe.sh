#!/bin/bash
# ACTION=gpuprobe (.github/workflows/vultr.yml): what Cloud GPU can this Vultr account rent right now?
# 1. every GPU plan type the API lists (vcg; also any plan whose id or gpu_type names a GPU), with price,
#    the regions it is offered in and the regions where it is in stock (/regions/<r>/availability);
# (PROBE_PLAN picks the plan to test; default the cheapest in stock)
# 2. account limits Vultr reports; 3. if PROBE_CREATE=1: create the cheapest in-stock GPU plan once,
#    print Vultr's exact answer (quota, stock or ok), and destroy it at once (trap; label kr-gpuprobe-<run>).
# The key goes to api.vultr.com on curl's stdin only, never printed.
set -uo pipefail
T=${RUNNER_TEMP:-/tmp}; LABEL=kr-gpuprobe-${GITHUB_RUN_ID:-local}; ID=""
api() {   # api METHOD PATH [JSON] -> body on stdout; prints HTTP code and Vultr's error on failure
  local m=$1 p=$2 d=${3:-} code args
  args=(-sS --max-time 60 -X "$m" -o "$T/b" -w '%{http_code}' -H @-)
  [ -n "$d" ] && args+=(-H 'Content-Type: application/json' --data "$d")
  code=$(printf 'Authorization: Bearer %s\n' "$VULTR_API_KEY" | curl "${args[@]}" "https://api.vultr.com/v2/$p") || code=000
  if [ "${code:0:1}" = 2 ]; then cat "$T/b"; rm -f "$T/b"; return 0; fi
  echo "HTTP $code from $m $p: $(jq -r '.error? // empty' "$T/b" 2>/dev/null | head -c 400)" >&2; rm -f "$T/b"; return 1
}
# destroy: retries for up to 5 min (a fresh instance is "locked" while it installs and refuses DELETE with 409)
del_inst() { local i; for i in $(seq 1 20); do api DELETE "instances/$1" > /dev/null && { echo "destroyed $1"; return 0; }; sleep 15; done
             echo "DESTROY FAILED for $1: destroy it in the console" >&2; return 1; }
destroy() { [ -n "$ID" ] && del_inst "$ID"; ID=""; }
trap destroy EXIT
# leftovers from earlier probes (label kr-gpuprobe-<run id>); never touches other instances
for old in $(api GET "instances?per_page=500" | jq -r '.instances[]? | select(.label | startswith("kr-gpuprobe-")) | .id'); do echo "leftover probe instance $old"; del_inst "$old"; done
echo "== account"; api GET account | jq '{balance: .account.balance, pending_charges: .account.pending_charges}'
echo "== instances on the account now (each counts toward Vultr's monthly fee limit at its monthly price)"
api GET "plans?type=all&per_page=500" | jq -r '.plans[] | "\(.id) \(.monthly_cost)"' > "$T/allplans.txt" || true
api GET "instances?per_page=500" | jq -r '.instances[]? | "\(.id) \(.label) \(.plan) \(.status) \(.region)"' | while read -r id l p st r; do
  m=$(grep -m1 "^$p " "$T/allplans.txt" | cut -d' ' -f2); echo "$id $l $p $st $r monthly \$${m:-?}"; done
echo "== all plans that look like GPU plans (any type)"
for t in vcg all; do api GET "plans?type=$t&per_page=500" || true; done | jq -s -r '
  [.[].plans[]? | select((.type // "") == "vcg" or ((.id // "") | test("gpu|vcg|a16|a40|l40|a100|h100"; "i")) or (.gpu_type != null))]
  | unique_by(.id) | sort_by(.monthly_cost)[]
  | "\(.id)  type \(.type)  \(.gpu_type // "-") \(.gpu_vram_gb // "-")GB  vcpu \(.vcpu_count)  $\(.monthly_cost / 730 | . * 1000 | round / 1000)/h  offered in: \(.locations | join(" "))"' | tee "$T/gpu_plans.txt"
echo "(count: $(grep -c . "$T/gpu_plans.txt"))"
echo "== in stock now, per region (GPU plans only)"
regions=$(api GET "regions?per_page=500" | jq -r '.regions[].id')
: > "$T/instock.txt"
for r in $regions; do
  a=$(api GET "regions/$r/availability" 2>/dev/null | jq -r '[.available_plans // [] | .[] | select(startswith("vcg-"))] | join(" ")')
  [ -n "$a" ] && { echo "$r: $a"; for p in $a; do echo "$p $r" >> "$T/instock.txt"; done; }
done
[ -s "$T/instock.txt" ] || echo "(no region reports any GPU plan in stock for this account)"
if [ "${PROBE_CREATE:-0}" = 1 ] && [ -s "$T/instock.txt" ]; then
  if [ -n "${PROBE_PLAN:-}" ]; then read -r plan region < <(grep -m1 "^$PROBE_PLAN " "$T/instock.txt"); fi
  [ -n "${plan:-}" ] || read -r plan region < <(while read -r p r; do c=$(grep -m1 "^$p " "$T/gpu_plans.txt" | grep -oE '\$[0-9.]+/h' | tr -d '$/h'); echo "${c:-999} $p $r"; done < "$T/instock.txt" | sort -n | head -1 | cut -d' ' -f2-)
  os=$(api GET "os?per_page=500" | jq -r '[.os[] | select(.name | startswith("Ubuntu 24.04")) | select(.arch == "x64")][0].id')
  if [ "${PROBE_TINY:-0}" = 1 ]; then
    echo "== headroom test: smallest CPU plan vc2-1c-1gb (\$5/month) in $region, destroyed at once"
    tb=$(jq -nc --arg r "$region" --argjson o "$os" --arg l "$LABEL" '{region: $r, plan: "vc2-1c-1gb", os_id: $o, label: $l, tags: ["kr-auto"], backups: "disabled"}')
    if tout=$(api POST instances "$tb"); then ID=$(echo "$tout" | jq -r '.instance.id // empty'); echo "TINY CREATE OK ($ID): some room is left under the limit"; sleep 10; destroy
    else echo "TINY CREATE REFUSED: no room at all under the limit"; fi
  fi
  echo "== test create: $plan in $region (destroyed at once)"
  body=$(jq -nc --arg r "$region" --arg p "$plan" --argjson o "$os" --arg l "$LABEL" '{region: $r, plan: $p, os_id: $o, label: $l, tags: ["kr-auto"], backups: "disabled"}')
  if out=$(api POST instances "$body"); then ID=$(echo "$out" | jq -r '.instance.id // empty'); echo "CREATE OK: instance $ID ($plan, $region): this plan can be rented"
  else echo "CREATE REFUSED (Vultr's answer above)"; fi
  sleep 20; destroy
elif [ "${PROBE_CREATE:-0}" = 1 ]; then
  echo "== test create skipped: nothing in stock"
fi
echo "== instances labelled kr-gpuprobe now:"; api GET "instances?per_page=500" | jq -r --arg l "$LABEL" '.instances[]? | select(.label == $l) | "\(.id) \(.status)"' ; echo "(end)"
