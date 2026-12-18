#!/bin/bash
# One cbp-full shard (same steps and output format as .github/workflows/cbp-full.yml), for oracle-shards.yml.
# usage: cbp_shard.sh PART NSHARDS OUTDIR   (PY = python with numpy scipy astropy wotan; run from repo root)
#
# Success (exit 0) means the shard's FULL star list is accounted for: every star fetched and searched (and injected,
# when CBP_INJ_RUN is set) -- see scripts/oracle/cbp_account.py. Then, and only then:
#   OUTDIR/cbp-part-PART/{data.tgz.enc,k.bin.enc,MANIFEST.sha256,DONE}
# (data.tgz.enc/k.bin.enc are the same encrypted files the hosted cbp-part-N artifacts hold; DONE is written last).
# Any failure (search/inject exit code, OOM kill, timeout, fetch error left after one retry, missing stars, tar/openssl
# failure) exits nonzero, creates NO cbp-part-PART directory, and leaves OUTDIR/FAILED-cbp-part-PART with logs only
# (fetch.log, status files, accounting.txt, REASON; never ev*.csv or keys).
set -euo pipefail
part=${1:?part}; nsh=${2:?nshards}; out=${3:?outdir}; PY=${PY:-python3}; W=${CBP_WORKERS:-4}
PFX=${ARTIFACT_PREFIX:-cbp-part-}
here=$(cd "$(dirname "$0")" && pwd)
case "$part$nsh$W" in ''|*[!0-9]*) echo "bad numeric args: part=$part nshards=$nsh workers=$W" >&2; exit 2;; esac
[ "$part" -lt "$nsh" ] || { echo "part $part >= nshards $nsh" >&2; exit 2; }
CBP_INJ_RUN=; RUN_TAG=
# shellcheck source=scripts/oracle/conf.sh
. "$here/conf.sh"
read_conf data/cbp/run.conf CBP_INJ_RUN RUN_TAG
case "$CBP_INJ_RUN" in *[!0-9]*) echo "bad CBP_INJ_RUN '$CBP_INJ_RUN'" >&2; exit 2;; esac
mkdir -p "$out"
o=$(mktemp -d "${RUNNER_TEMP:-/tmp}/cbp$part.XXXX"); lc=$o/lc; mkdir -p "$lc"
REASON="unexpected error (line unknown)"
trap 'REASON="unexpected error at line $LINENO"' ERR
finish() {
  local rc=$? f x
  if [ "$rc" -ne 0 ]; then
    f=${out:?}/FAILED-${PFX:?}${part:?}
    rm -rf "${out:?}/${PFX:?}${part:?}" "${f:?}"; mkdir -p "$f"
    echo "part $part FAILED rc=$rc: $REASON" | tee "$f/REASON" >&2
    for x in fetch.log fetch2.log ev_status.txt ev_inj_status.txt accounting.txt; do
      if [ -f "$o/$x" ]; then cp "$o/$x" "$f/"; fi
    done
  fi
  rm -rf "${o:?}"
  exit "$rc"
}
trap finish EXIT

"$PY" - "$part" "$nsh" "$o/shard.csv" "$o/expected_kics.txt" <<'PYEOF'
import csv, sys
part, n, dst, kl = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
rows = list(csv.DictReader(open('data/cbp/villanova_all.csv')))
sel = [r for i, r in enumerate(rows) if i % n == part]
with open(dst, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(sel)
open(kl, 'w').write(''.join(f"{int(r['kic'])}\n" for r in sel))
print('part', part, 'stars in shard:', len(sel))
if not sel:
    sys.exit('empty shard')
PYEOF
nexp=$(wc -l < "$o/expected_kics.txt")

# fetch: errors are data; retried once, then counted as missing (not searched) by cbp_account.py
REASON="fetch step crashed"
rc=0; "$PY" -I tools/analysis/cbp/cbp_fetch.py "$o/shard.csv" "$lc" 8 > "$o/fetch.log" 2>&1 || rc=$?
# a fetcher that dies (OOM 137, timeout 124) after writing some 'ok' lines must not look like success
[ "$rc" -eq 0 ] || { REASON="fetch exit $rc (137=SIGKILL/OOM, 124=timeout) after $(grep -c ' ok ' "$o/fetch.log" || true) ok lines"; echo "part $part fetch exit $rc"; exit 1; }
if grep -qE '^[0-9]+ ERR' "$o/fetch.log"; then
  { echo kic; grep -E '^[0-9]+ ERR' "$o/fetch.log" | cut -d' ' -f1; } > "$o/retry.csv"
  echo "part $part: retrying $(($(wc -l < "$o/retry.csv") - 1)) fetch errors"
  REASON="fetch retry crashed"
  rc=0; "$PY" -I tools/analysis/cbp/cbp_fetch.py "$o/retry.csv" "$lc" 4 > "$o/fetch2.log" 2>&1 || rc=$?
  [ "$rc" -eq 0 ] || { REASON="fetch retry exit $rc (137=SIGKILL/OOM, 124=timeout)"; echo "part $part fetch retry exit $rc"; exit 1; }
fi
nfe=$({ cat "$o/fetch.log"; if [ -f "$o/fetch2.log" ]; then cat "$o/fetch2.log"; fi; } | awk '/^[0-9]+ /{s[$1]=$2} END{for(k in s) if(s[k]!="ok") n++; print n+0}')
echo "part $part fetched: $((nexp - nfe)) ok of $nexp, $nfe errors"

REASON="search failed or was killed (OOM/timeout/crash)"
rc=0; timeout 260m "$PY" -I tools/analysis/cbp/cbp_search.py "$o/shard.csv" "$lc" data/cbp/glitch_intervals.csv "$o/ev.csv" "$W" || rc=$?
[ "$rc" -eq 0 ] || { REASON="search exit $rc (124=timeout, 137=SIGKILL/OOM)"; echo "part $part search exit $rc"; exit 1; }
if [ -n "$CBP_INJ_RUN" ]; then
  REASON="injection pass failed or was killed"
  rc=0; CBP_INJ=$CBP_INJ_RUN timeout 120m "$PY" -I tools/analysis/cbp/cbp_search.py "$o/shard.csv" "$lc" data/cbp/glitch_intervals.csv "$o/ev_inj.csv" "$W" || rc=$?
  [ "$rc" -eq 0 ] || { REASON="injection exit $rc (124=timeout, 137=SIGKILL/OOM)"; echo "part $part inj exit $rc"; exit 1; }
fi

# every star of the part must be accounted for
REASON="shard incomplete (see accounting.txt)"
acc=(--expected "$o/expected_kics.txt" --fetch "$o/fetch.log")
if [ -f "$o/fetch2.log" ]; then acc+=(--fetch "$o/fetch2.log"); fi
acc+=(--status "$o/ev_status.txt" --events "$o/ev.csv")
if [ -n "$CBP_INJ_RUN" ]; then acc+=(--inj-status "$o/ev_inj_status.txt" --inj-events "$o/ev_inj.csv"); fi
python3 "$here/cbp_account.py" "${acc[@]}" --out "$o/accounting.txt" | sed "s/^/part $part: /"
nsr=$(sed -n 's/.*searched=\([0-9]*\).*/\1/p;1q' "$o/accounting.txt")
echo "part $part searched: $nsr stars (of $nexp)"

# package: tar + AES-256 + RSA-OAEP wrapped key, every step checked; the part dir is created only when all of it worked
REASON="packaging failed"
pk=$o/pkg; mkdir -p "$pk"
files=(ev.csv ev_status.txt fetch.log accounting.txt expected_kics.txt)
if [ -f "$o/fetch2.log" ]; then files+=(fetch2.log); fi
if [ -n "$CBP_INJ_RUN" ]; then files+=(ev_inj.csv ev_inj_status.txt); fi
( cd "$o" && tar czf data.tgz "${files[@]}" ) || { REASON="tar failed"; exit 1; }
openssl rand -hex 32 > "$o/k.bin" || { REASON="openssl rand failed"; exit 1; }
openssl enc -aes-256-cbc -pbkdf2 -salt -in "$o/data.tgz" -out "$pk/data.tgz.enc" -pass "file:$o/k.bin" || { REASON="openssl enc failed"; exit 1; }
openssl pkeyutl -encrypt -pubin -inkey tools/analysis/cbp/cbp_pub.pem \
  -pkeyopt rsa_padding_mode:oaep -pkeyopt rsa_oaep_md:sha256 -in "$o/k.bin" -out "$pk/k.bin.enc" || { REASON="openssl pkeyutl (RSA wrap) failed"; exit 1; }
# round trip with the AES key still held here (the RSA private key is never on this host): must decrypt to a listable tar
openssl enc -d -aes-256-cbc -pbkdf2 -in "$pk/data.tgz.enc" -pass "file:$o/k.bin" | tar tzf - > "$o/tar.list" || { REASON="encrypted data does not decrypt to a valid tar"; exit 1; }
for x in "${files[@]}"; do grep -qx "$x" "$o/tar.list" || { REASON="tar is missing $x"; exit 1; }; done
if [ ! -s "$pk/data.tgz.enc" ] || [ ! -s "$pk/k.bin.enc" ]; then REASON="empty encrypted output"; exit 1; fi
rm -f "${o:?}/k.bin"
( cd "$pk" && sha256sum data.tgz.enc k.bin.enc > MANIFEST.sha256 && sha256sum -c --quiet MANIFEST.sha256 ) || { REASON="manifest failed"; exit 1; }
echo "part=$part expected=$nexp searched=$nsr inj=${CBP_INJ_RUN:-none} tag=${RUN_TAG:-}" > "$pk/DONE.tmp"
d=${out:?}/${PFX:?}${part:?}
rm -rf "${d:?}" "${d:?}.tmp"
{ cp -r "$pk" "$d.tmp" && mv "$d.tmp/DONE.tmp" "$d.tmp/DONE" && mv "$d.tmp" "$d"; } || { rm -rf "${d:?}.tmp" "${d:?}"; REASON="could not stage output dir"; exit 1; }
echo "part $part complete: $nsr/$nexp stars"
