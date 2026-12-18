#!/bin/bash
# One cbp-full shard (same steps and output format as .github/workflows/cbp-full.yml), for oracle-shards.yml.
# usage: cbp_shard.sh PART NSHARDS OUTDIR   (PY = python with numpy scipy astropy wotan; run from repo root)
# OUTDIR/cbp-part-PART/{data.tgz.enc,k.bin.enc}: the same encrypted files the hosted cbp-part-N artifacts hold.
set -uo pipefail
part=$1; nsh=$2; out=$3; PY=${PY:-python3}; W=${CBP_WORKERS:-4}
o=$(mktemp -d "${RUNNER_TEMP:-/tmp}/cbp$part.XXXX"); lc=$o/lc; mkdir -p "$lc"
source data/cbp/run.conf
$PY - "$part" "$nsh" "$o/shard.csv" <<'PYEOF'
import csv, sys
part, n, dst = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
rows = list(csv.DictReader(open('data/cbp/villanova_all.csv')))
sel = [r for i, r in enumerate(rows) if i % n == part]
with open(dst, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(sel)
print('part', part, 'stars in shard:', len(sel))
PYEOF
$PY -I tools/analysis/cbp/cbp_fetch.py "$o/shard.csv" "$lc" 8 > "$o/fetch.log" 2>&1 || true
echo "part $part fetched: $(grep -c ' ok ' "$o/fetch.log") ok, $(grep -c ERR "$o/fetch.log") errors"
timeout 260m $PY -I tools/analysis/cbp/cbp_search.py "$o/shard.csv" "$lc" data/cbp/glitch_intervals.csv "$o/ev.csv" $W || echo "part $part search exit $?"
if [ -n "${CBP_INJ_RUN:-}" ]; then
  CBP_INJ=$CBP_INJ_RUN timeout 120m $PY -I tools/analysis/cbp/cbp_search.py "$o/shard.csv" "$lc" data/cbp/glitch_intervals.csv "$o/ev_inj.csv" $W || echo "part $part inj exit $?"
fi
n=$(wc -l < "$o/ev_status.txt" 2>/dev/null || echo 0); echo "part $part searched: $n stars"
d=$out/cbp-part-$part; mkdir -p "$d"
( cd "$o" && tar czf data.tgz ev*.csv ev*_status.txt fetch.log 2>/dev/null || tar czf data.tgz --files-from /dev/null
  openssl rand -hex 32 > k.bin
  openssl enc -aes-256-cbc -pbkdf2 -salt -in data.tgz -out "$d/data.tgz.enc" -pass file:k.bin
  openssl pkeyutl -encrypt -pubin -inkey "$OLDPWD/tools/analysis/cbp/cbp_pub.pem" \
    -pkeyopt rsa_padding_mode:oaep -pkeyopt rsa_oaep_md:sha256 -in k.bin -out "$d/k.bin.enc"
  rm -f k.bin )
rm -rf "$o"
[ "$n" -gt 0 ]
