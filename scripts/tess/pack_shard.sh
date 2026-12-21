#!/bin/bash
# pack_shard.sh SHARD: free-runner packing for the TESS FFI Vast search (tools/tess/pack.conf). Jobs = lines
# SHARD*PER+1 .. (SHARD+1)*PER of tools/tess/$JOBS.txt.gz ("p TIC sectors"); each star's QLP light curves -> one binned
# dump (tess_shard.sh mode p, band settings TESS_BANDS) -> $tic.b1.tgz. Output, ENCRYPTED only, to release $TAG:
#   pNNN.tar.enc  tar of the per-star dump tgz files (AES-256-CBC, pbkdf2, fresh random key per shard)
#   pNNN.res.enc  the shard's tessdump/pack/time lines, same key
#   pNNN.key.enc  that key, RSA-OAEP-SHA256 to tools/tess/tess_pub.pem (private key held locally only)
# pNNN.tar.enc is uploaded last: a shard with it is complete and is skipped by a rerun.
set -u -o pipefail
S=$1; source tools/tess/pack.conf
P=$(printf p%03d "$S"); R=$GITHUB_REPOSITORY
[[ "$REL_ID" =~ ^[0-9]+$ ]] || { echo "bad release id"; exit 1; }
have=$(gh api --paginate "repos/$R/releases/$REL_ID/assets?per_page=100" --jq '.[].name') || { echo "could not list release assets"; exit 1; }
if echo "$have" | grep -qx "$P.tar.enc"; then echo "$P already in the release: skipping"; exit 0; fi
zcat tools/tess/$JOBS.txt.gz | awk -v a=$((S * PER + 1)) -v b=$(((S + 1) * PER)) 'NR >= a && NR <= b' > /tmp/jobs.txt
echo "$P: $(wc -l < /tmp/jobs.txt) jobs"
[ -s /tmp/jobs.txt ] || exit 0
export $DUMP_ENV; export TESS_BANDS PACKDIR=/tmp/o/packs
mkdir -p /tmp/o; STOP=$(( $(date +%s) + HOURS * 3600 ))
bash scripts/tess/tess_shard.sh /tmp/jobs.txt /tmp/o/res.txt "$NPAR" "$STOP" | tail -1
awk '$3 == "time" {n++; d += $6; s += $8} $3 == "pack" {p++; pb += $7} END {printf "jobs %d, mean download %.1f s, mean dump %.1f s, packs %d (%.0f MB)\n", n, d / (n ? n : 1), s / (n ? n : 1), p, pb / 1e6}' /tmp/o/res.txt
cd /tmp/o; umask 077
openssl rand -hex 32 > k.bin
( cd packs && tar cf ../$P.tar . ) && rm -rf packs
gzip -9 -c res.txt > res.txt.gz
openssl enc -aes-256-cbc -pbkdf2 -salt -in $P.tar -out $P.tar.enc -pass file:k.bin && rm -f $P.tar
openssl enc -aes-256-cbc -pbkdf2 -salt -in res.txt.gz -out $P.res.enc -pass file:k.bin
openssl pkeyutl -encrypt -pubin -inkey "$GITHUB_WORKSPACE/tools/tess/tess_pub.pem" -pkeyopt rsa_padding_mode:oaep -pkeyopt rsa_oaep_md:sha256 -in k.bin -out $P.key.enc
rm -f k.bin res.txt res.txt.gz
ls -l $P.*
for f in $P.key.enc $P.res.enc $P.tar.enc; do
  for t in 1 2 3; do gh release upload "$TAG" "$f" --clobber -R "$R" && break; echo "upload $f failed (try $t)"; sleep 30; [ $t = 3 ] && exit 1; done
done
echo "$P uploaded"
