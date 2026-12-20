#!/bin/bash
# encrypt.sh IN OUTPREFIX (same scheme/key as scripts/vl_encrypt.sh; pinned fp 891c848ca55e...)
set -uo pipefail
IN=$1; OUT=$2; PUB=$(dirname "$0")/cmb_pub.pem
FP=891c848ca55eca43f1e59c2cc7ef9e59901ab8e519322aafcc98c115bd98d7c6
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
fail() { echo "encrypt: $*" >&2; rm -f "$OUT.enc" "$OUT.key"; exit 1; }
[ "$(openssl pkey -pubin -in "$PUB" -outform DER | sha256sum | cut -c1-64)" = "$FP" ] || fail "key fp"
openssl rand -hex 32 > "$W/k.txt" || fail rand
openssl enc -aes-256-cbc -pbkdf2 -salt -in "$IN" -out "$OUT.enc" -pass "file:$W/k.txt" || fail enc
openssl pkeyutl -encrypt -pubin -inkey "$PUB" -pkeyopt rsa_padding_mode:oaep -pkeyopt rsa_oaep_md:sha256 -in "$W/k.txt" -out "$OUT.key" || fail key
rm -f "$IN"
