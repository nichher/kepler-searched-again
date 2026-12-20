#!/bin/bash
# vl_encrypt.sh IN OUTPREFIX : encrypt one vet-live result (a batch's vet_periodic.py metrics CSV, star-level) so that
# it can be published. Same scheme and key as the re-vet and the combined pass (scripts/cmb_encrypt.sh):
#   OUTPREFIX.enc  IN encrypted with a fresh random AES-256 key (openssl enc -aes-256-cbc -pbkdf2 -salt)
#   OUTPREFIX.key  that key encrypted to keys/cmb_pub.pem (RSA-OAEP-SHA256; the private key is held locally only)
# Prints "<sha256 of IN> <bytes of IN>" (for the plain status line). On any failure nothing is left at OUTPREFIX.*
# and the exit status is non-zero. Decrypt: scripts/vl_collect.sh (needs the private key).
set -uo pipefail
IN=${1:?usage: vl_encrypt.sh IN OUTPREFIX}; OUT=${2:?outprefix}
PUB=${VL_PUB:-$(dirname "$0")/../keys/cmb_pub.pem}
FP=891c848ca55eca43f1e59c2cc7ef9e59901ab8e519322aafcc98c115bd98d7c6   # sha256 of the public key (DER), as cmb_encrypt.sh
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
fail() { echo "vl_encrypt: $*" >&2; rm -f "$OUT.enc" "$OUT.key"; exit 1; }
[ "$(openssl pkey -pubin -in "$PUB" -outform DER 2>/dev/null | sha256sum | cut -c1-64)" = "$FP" ] || fail "public key $PUB missing or not the pinned key"
[ -f "$IN" ] || fail "no input"
openssl rand -hex 32 > "$W/k.txt" || fail "openssl rand failed"
openssl enc -aes-256-cbc -pbkdf2 -salt -in "$IN" -out "$OUT.enc" -pass "file:$W/k.txt" || fail "openssl enc failed"
openssl pkeyutl -encrypt -pubin -inkey "$PUB" -pkeyopt rsa_padding_mode:oaep -pkeyopt rsa_oaep_md:sha256 \
  -in "$W/k.txt" -out "$OUT.key" || fail "key encryption failed"
rm -f "$W/k.txt"
[ -s "$OUT.enc" ] && [ -s "$OUT.key" ] || fail "empty output"
echo "$(sha256sum < "$IN" | cut -c1-64) $(stat -c %s "$IN")"
