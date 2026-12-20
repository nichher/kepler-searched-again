#!/bin/bash
# cmb_encrypt.sh OUT PATH... : the combined pass's star-level results leave the runner ENCRYPTED only.
# Every PATH that exists goes into one tar.gz, encrypted with a fresh random AES-256 key (openssl enc -aes-256-cbc
# -pbkdf2), the key encrypted to keys/cmb_pub.pem (RSA-OAEP-SHA256; private key held locally only, never on a runner):
#   OUT/data.tgz.enc  OUT/k.bin.enc        (same scheme as revet-all / tess-ffi)
# Beside it, PLAIN, only what the launchers' gates, missing lists and cost accounting read, with no TCE content:
#   OUT/plain/<path>  stage metadata, shard/list/retry/missing star lists (IDs from the public input lists), cleanup and
#                     destroy records, per-machine instance/exit/preempt/download-guard/rate/machine files, ledger.csv
#   OUT/plain/manifest.txt  "<stage> <machine> <star> <status word>" for every live result, "<...> <star> batch" for
#                     members of checksum-verified batches (no search output)
#   OUT/plain/sha256.txt    sha256 of data.tgz (before encryption) and of the encrypted file
# On any failure OUT holds no results (ENCRYPT_FAILED marker) and the script exits non-zero: upload OUT only.
# Decrypt locally: /home/claude/cmb_collect.sh (private), or openssl pkeyutl -decrypt ... | openssl enc -d ... | tar xz.
set -uo pipefail
OUT=${1:?usage: cmb_encrypt.sh OUT PATH...}; shift
PUB=${CMB_PUB:-$(dirname "$0")/../keys/cmb_pub.pem}
FP=891c848ca55eca43f1e59c2cc7ef9e59901ab8e519322aafcc98c115bd98d7c6   # sha256 of the public key (DER)
fail() { echo "::error::cmb_encrypt: $*"; rm -rf "$OUT"; mkdir -p "$OUT"; echo "$*" > "$OUT/ENCRYPT_FAILED"; rm -f "$W/k.txt"; exit 1; }
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
rm -rf "$OUT"; mkdir -p "$OUT/plain"
[ "$(openssl pkey -pubin -in "$PUB" -outform DER 2>/dev/null | sha256sum | cut -c1-64)" = "$FP" ] || fail "public key $PUB missing or not the pinned key"
paths=(); for p in "$@"; do [ -e "$p" ] && paths+=("$p"); done
[ ${#paths[@]} -gt 0 ] || { echo "cmb_encrypt: nothing to encrypt"; echo none > "$OUT/plain/EMPTY"; exit 0; }

# plain part (copied first; nothing here is a search output)
for p in "${paths[@]}"; do
  [ -d "$p" ] || { case "$p" in *.csv|*.log|*.txt) ;; *) continue;; esac
                   case "$(basename "$p")" in ledger.csv|bench_*.log|watchdog.log) mkdir -p "$OUT/plain/$(dirname "$p")"; cp "$p" "$OUT/plain/$p";; esac; continue; }
  find "$p" -type d \( -name live -o -name batches -o -name quarantine \) -prune -o -type f -print | while read -r f; do
    case "$(basename "$f")" in
      stage_meta.txt|shards.conf|list.txt|shard_*.txt|retry.txt|missing_*.txt|cleanup*.txt|DESTROY_UNCONFIRMED.*|destroy.log|\
      instance.json|pod_exit.txt|exit_status|PREEMPTED|DL_GUARD|dl_watch.txt|rate.txt|machine.txt|timeline.txt|NO_VM|\
      expected.txt|stars_canon.txt|batches.txt|batches.verified|ledger.csv)
        mkdir -p "$OUT/plain/$(dirname "$f")"; cp "$f" "$OUT/plain/$f";;
    esac
  done
done
# manifest: star IDs and status words only
for p in "${paths[@]}"; do
  [ -d "$p" ] || continue
  for m in $(find "$p" -type d -name live 2>/dev/null); do
    mach=$(basename "$(dirname "$m")"); stg=$(basename "$(dirname "$(dirname "$m")")")
    for f in "$m"/stars/*.txt; do [ -e "$f" ] || continue
      w=$(head -c 300 "$f" | head -1 | awk '{print $3}'); echo "$stg $mach $(basename "$f" .txt) ${w:-?}"; done
  done
  for b in $(find "$p" -path '*/batches/*.tgz' -not -path '*/quarantine/*' 2>/dev/null); do
    mach=$(basename "$(dirname "$(dirname "$b")")"); stg=$(basename "$(dirname "$(dirname "$(dirname "$b")")")")
    timeout 120 tar tzf "$b" 2>/dev/null | sed -n 's|^\(.*/\)\{0,1\}stars/\([0-9]*\)\.txt$|\2|p' | sort -u | sed "s|^|$stg $mach |; s|\$| batch|"
  done
done | sort -u > "$OUT/plain/manifest.txt"

# encrypted part
tar czf "$W/data.tgz" "${paths[@]}" || fail "tar failed"
openssl rand -hex 32 > "$W/k.txt" || fail "openssl rand failed"
openssl enc -aes-256-cbc -pbkdf2 -salt -in "$W/data.tgz" -out "$OUT/data.tgz.enc" -pass "file:$W/k.txt" || fail "openssl enc failed"
openssl pkeyutl -encrypt -pubin -inkey "$PUB" -pkeyopt rsa_padding_mode:oaep -pkeyopt rsa_oaep_md:sha256 \
  -in "$W/k.txt" -out "$OUT/k.bin.enc" || fail "key encryption failed"
rm -f "$W/k.txt"
{ echo "data.tgz $(sha256sum < "$W/data.tgz" | cut -c1-64) $(stat -c %s "$W/data.tgz")"
  echo "data.tgz.enc $(sha256sum < "$OUT/data.tgz.enc" | cut -c1-64) $(stat -c %s "$OUT/data.tgz.enc")"; } > "$OUT/plain/sha256.txt"
# self-check: no plaintext search output in the plain part
if grep -rqsE '^(tce|ses|peak|fold|best|star) ' "$OUT/plain" --exclude=manifest.txt --exclude='bench_*.log'; then fail "search output found in the plain part"; fi
echo "cmb_encrypt: ${#paths[@]} path(s) -> $(stat -c %s "$OUT/data.tgz.enc") bytes encrypted; manifest $(wc -l < "$OUT/plain/manifest.txt") stars; plain files $(find "$OUT/plain" -type f | wc -l)"
