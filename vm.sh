#!/bin/bash
# On the rented machine: setup | open | run STAGE STOP_EPOCH | pack. The private part (job scripts, lists) arrives encrypted; this file holds none of it.
# status.txt holds counts only: it is the only text that reaches the public log.
set -uo pipefail; umask 077; R=${QROOT:-/root}; cd "$R"; export OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1
say() { echo "$(date -u +%T) $*" >> "$R/status.txt"; }
seal() {   # seal NAME DIR...: res/NAME.enc + NAME.k.enc + NAME.sha256
  local n=$1; shift; mkdir -p res; tar cf - "$@" 2>/dev/null | gzip -1 > "$n.tgz.part"; openssl rand -hex 32 > e/k.txt
  openssl enc -aes-256-cbc -pbkdf2 -salt -in "$n.tgz.part" -out "res/$n.enc.part" -pass file:e/k.txt && openssl pkeyutl -encrypt -pubin -inkey cmb_pub.pem -pkeyopt rsa_padding_mode:oaep -pkeyopt rsa_oaep_md:sha256 -in e/k.txt -out "res/$n.k.enc" && sha256sum < "$n.tgz.part" | cut -c1-64 > "res/$n.sha256" && mv "res/$n.enc.part" "res/$n.enc"; local r=$?; rm -f e/k.txt "$n.tgz.part"; return $r; }
unseal() {   # unseal KEYFILE CIPHERTEXT -> unpacked here; the key was wrapped for this machine's throw-away key
  openssl pkeyutl -decrypt -inkey e/eph.pem -pkeyopt rsa_padding_mode:oaep -pkeyopt rsa_oaep_md:sha256 -in "$1" -out e/k.txt && openssl enc -d -aes-256-cbc -pbkdf2 -in "$2" -pass file:e/k.txt | tar xzf -; local r=$?; rm -f e/k.txt; return $r; }
case "$1" in
setup) export DEBIAN_FRONTEND=noninteractive; cloud-init status --wait > /dev/null 2>&1; apt-get -o DPkg::Lock::Timeout=300 update -qq; apt-get -o DPkg::Lock::Timeout=300 install -y -qq build-essential python3-venv python3-dev > /dev/null
  python3 -m venv v && v/bin/pip install -q numpy scipy astropy barycorrpy jplephem numba setuptools wheel pytest && v/bin/pip install -q --no-build-isolation batman-package && touch SETUP_OK;;
open) cat in/in.enc.* > in/in.enc && [ "$(sha256sum < in/in.enc | cut -c1-64)" = "$(cat in/in.sha256)" ] && unseal in/k.enc in/in.enc || exit 1
  if [ -f in/state.enc ]; then unseal in/state.k.enc in/state.enc || exit 1; fi; rm -rf in e/eph.pem; [ -d job ];;
run) for i in $(seq 90); do [ -f SETUP_OK ] && break; sleep 10; done; [ -f SETUP_OK ] || { say "setup failed"; touch DONE; exit 1; }
  export PATH="$R/v/bin:$PATH" STOP_AT=$3; mkdir -p out work; say "started"; bash job/lanes.sh "$2"; say "stage ended with code $?"; touch DONE;;
pack) cp -f status.txt out/ 2>/dev/null; mkdir -p out work; seal out out && seal state work out $([ -d job/stars ] && echo job/stars);;      # the stored inputs go on in the state, so they are handed over once
esac
