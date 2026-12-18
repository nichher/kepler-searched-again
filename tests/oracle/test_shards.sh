#!/bin/bash
# Local tests for scripts/oracle/* (fake fetch/search, no network, no secrets). Run from anywhere: tests/oracle/test_shards.sh
# Covers: normal run, search OOM-kill after one star, partial results with exit 0, fetch errors, injection pass broken,
# tar failure, openssl failure, empty PARTS / IDLE / hostile conf, and the full shards_run.sh flow with one bad part.
set -uo pipefail
repo=$(cd "$(dirname "$0")/../.." && pwd)
T=$(mktemp -d); trap 'rm -rf "${T:?}"' EXIT
fails=0; n=0
ok()   { n=$((n+1)); echo "ok   $*"; }
bad()  { n=$((n+1)); fails=$((fails+1)); echo "FAIL $*"; }
expect_rc() { # name want got
  if [ "$2" = "$3" ]; then ok "$1 (rc $3)"; else bad "$1: want rc $2 got $3"; fi; }
expect_file()    { if [ -e "$2" ]; then ok "$1"; else bad "$1: missing $2"; fi; }
expect_no_file() { if [ ! -e "$2" ]; then ok "$1"; else bad "$1: unexpected $2"; fi; }

# --- fake repo -------------------------------------------------------------------------------------------------
W=$T/repo; mkdir -p "$W/scripts" "$W/tools/analysis/cbp" "$W/data/cbp"
cp -r "$repo/scripts/oracle" "$W/scripts/"; cp "$repo/tools/analysis/cbp/cbp_pub.pem" "$W/tools/analysis/cbp/"
printf 'CBP_INJ_RUN=1\nRUN_TAG=test\n' > "$W/data/cbp/run.conf"
{ echo kic,period,bjd0; for i in $(seq 1 12); do echo "$((1000+i)),10.5,55000"; done; } > "$W/data/cbp/villanova_all.csv"
echo "start_bkjd,end_bkjd" > "$W/data/cbp/glitch_intervals.csv"
cat > "$W/tools/analysis/cbp/cbp_fetch.py" <<'EOF'
import csv, os, sys
bad = os.environ.get('FAKE_BAD_KIC', ''); mode = os.environ.get('FAKE_MODE', '')
os.makedirs(sys.argv[2], exist_ok=True)
for r in csv.DictReader(open(sys.argv[1])):
    k = r['kic']
    if mode == 'fetcherr' and k == bad:
        print(k, 'ERR HTTPError', flush=True)
    else:
        open(os.path.join(sys.argv[2], k + '.npz'), 'w').write('x'); print(k, 'ok 17q', flush=True)
EOF
cat > "$W/tools/analysis/cbp/cbp_search.py" <<'EOF'
import csv, os, sys
bad = os.environ.get('FAKE_BAD_KIC', ''); mode = os.environ.get('FAKE_MODE', '')
sample, lcdir, mask, outf = sys.argv[1:5]
inj = bool(os.environ.get('CBP_INJ'))
rows = list(csv.DictReader(open(sample)))
kics = [r['kic'] for r in rows]
fields = ['kic', 'kind', 't', 'phase', 'dur_h', 'depth_ppm', 'snr', 'cover', 'gap_dist_d', 'n_detrend', 'in_pad', 'note']
st = open(outf.replace('.csv', '_status.txt'), 'w')
with open(outf, 'w', newline='') as fo:
    w = csv.DictWriter(fo, fieldnames=fields); w.writeheader()
    for i, k in enumerate(kics):
        if bad in kics and mode == 'oom' and k == kics[1]:
            st.flush(); fo.flush(); os.kill(os.getpid(), 9)           # SIGKILL like the OOM killer
        if bad in kics and mode == 'partial' and i == 2:
            break                                                      # clean exit 0 with a short list
        if bad in kics and mode == 'injfail' and inj and k == kics[0]:
            sys.exit(3)
        evs = [dict(kic=k, kind='dip', t=1.0)]
        if inj and not (bad in kics and mode == 'noinj'):
            evs.append(dict(kic=k, kind='inj', t=2.0))
        print(k, 'ok n=100 ecl=0.1', len(evs), file=st, flush=True)
        for e in evs:
            w.writerow({f: e.get(f, '') for f in fields})
EOF
fresh() { rm -rf "$T/out"; mkdir -p "$T/out"; }
shard() { # part [env...]  -> rc in $rc, log in $T/log
  local part=$1; shift
  rc=0; ( cd "$W" && env PY=python3 CBP_WORKERS=1 RUNNER_TEMP="$T" "$@" scripts/oracle/cbp_shard.sh "$part" 3 "$T/out" ) > "$T/log" 2>&1 || rc=$?
}
P0=$T/out/cbp-part-0; F0=$T/out/FAILED-cbp-part-0   # part 0 holds kics 1001 1004 1007 1010

# 1. normal run
fresh; shard 0; expect_rc "normal run" 0 "$rc"
for f in data.tgz.enc k.bin.enc MANIFEST.sha256 DONE; do expect_file "normal: $f" "$P0/$f"; done
expect_no_file "normal: no FAILED dir" "$F0"
( cd "$P0" && sha256sum -c --quiet MANIFEST.sha256 ) && ok "normal: manifest verifies" || bad "normal: manifest"
grep -q 'expected=4 searched=4' "$P0/DONE" && ok "normal: DONE counts 4/4" || bad "normal: DONE content: $(cat "$P0/DONE")"

# 2. search OOM-killed after writing one star
fresh; shard 0 FAKE_MODE=oom FAKE_BAD_KIC=1001; expect_rc "OOM-killed search" 1 "$rc"
expect_no_file "OOM: no normal part dir" "$P0"; expect_file "OOM: FAILED dir" "$F0/REASON"
grep -q 'exit 137' "$F0/REASON" && ok "OOM: reason names exit 137" || bad "OOM reason: $(cat "$F0/REASON")"
expect_no_file "OOM: no data in FAILED dir" "$F0/ev.csv"; expect_no_file "OOM: no enc files" "$F0/data.tgz.enc"

# 3. partial results, search exits 0 (old code accepted any positive line count)
fresh; shard 0 FAKE_MODE=partial FAKE_BAD_KIC=1001; expect_rc "partial results, exit 0" 1 "$rc"
expect_no_file "partial: no normal part dir" "$P0"; grep -q 'missing_kics 1007 1010' "$F0/accounting.txt" && ok "partial: missing stars listed" || bad "partial: $(cat "$F0/accounting.txt" 2>&1)"

# 4. fetch error stays after retry -> missing, not searched
fresh; shard 0 FAKE_MODE=fetcherr FAKE_BAD_KIC=1004; expect_rc "fetch error" 1 "$rc"
expect_no_file "fetch err: no normal part dir" "$P0"
grep -q 'fetch_error_kics 1004' "$F0/accounting.txt" && ok "fetch err: listed separately" || bad "fetch err: $(cat "$F0/accounting.txt" 2>&1)"
grep -q 'searched=3' "$F0/accounting.txt" && ok "fetch err: not counted as searched" || bad "fetch err count"

# 5. injection pass: exits nonzero / produces no injected events
fresh; shard 0 FAKE_MODE=injfail FAKE_BAD_KIC=1001; expect_rc "injection pass exit 3" 1 "$rc"; expect_no_file "inj exit: no part dir" "$P0"
fresh; shard 0 FAKE_MODE=noinj FAKE_BAD_KIC=1001; expect_rc "injection output without inj rows" 1 "$rc"; expect_no_file "noinj: no part dir" "$P0"

# 6. tar / openssl failures (PATH shims)
mkdir -p "$T/shim_tar" "$T/shim_ssl"
printf '#!/bin/sh\nexit 2\n' > "$T/shim_tar/tar"
printf '#!/bin/sh\nif [ "$1" = enc ] && [ "$2" != -d ]; then exit 1; fi\nexec /usr/bin/openssl "$@"\n' > "$T/shim_ssl/openssl"
printf '#!/bin/sh\nif [ "$1" = pkeyutl ]; then exit 1; fi\nexec /usr/bin/openssl "$@"\n' > "$T/shim_ssl/openssl_rsa"
chmod +x "$T"/shim_tar/tar "$T"/shim_ssl/*
fresh; shard 0 PATH="$T/shim_tar:$PATH"; expect_rc "tar failure" 1 "$rc"; expect_no_file "tar fail: no part dir" "$P0"
grep -q 'tar failed' "$F0/REASON" && ok "tar fail: reason" || bad "tar reason: $(cat "$F0/REASON" 2>&1)"
fresh; shard 0 PATH="$T/shim_ssl:$PATH"; expect_rc "openssl enc failure" 1 "$rc"; expect_no_file "openssl fail: no part dir" "$P0"
grep -q 'openssl enc failed' "$F0/REASON" && ok "openssl fail: reason" || bad "openssl reason: $(cat "$F0/REASON" 2>&1)"
mkdir -p "$T/shim_rsa"; cp "$T/shim_ssl/openssl_rsa" "$T/shim_rsa/openssl"
fresh; shard 0 PATH="$T/shim_rsa:$PATH"; expect_rc "openssl RSA wrap failure" 1 "$rc"; expect_no_file "rsa fail: no part dir" "$P0"
expect_no_file "rsa fail: key material not shipped" "$F0/k.bin"

# 7. conf handling
prep() { ( cd "$W" && GITHUB_ENV="$T/ghenv" scripts/oracle/shards_prepare.sh "$1" ) > "$T/log" 2>&1; }
good_conf='SHARD_SCRIPT=scripts/oracle/cbp_shard.sh\nNSHARDS=3\nPARTS="0 1 2"\nNPAR=2\nARTIFACT_PREFIX=cbp-part-\nPIP="wotan"\nexport CBP_WORKERS=2   # ok\n'
mk() { printf "$1" > "$T/c.conf"; : > "$T/ghenv"; }
mk "$good_conf"; prep "$T/c.conf"; expect_rc "valid conf" 0 $?; grep -q '^WANT_2=1' "$T/ghenv" && ok "valid conf: WANT_2 exported" || bad "WANT_2"
mk 'SHARD_SCRIPT=\nNSHARDS=1\nPARTS=""\nNPAR=2\nARTIFACT_PREFIX=part-\nPIP=""\n'; prep "$T/c.conf"; expect_rc "empty PARTS fails" 1 $?
grep -q 'PARTS is empty' "$T/log" && ok "empty PARTS: message" || bad "empty PARTS message"
mk 'SHARD_SCRIPT=\nNSHARDS=1\nPARTS=""\nIDLE=1\n'; prep "$T/c.conf"; expect_rc "IDLE=1 is a no-op" 0 $?
grep -q 'idle: no parts configured' "$T/log" && grep -q '^IDLE=1' "$T/ghenv" && ok "IDLE=1: notice + env" || bad "IDLE notice"
mk 'SHARD_SCRIPT=scripts/oracle/cbp_shard.sh\nNSHARDS=3\nPARTS=""\nNPAR=2\nARTIFACT_PREFIX=cbp-part-\n'; prep "$T/c.conf"; expect_rc "empty PARTS, script set, no IDLE" 1 $?
mk 'SHARD_SCRIPT=\nNSHARDS=3\nPARTS="0"\nNPAR=2\nARTIFACT_PREFIX=cbp-part-\n'; prep "$T/c.conf"; expect_rc "empty SHARD_SCRIPT fails" 1 $?
mk 'SHARD_SCRIPT=scripts/oracle/cbp_shard.sh\nNSHARDS=3\nPARTS="0"\nIDLE=1\nNPAR=2\nARTIFACT_PREFIX=cbp-part-\n'; prep "$T/c.conf"; expect_rc "IDLE=1 with PARTS fails" 1 $?
mk 'SHARD_SCRIPT=scripts/oracle/cbp_shard.sh\nNSHARDS=3\nPARTS="$(touch %s/pwned)"\nNPAR=2\nARTIFACT_PREFIX=cbp-part-\n' "$T"; printf 'SHARD_SCRIPT=scripts/oracle/cbp_shard.sh\nNSHARDS=3\nPARTS="$(touch %s/pwned)"\nNPAR=2\nARTIFACT_PREFIX=cbp-part-\n' "$T" > "$T/c.conf"
prep "$T/c.conf"; expect_rc "command substitution in PARTS rejected" 1 $?; expect_no_file "conf was not executed" "$T/pwned"
mk 'SHARD_SCRIPT=scripts/oracle/cbp_shard.sh\nNSHARDS=3\nPARTS="0"\nNPAR=2\nARTIFACT_PREFIX=cbp-part-\nPATH=/tmp\n'; prep "$T/c.conf"; expect_rc "key outside allow-list rejected" 1 $?
mk 'SHARD_SCRIPT=scripts/oracle/cbp_shard.sh\nNSHARDS=3\nPARTS="0"\nNPAR=2\nARTIFACT_PREFIX=cbp-part-\nrm -rf x\n'; prep "$T/c.conf"; expect_rc "non KEY=VALUE line rejected" 1 $?
mk 'SHARD_SCRIPT=../evil.sh\nNSHARDS=3\nPARTS="0"\nNPAR=2\nARTIFACT_PREFIX=cbp-part-\n'; prep "$T/c.conf"; expect_rc "SHARD_SCRIPT outside scripts/ rejected" 1 $?
mk 'SHARD_SCRIPT=scripts/oracle/cbp_shard.sh\nNSHARDS=3\nPARTS="0 5"\nNPAR=2\nARTIFACT_PREFIX=cbp-part-\n'; prep "$T/c.conf"; expect_rc "part >= NSHARDS rejected" 1 $?
mk 'SHARD_SCRIPT=scripts/oracle/cbp_shard.sh\nNSHARDS=3\nPARTS="0"\nNPAR=2\nARTIFACT_PREFIX=cbp-part-\nPIP="evilpkg"\n'; prep "$T/c.conf"; expect_rc "unpinned PIP package rejected" 1 $?
for c in oracle-shards.conf rockpro64-shards.conf; do cp "$repo/$c" "$T/real.conf"; mkdir -p "$T/rr"; ( cd "$repo" && GITHUB_ENV="$T/ghenv" scripts/oracle/shards_prepare.sh "$c" ) > "$T/log" 2>&1; expect_rc "real $c parses" 0 $?; done
grep -q '^IDLE=1' "$repo/rockpro64-shards.conf" && ok "rockpro64 conf has IDLE=1" || bad "rockpro64 IDLE"

# 8. whole flow: shards_run.sh, 3 parts, part 1 killed by "OOM" -> run fails, lists part 1, good parts intact
fresh; rm -rf "$W/out"
run=0; ( cd "$W" && env PY=python3 SHARD_SCRIPT=scripts/oracle/cbp_shard.sh NSHARDS=3 PARTS="0 1 2" NPAR=3 ARTIFACT_PREFIX=cbp-part- CBP_WORKERS=1 \
  RUNNER_TEMP="$T" FAKE_MODE=oom FAKE_BAD_KIC=1002 scripts/oracle/shards_run.sh ) > "$T/log" 2>&1 || run=$?
expect_rc "shards_run with one OOM part" 1 "$run"
grep -q 'FAILED PARTS: 1' "$T/log" && ok "run: failed part 1 listed" || bad "run: $(grep -E 'FAILED|error' "$T/log")"
expect_file "run: part 0 DONE" "$W/out/cbp-part-0/DONE"; expect_file "run: part 2 DONE" "$W/out/cbp-part-2/DONE"
expect_no_file "run: no normal part 1" "$W/out/cbp-part-1"; expect_file "run: FAILED-cbp-part-1/log.txt" "$W/out/FAILED-cbp-part-1/log.txt"
( cd "$W" && GITHUB_ENV="$T/mark.env" PARTS="0 1 2" ARTIFACT_PREFIX=cbp-part- scripts/oracle/shards_mark.sh ) > /dev/null 2>&1
grep -q '^NAME_1=FAILED-cbp-part-1' "$T/mark.env" && grep -q '^NAME_0=cbp-part-0$' "$T/mark.env" && ok "mark: failed part uploaded as FAILED-*, good under normal name" || bad "mark: $(cat "$T/mark.env")"
rm -rf "$W/out"
run=0; ( cd "$W" && env PY=python3 SHARD_SCRIPT=scripts/oracle/cbp_shard.sh NSHARDS=3 PARTS="0 1 2" NPAR=3 ARTIFACT_PREFIX=cbp-part- CBP_WORKERS=1 RUNNER_TEMP="$T" scripts/oracle/shards_run.sh ) > "$T/log" 2>&1 || run=$?
expect_rc "shards_run, all parts good" 0 "$run"

echo "== $((n - fails))/$n passed"; [ "$fails" = 0 ]
