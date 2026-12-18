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
rows = list(csv.DictReader(open(sys.argv[1])))
for n, r in enumerate(rows):
    k = r['kic']
    if mode == 'fetchkill' and k == bad:
        os.kill(os.getpid(), 9)                                        # dies after writing earlier 'ok' lines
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


# 9. fetcher that writes 'ok' lines and then dies (OOM/timeout) must fail the part, not count as fetched
fresh; shard 0 FAKE_MODE=fetchkill FAKE_BAD_KIC=1007; expect_rc "fetch killed after ok lines" 1 "$rc"
expect_no_file "fetchkill: no normal part dir" "$P0"
grep -q 'fetch exit 137' "$F0/REASON" && ok "fetchkill: reason names exit 137" || bad "fetchkill reason: $(cat "$F0/REASON" 2>&1)"

# 10. cbp_account.py directly: duplicate / malformed status, csv row mismatch, non-ok injection, stray stars
A=$repo/scripts/oracle/cbp_account.py; AD=$T/acct
acct_setup() { rm -rf "$AD"; mkdir -p "$AD"; printf '1\n2\n3\n' > "$AD/exp"; printf '1 ok 17q\n2 ok 17q\n3 ok 17q\n' > "$AD/fetch"
  printf '1 ok n=1 1\n2 ok n=1 1\n3 ok n=1 0\n' > "$AD/st"
  printf 'kic,kind,t\n1,dip,1\n2,dip,1\n' > "$AD/ev"
  printf '1 ok n=1 2\n2 ok n=1 2\n3 ok n=1 1\n' > "$AD/ist"
  printf 'kic,kind,t\n1,dip,1\n1,inj,2\n2,dip,1\n2,inj,2\n3,inj,2\n' > "$AD/iev"; }
acct() { python3 "$A" --expected "$AD/exp" --fetch "$AD/fetch" --status "$AD/st" --events "$AD/ev" "$@" --out "$AD/out" > "$AD/log" 2>&1; }
acct_inj() { acct --inj-status "$AD/ist" --inj-events "$AD/iev"; }
acct_setup; acct_inj; expect_rc "account: all good" 0 $?; grep -q 'injected=3 not_injectable=0' "$AD/out" && ok "account: injected 3" || bad "account: $(cat "$AD/out")"
acct_setup; printf '1 ok n=1 1\n1 ok n=1 1\n2 ok n=1 1\n3 ok n=1 0\n' > "$AD/st"; acct; rc=$?; expect_rc "account: duplicate status line" 1 $rc
grep -q 'duplicate status' "$AD/out" && ok "account: duplicate reported" || bad "account dup: $(cat "$AD/out")"
acct_setup; printf '1 ok n=1 1\n2 ok n=1 1\ngarbage line\n3 ok n=1 0\n' > "$AD/st"; acct; expect_rc "account: malformed status line" 1 $?
grep -q 'malformed' "$AD/out" && ok "account: malformed reported" || bad "account malformed"
acct_setup; printf 'kic,kind,t\n1,dip,1\n1,dip,2\n2,dip,1\n' > "$AD/ev"; acct; expect_rc "account: per-KIC csv row-count mismatch" 1 $?
grep -q 'kic 1 status says 1 events, csv has 2' "$AD/out" && ok "account: mismatch message" || bad "account mismatch: $(cat "$AD/out")"
acct_setup; printf 'kic,kind,t\n1,dip,1\n' > "$AD/ev"; acct; expect_rc "account: truncated csv" 1 $?
acct_setup; printf '1 ok n=1 1\n2 ok n=1 1\n3 ok n=1 0\n9 ok n=1 0\n' > "$AD/st"; acct; expect_rc "account: status for star outside shard" 1 $?
acct_setup; printf '1 ok n=1 2\n2 fold-fail 0\n3 ok n=1 1\n' > "$AD/ist"; printf 'kic,kind,t\n1,dip,1\n1,inj,2\n3,inj,2\n' > "$AD/iev"; acct_inj; rc=$?
grep -q 'injected=2 not_injectable=1' "$AD/out" && grep -q 'not_injectable_kics 2' "$AD/out" && ok "account: fold-fail injection counted as not injected, listed" || bad "account noninj: $(cat "$AD/out")"
expect_rc "account: non-ok injection status is accounted for (complete)" 0 $rc
acct_setup; printf 'kic,kind,t\n1,dip,1\n1,inj,2\n2,dip,1\n2,inj,2\n' > "$AD/iev"; acct_inj; expect_rc "account: ok injection status without inj rows" 1 $?
acct_setup; printf '1 ok n=1 2\n2 ok n=1 2\n' > "$AD/ist"; acct_inj; expect_rc "account: star missing from injection status" 1 $?
acct_setup; printf '1 ok 17q\n2 ERR HTTPError\n3 ok 17q\n' > "$AD/fetch"; acct; expect_rc "account: fetch error" 1 $?

# 11. post-staging tampering is caught by shards_mark.sh (manifest re-validation before upload)
mark() { rm -f "$T/mark.env"; ( cd "$T" && GITHUB_ENV="$T/mark.env" PARTS=0 ARTIFACT_PREFIX=cbp-part- "$repo/scripts/oracle/shards_mark.sh" ) > "$T/marklog" 2>&1; }
tamper_case() { # name command-in-part-dir
  fresh; shard 0; [ "$rc" = 0 ] || bad "tamper setup: part not built"
  ( cd "$P0" && eval "$2" ); mark
  if grep -q '^NAME_0=FAILED-cbp-part-0' "$T/mark.env" && [ ! -e "$P0" ] && [ -s "$F0/REASON" ]; then ok "tamper: $1 -> FAILED-cbp-part-0"; else bad "tamper: $1: $(cat "$T/mark.env" 2>&1)"; fi; }
fresh; shard 0; mark; grep -q '^NAME_0=cbp-part-0$' "$T/mark.env" && ok "mark: untouched part keeps normal name" || bad "mark untouched: $(cat "$T/mark.env")"
tamper_case "k.bin.enc deleted" 'rm k.bin.enc'
tamper_case "k.bin.enc truncated to 0" ': > k.bin.enc'
tamper_case "k.bin.enc truncated" 'head -c 10 k.bin.enc > x && mv x k.bin.enc'
tamper_case "data.tgz.enc modified" 'printf X >> data.tgz.enc'
tamper_case "MANIFEST deleted" 'rm MANIFEST.sha256'
tamper_case "MANIFEST emptied" ': > MANIFEST.sha256'
tamper_case "extra file added" 'echo hi > extra.txt'
tamper_case "data.tgz.enc replaced by symlink" 'cp data.tgz.enc /tmp/.oshard_keep_$$ && rm data.tgz.enc && ln -s /tmp/.oshard_keep_$$ data.tgz.enc'
rm -f /tmp/.oshard_keep_*

# 12. venv verification (verify_venv.py): synthetic venv with a RECORD
V=$T/fakevenv; SP=$V/lib/python3.12/site-packages; mkdir -p "$SP/pkg" "$SP/pkg-1.0.dist-info"; printf 'home = /usr/bin\ninclude-system-site-packages = false\n' > "$V/pyvenv.cfg"
echo 'x = 1' > "$SP/pkg/__init__.py"
h=$(python3 -c "import hashlib,base64;print(base64.urlsafe_b64encode(hashlib.sha256(open('$SP/pkg/__init__.py','rb').read()).digest()).rstrip(b'=').decode())")
printf 'pkg/__init__.py,sha256=%s,6\npkg-1.0.dist-info/RECORD,,\n' "$h" > "$SP/pkg-1.0.dist-info/RECORD"
vv() { python3 -I "$repo/scripts/oracle/verify_venv.py" "$V" > "$T/vvlog" 2>&1; }
vv; expect_rc "venv verify: pristine" 0 $?
echo 'x = 2' > "$SP/pkg/__init__.py"; vv; expect_rc "venv verify: modified module" 1 $?; echo 'x = 1' > "$SP/pkg/__init__.py"
echo 'import os' > "$SP/evil.pth"; vv; expect_rc "venv verify: planted .pth" 1 $?; rm "$SP/evil.pth"
echo 'import os' > "$SP/sitecustomize.py"; vv; expect_rc "venv verify: planted sitecustomize.py" 1 $?; rm "$SP/sitecustomize.py"
rm "$SP/pkg/__init__.py"; vv; expect_rc "venv verify: recorded file deleted" 1 $?; echo 'x = 1' > "$SP/pkg/__init__.py"
vv; expect_rc "venv verify: restored" 0 $?
printf 'include-system-site-packages = true\n' > "$V/pyvenv.cfg"; vv; expect_rc "venv verify: system site-packages enabled" 1 $?

echo "== $((n - fails))/$n passed"; [ "$fails" = 0 ]
