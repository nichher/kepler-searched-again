#!/usr/bin/env python3
"""KB_SHARE (scripts/kbonus_download.sh): the shared conversion cache key must hold everything the converted files depend
on. Regression: the key was flux + PSF fraction + min quarters only, so a run with another KB_LIST (list-B maps the same
id to another MAST file; pilot_pod_run.sh allows KB_LIST=... per variant) reused the converted files of list-A's file.
Runs download() with a stub curl and a stub converter (the converted file records which MAST path it came from), in a
scratch repo root. KB_DL_SCRIPT=<file> tests another version of the script. Run: python3 tests/py/test_kbonus_share_key.py"""
import os, subprocess, sys, tempfile
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SCRIPT = os.environ.get('KB_DL_SCRIPT', os.path.join(ROOT, 'scripts', 'kbonus_download.sh'))
PID = '900024380'
CONV = '''import sys, os
kb, out, kic = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
open(os.path.join(out, 'kplr%09d_llc.fits' % (int(kic) - 900000000)), 'w').write(open(kb).read() + '|%s\\n' % open(__file__).read().count('V2'))
open(os.path.join(out, 'MANIFEST'), 'w').write('m\\n')
print('good quarters 3')
'''
CURL = '''#!/bin/bash
while [ $# -gt 0 ]; do case "$1" in -o) o=$2; shift 2;; -*) shift;; *) u=$1; shift;; esac; done
echo x >> "$CURL_LOG"; printf '%s' "$u" > "$o"
'''
HARNESS = '''
fail() { echo "FAIL:$1"; exit 1; }
export KIC=$((10#$1)); KICP=$(printf '%09d' $KIC); W=$WORKD/$KIC
rm -rf "$W"; mkdir -p "$W/fits"
source "$SCRIPT"
download
echo "RESULT $DLSRC $(cat "$W"/fits/*_llc.fits)"
'''


class Env:
    def __init__(self, d):
        self.d = d
        os.makedirs(f'{d}/tools/kbonus'); os.makedirs(f'{d}/bin')
        self.conv = f'{d}/tools/kbonus/kbonus_to_llc.py'
        open(self.conv, 'w').write(CONV)
        open(f'{d}/bin/curl', 'w').write(CURL); os.chmod(f'{d}/bin/curl', 0o755)
        open(f'{d}/h.sh', 'w').write(HARNESS)
        self.log = f'{d}/curl.log'; open(self.log, 'w').close()
        for n, p in (('A', 'lcs/a/fileA.fits'), ('B', 'lcs/b/fileB.fits')):
            open(f'{d}/list{n}.txt', 'w').write(f'# pid gaia path\n{PID} 111 {p} 15.0\n')

    def calls(self):
        return len(open(self.log).read().split())

    def run(self, lst, **env):
        e = dict(os.environ, PATH=f'{self.d}/bin:' + os.environ['PATH'], CURL_LOG=self.log, SCRIPT=SCRIPT, WORKD=f'{self.d}/work',
                 KB_LIST=f'{self.d}/list{lst}.txt', KB_CACHE='none', KB_SHARE=f'{self.d}/share')
        e.update(env)
        r = subprocess.run(['bash', f'{self.d}/h.sh', PID], cwd=self.d, env=e, capture_output=True, text=True)
        return r.stdout.strip().splitlines()[-1] if r.stdout.strip() else r.stderr


def test_other_list_does_not_reuse():
    with tempfile.TemporaryDirectory() as d:
        t = Env(d)
        a = t.run('A'); assert a.startswith('RESULT kbonus ') and 'fileA' in a, a
        assert t.calls() == 1
        a2 = t.run('A'); assert a2.startswith('RESULT kbonus-shared ') and 'fileA' in a2, a2      # same list: reused
        assert t.calls() == 1
        b = t.run('B'); assert b.startswith('RESULT kbonus ') and 'fileB' in b and 'fileA' not in b, b   # other list: own download
        assert t.calls() == 2
        b2 = t.run('B'); assert b2.startswith('RESULT kbonus-shared ') and 'fileB' in b2, b2
        a3 = t.run('A'); assert a3.startswith('RESULT kbonus-shared ') and 'fileA' in a3, a3     # and A's entry is still intact
        assert t.calls() == 2


def test_same_path_in_other_list_file_reuses():
    """The key is the path of the row, not the list file: a copy of the list (or a re-ordered one) shares."""
    with tempfile.TemporaryDirectory() as d:
        t = Env(d)
        t.run('A')
        open(f'{d}/listC.txt', 'w').write(f'900000001 1 lcs/z/other.fits 1\n{PID} 111 lcs/a/fileA.fits 15.0 extra\n')
        c = t.run('C'); assert c.startswith('RESULT kbonus-shared ') and 'fileA' in c, c
        assert t.calls() == 1


def test_converter_change_and_settings_do_not_reuse():
    with tempfile.TemporaryDirectory() as d:
        t = Env(d)
        t.run('A')
        assert t.run('A', KB_FLUX='sap').startswith('RESULT kbonus '), 'flux is in the key'
        assert t.run('A', KB_MIN_QUARTERS='3').startswith('RESULT kbonus ')
        assert t.run('A', KB_MIN_PSFFRAC='0.6').startswith('RESULT kbonus ')
        assert t.calls() == 4
        open(t.conv, 'a').write('# V2: a new converter version\n')
        r = t.run('A'); assert r.startswith('RESULT kbonus ') and r.endswith('|2'), r           # edited converter: converted again
        assert t.calls() == 5
        assert t.run('A').startswith('RESULT kbonus-shared ') and t.calls() == 5


def test_unlisted_source_fails_with_share():
    with tempfile.TemporaryDirectory() as d:
        t = Env(d)
        open(f'{d}/listE.txt', 'w').write('900000001 1 lcs/z/other.fits 1\n')
        assert t.run('E') == 'FAIL:kb-not-in-list'


def test_without_share_unchanged():
    with tempfile.TemporaryDirectory() as d:
        t = Env(d)
        e = {'KB_SHARE': ''}
        assert t.run('A', **e).startswith('RESULT kbonus ') and t.run('A', **e).startswith('RESULT kbonus ') and t.calls() == 2
        assert not os.path.exists(f'{d}/share')


if __name__ == '__main__':
    fails = 0
    for name, fn in sorted(globals().items()):
        if name.startswith('test_') and callable(fn):
            try:
                fn(); print('ok  ', name)
            except Exception as e:  # noqa: BLE001
                import traceback; traceback.print_exc(); fails += 1; print('FAIL', name, repr(e))
    sys.exit(1 if fails else 0)
