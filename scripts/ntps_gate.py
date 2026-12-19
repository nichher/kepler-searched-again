#!/usr/bin/env python3
"""Gate of the NASA-TPS Vast run (.github/workflows/vast-ntps.yml): decide whether the real queue may start.
Waits until the setup-test jobs (ctl/test_ids.txt) are done on the first machine (res/m/*/job/done/ID, exit code 0) and their
results (res/m/*/out/ntps-dDUR/stars/KIC.txt) are pulled, then compares them with the ora126 lines of branch nasa-results
(data/vastcpu/ntps_expected.txt): same period (rel 1e-6), epoch (0.01 d), |dMES| <= 0.02, same candidate flag.
OK -> creates ctl/gate_ok (the other slots may rent). Any failure / timeout -> ctl/gate_fail (nobody else rents; the first
machine stops). usage: ntps_gate.py CTL RES EXPECTED MAX_MIN"""
import glob, os, sys, time
ctl, res, expf, maxmin = sys.argv[1:5]; maxmin = float(maxmin)
ids = [l.split()[0] for l in open(f"{ctl}/test_ids.txt") if l.strip()]
t0 = time.time()
def say(m): print(f"[gate {time.strftime('%H:%M:%SZ', time.gmtime())}] {m}", flush=True)
def finish(ok, why):
    say(("OK: " if ok else "FAIL: ") + why)
    open(f"{ctl}/gate_ok" if ok else f"{ctl}/gate_fail", "w").write(why + "\n")
    sys.exit(0)
exp = {}
for l in open(expf):
    f = l.split()
    if f and f[0] == "nasa": exp[(int(f[1]), float(f[2]))] = f
while True:
    if os.path.exists(f"{ctl}/slot1_done"): finish(False, "first machine slot ended before the test jobs were done")
    if time.time() - t0 > maxmin * 60: finish(False, f"timeout {maxmin} min")
    donem = {}
    for p in glob.glob(f"{res}/m/*/job/done/ntps-*"):
        donem[os.path.basename(p)] = open(p).read().split()[0]
    if all(i in donem for i in ids):
        bad = [i for i in ids if donem[i] != "0"]
        # nasa_star.sh exits 0 on 'partial' too; judge by the result lines
        got = {}
        for i in ids:
            _, kic, d = i.split("-")
            fs = glob.glob(f"{res}/m/*/out/ntps-{d}/stars/{kic}.txt")
            if not fs: bad.append(i + " (no result file yet/at all)"); continue
            for l in open(fs[0]):
                f = l.split()
                if f and f[0] == "nasa": got[(int(kic), float(d[1:]))] = f
        if bad and all("no result file" in b for b in bad) and time.time() - t0 < maxmin * 60 - 300:
            time.sleep(30); continue   # pull may lag the done marker
        if bad: finish(False, "test jobs failed: " + ", ".join(bad))
        msgs = []
        for k, e in exp.items():
            g = got.get(k)
            if g is None: msgs.append(f"{k}: missing"); continue
            mes_ok = abs(float(g[3]) - float(e[3])) <= 0.02
            p_ok = abs(float(g[4]) / float(e[4]) - 1) <= 1e-6
            ep_ok = abs(float(g[5]) - float(e[5])) <= 0.01
            c_ok = g[6] == e[6]
            say(f"{k}: MES {g[3]} vs {e[3]}  P {g[4]} vs {e[4]}  cand {g[6]} vs {e[6]}  -> {'ok' if mes_ok and p_ok and ep_ok and c_ok else 'DIFF'}")
            if not (mes_ok and p_ok and ep_ok and c_ok): msgs.append(f"{k}: differs")
        finish(not msgs, "test star reproduces nasa-results" if not msgs else "; ".join(msgs))
    time.sleep(30)
