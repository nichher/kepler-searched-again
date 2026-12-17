#!/usr/bin/env python3
"""Gaia wobble pilot, fetch + score in one job (for .github/workflows/gaia-pilot.yml).
Usage: run_pilot.py TARGETS.csv   (env OUT = output dir; CONE_CSV = saved cone table to skip the cone queries)"""
import os, subprocess, sys
out = os.environ['OUT']; tg = sys.argv[1]
r = subprocess.run([sys.executable, 'tools/gaia/gaia_fetch.py', tg])
print('fetch exit', r.returncode, flush=True)
os.makedirs(os.path.join(out, 'score'), exist_ok=True)
r2 = subprocess.run([sys.executable, 'tools/gaia/gaia_wobble.py', out, tg, '--out', os.path.join(out, 'score')])
print('score exit', r2.returncode, flush=True)
sys.exit(r.returncode or r2.returncode)
