"""PypeIt 3.0.1 keck_hires calibrations (green chip, det 2) for one night of public KOA HIRES frames
(arcs, quartz flats and one RV-standard-star frame, listed in jobs.json). Anonymous public KOA download.
usage: python calib.py jobs.json INDEX OUTDIR"""
import json, os, subprocess, sys, time, urllib.request
jobs = json.load(open(sys.argv[1])); j = jobs[int(sys.argv[2])]; out = sys.argv[3]
raw = os.path.join(out, 'raw'); os.makedirs(raw, exist_ok=True)
for f in j['frames']:
    dst = os.path.join(raw, f['koaid'] + '.fits')
    for a in range(4):
        try:
            d = urllib.request.urlopen('https://koa.ipac.caltech.edu/cgi-bin/getKOA/nph-getKOA?return_mode=json&filehand='
                                       + f['filehand'], timeout=300).read()
            assert d[:6] == b'SIMPLE'
            open(dst, 'wb').write(d)
            break
        except Exception as e:
            print('retry', f['koaid'], e); time.sleep(10)
txt = """[rdx]
    spectrograph = keck_hires
    detnum = 2
[baseprocess]
    use_biasimage = False
[calibrations]
    [[wavelengths]]
        bad_orders_maxfrac = 0.5
        ech_separate_2d = False
        refframe = observed
    [[tilts]]
        tracethresh = 30
        spat_order = 2
        spec_order = 4

setup read
Setup A:
  binning: 1,3
  dispname: RED
setup end

data read
 path %s
filename | frametype | calib | comb_id
""" % os.path.abspath(raw)
for i, f in enumerate(j['frames']):
    txt += f"{f['koaid']}.fits | {f['type']} | 0 | {i + 1 if f['type'] == 'science' else -1}\n"
txt += "data end\n"
pyp = os.path.join(out, j['night']); os.makedirs(pyp, exist_ok=True)
open(os.path.join(pyp, 'night.pypeit'), 'w').write(txt)
with open(os.path.join(pyp, 'run.log'), 'w') as fo:
    r = subprocess.run(['run_pypeit', 'night.pypeit', '-o', '-c'], cwd=pyp, stdout=fo, stderr=subprocess.STDOUT)
cal = os.path.join(pyp, 'Calibrations')
print('returncode', r.returncode, sorted(os.listdir(cal)) if os.path.isdir(cal) else None)
json.dump(dict(night=j['night'], frames=j['frames'], returncode=r.returncode), open(os.path.join(pyp, 'job.json'), 'w'))
