"""Season cost / time estimate for the Roman bulge pipeline on interruptible Vast machines (ESTIMATE ONLY: this
script spends nothing). All inputs are explicit; defaults are the measured rates in docs/roman_bulge.md.

usage: cost.py [--n-lc 3e6] [--epochs 8570] [--search-core-s 1.6] [--phot-us 6] [--mode catalogue|pixels]
               [--machine-usd-h 0.15] [--cores 16] [--net-mbps 400] [--usd-per-tb 1.0] [--overhead 1.5]

Modes (what has to be downloaded):
  catalogue  L4 per-exposure PSF catalogues, projected column reads (as the commissioning pilot did):
             --cat-mb per catalogue (default 1.0 MB for ~6 columns), one catalogue per detector-epoch
  pixels     L2 cal images for this pipeline's own PSF photometry: --l2-mb per detector-epoch (331 MB; full
             files, since lz4 row bands make small cutouts wasteful), --stars-per-det light curves per detector
"""
import argparse
import math


def estimate(a):
    n_det = math.ceil(a.n_lc / a.stars_per_det) if a.mode == 'pixels' else a.n_det
    files = n_det * a.epochs
    mb = files * (a.l2_mb if a.mode == 'pixels' else a.cat_mb)
    tb = mb / 1e6
    dl_h = mb * 8 / a.net_mbps / 3600  # machine-hours spent downloading (one machine's link)
    decode_core_h = files * (a.l2_decode_s if a.mode == 'pixels' else a.cat_decode_s) / 3600
    phot_core_h = a.n_lc * a.epochs * a.phot_us * 1e-6 / 3600 if a.mode == 'pixels' else a.n_lc * a.epochs * 0.3e-6 / 3600
    search_core_h = a.n_lc * a.search_core_s * a.flip_factor / 3600
    inj_core_h = a.n_lc * a.inj_frac * a.search_core_s / 3600
    core_h = (decode_core_h + phot_core_h + search_core_h + inj_core_h) * a.overhead
    machine_h_cpu = core_h / a.cores
    # downloads overlap compute; a machine is busy for max(download, compute)
    machine_h = max(machine_h_cpu, dl_h) * 1.0
    usd = machine_h * a.machine_usd_h + tb * a.usd_per_tb
    return dict(mode=a.mode, detectors=n_det, files=files, download_TB=round(tb, 2), download_machine_h=round(dl_h, 1),
                decode_core_h=round(decode_core_h, 1), phot_core_h=round(phot_core_h, 1), search_core_h=round(search_core_h, 1),
                inj_core_h=round(inj_core_h, 1), total_core_h=round(core_h, 1), machine_h=round(machine_h, 1),
                usd=round(usd, 1), wall_h_on_10_machines=round(machine_h / 10, 1))


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument('--n-lc', type=float, default=3e6)
    p.add_argument('--epochs', type=int, default=8570, help='72-d season at 12.1 min (15 min: 6912)')
    p.add_argument('--mode', default='catalogue', choices=['catalogue', 'pixels'])
    p.add_argument('--n-det', type=int, default=126, help='catalogue mode: 7 fields x 18 detectors')
    p.add_argument('--stars-per-det', type=float, default=9.4e5, help='pixels mode: measured 3674 per 256^2 x 255')
    p.add_argument('--cat-mb', type=float, default=1.0)
    p.add_argument('--l2-mb', type=float, default=331.0)
    p.add_argument('--cat-decode-s', type=float, default=0.2)
    p.add_argument('--l2-decode-s', type=float, default=3.0)
    p.add_argument('--phot-us', type=float, default=2.5, help='measured FixedSolver us per star-frame (1 thread)')
    p.add_argument('--search-core-s', type=float, default=0.75, help='measured kfold CPU core-s per LC (1 thread; 7 durations, 0.5-36 d, 8,145 points)')
    p.add_argument('--flip-factor', type=float, default=1.0, help='flipped control comes from the same fold (min MES)')
    p.add_argument('--inj-frac', type=float, default=0.05, help='injection-recovery searches as a fraction of LCs')
    p.add_argument('--overhead', type=float, default=1.5, help='Python overhead, preemption reruns, vetting')
    p.add_argument('--cores', type=int, default=16)
    p.add_argument('--machine-usd-h', type=float, default=0.15)
    p.add_argument('--net-mbps', type=float, default=400.0)
    p.add_argument('--usd-per-tb', type=float, default=1.0, help='host bandwidth charge (cheap-bandwidth hosts ~0-3)')
    a = p.parse_args(argv)
    return estimate(a)


if __name__ == '__main__':
    import json
    print(json.dumps(main(), indent=1))
