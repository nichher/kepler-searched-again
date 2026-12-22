# iodine-c

[![DOI](https://zenodo.org/badge/1506851300.svg)](https://doi.org/10.5281/zenodo.25532595)

Radial velocities of stars from Keck/HIRES spectra taken through an iodine cell, written in C with a matching CUDA build and a small
Python wrapper. It starts from the raw frames in the public Keck archive and ends with one velocity per night.

The observation model follows [pyodine](https://gitlab.com/Heeren/pyodine) (Heeren et al. 2023). See `NOTICE` and "Credit" below.

**Status: research code, version 2.** It is tested on four bright stars against published velocities. It is about 40 times faster than
pyodine on one CPU core. It has not been shown to match the Keck team's own pipeline, and it has been tried on one instrument set-up only.

## What changed in version 2

Version 1 had a fault in the step that turns a detector image into a spectrum (the extraction). The star's light crosses one detector
pixel roughly every 95 pixels along the spectrum, and the v1 extraction let the measured brightness rise and fall by 1-2% with that
rhythm. That ripple was four to five times larger than the photon noise, and it limited every v1 result. Version 2 replaces the
extraction (`hires2/extract2.py`). Details are in `CHANGELOG.md` and `docs/v2_log.md`.

## Accuracy

The test: our velocity of a night minus the published velocity of the same exposures (Teklu et al. 2025, A&A 702, A68), scatter over
nights, in m/s. Smaller is better. The published values are used for scoring only.

How the test was kept honest: the nights of each star were numbered by date. Odd nights ("tuning") were used to develop version 2.
Even nights ("sealed") were not fitted with the new extraction until the method had been written down with a checksum
(`docs/v2_freeze.md`). The sealed nights were then scored once. Exceptions are listed in the freeze document; the main one is that
the old v1 numbers were made with all nights.

| star | sealed nights scored | v1 | **v2** | v2 on tuning nights (nights) |
|---|---|---|---|---|
| 55 Cnc | 14 | 8.8 | **4.8** | 4.7 (13) |
| HD 10700 (tau Ceti) | 11 | 6.3 | **4.0** | 3.6 (10) |
| HD 185144 (sigma Dra) | 10 | 3.4 | **3.4** | 2.6 (8) |
| HD 9407 | 5 | 4.5 | **2.4** | 1.7 (8) |
| all four, pooled | 40 | 6.6 | **4.0** | |
| three steady stars, pooled | 26 | 5.0 | **3.5** | |

Under 3 m/s on the sealed nights: HD 9407. Not under 3 m/s: HD 10700 (tau Ceti), HD 185144 (sigma Dra). The pooled value has a 68% range of 3.6-4.4 m/s (bootstrap over nights); v2 is better than v1 in 100% of the resamples.

Sealed nights that could not be scored (failed extraction, or no published value): 55 Cnc: 20091207; HD 10700 (tau Ceti): 20060903; HD 9407: 20091207, 20091231.

Known signals. The published velocities contain the planets, so they cancel in the difference above. As a direct check:
55 Cnc, 27 nights with published values: planet b amplitude 72.7 +- 3.2 m/s from our velocities, 71.8 +- 2.3 from the published velocities of the same nights (literature: 71.4); planet c 12.7 +- 2.6 against 12.5 +- 1.8. Slope of ours against published: 0.998 +- 0.018.

Injected signals. A 10 m/s sine wave was multiplied into real spectra and the full method was run again (`scripts/v2/inj_tune.py`):

    injection K=10 9407 tune (8 nights, NITER 2): slope 0.9515 +- 0.0374, rms of (recovered - injected) 0.57 m/s
    injection K=10 9407 tune model=refined (8 nights, NITER 2): slope 1.0023 +- 0.0327, rms of (recovered - injected) 0.44 m/s
    injection K=10 10700 tune (12 nights, NITER 2): slope 0.9484 +- 0.0147, rms of (recovered - injected) 0.47 m/s
    55 Cnc tuning nights, iteration 1: slope ours/published 1.0079 +- 0.0378 (n 13, published rms 55.9 m/s)
    55 Cnc tuning nights, iteration 2: slope ours/published 1.0160 +- 0.0236 (n 13, published rms 55.9 m/s)
    55 Cnc tuning nights, iteration 3: slope ours/published 1.0099 +- 0.0211 (n 13, published rms 55.9 m/s)
    injection K=10 10700 tune model=refined (12 nights, NITER 2): slope 0.9925 +- 0.0204, rms of (recovered - injected) 0.44 m/s
    injection K=10 9407 all model=refined (15 nights, NITER 2): slope 1.0059 +- 0.0099, rms of (recovered - injected) 0.24 m/s
    injection K=10 10700 all model=refined (23 nights, NITER 2): slope 0.9878 +- 0.0086, rms of (recovered - injected) 0.27 m/s

"slope" is recovered amplitude divided by injected amplitude; 1 is perfect. The result depends on how the signal is injected: made with
the model of the first template it comes back about 5% low; made with the model of the refined template it comes back at 1.00 within the
errors; and the real planets of 55 Cnc come back at full amplitude. Our reading is that the first form carries the errors of the first
template into the injected signal, but we cannot prove it, so treat amplitudes as uncertain by up to 5%.

## Speed

One CPU core, one star-night (624 pieces of spectrum, two fitting passes), same spectra for both codes:

| code | CPU seconds per star-night |
|---|---|
| pyodine (with speed fixes, `tests/pyodine_fixes.patch`) | 81 - 93 |
| iodine-c, shared CPU/GPU kernel (version 2 default) | 2.0 - 2.3 (about 40 times faster) |
| iodine-c, v1 library (`IODC_BACKEND=legacy`) | 1.3 - 1.7 (measured for version 1) |

Three nights (HD 10700, HD 185144, 55 Cnc), `bench/bench.py`, on a shared two-core machine under load. The new extraction is not
included: it takes about 15-25 s per raw frame, mostly image processing in PypeIt and download.

The GPU build has been run once, on a rented NVIDIA RTX 3090 (24 GB, nvcc 12.4; host AMD EPYC 7H12). **It is not faster than the CPU.**

| build | pieces of spectrum per second (one fitting pass, 19 parameters) |
|---|---|
| CPU, one core | 721 |
| CPU, all cores of that host | 4840 |
| RTX 3090, 60000 pieces in one batch | 1753 |
| RTX 3090, 6000 pieces | 1010 |

So the card does the work of about 2.4 CPU cores. The same check on that machine: CPU, CUDA source compiled for the CPU, and the card agree
to 3e-6 m/s per piece and 3e-7 m/s per night against the stored reference, and the card and the CPU of the same host are bit-identical.
Use the CPU build. The GPU build is kept because it is tested to give the same numbers, not because it is quick.

## CPU and GPU give the same numbers

Both builds compile the same fitting code (`src/iodk_kernel.h`), in double precision throughout. `make check-sync` runs a small fixed
data set through each build and compares with stored reference velocities (`tests/ref/`): 0.1 m/s per piece of spectrum, 0.01 m/s per
night. If two builds settle on different solutions of equal quality, that is listed and counted as a failure. The reference file is
versioned with the kernel, the settings and the data, and the check refuses to run against a reference that does not belong to them.
The CI job (`.github/workflows/ci.yml`) runs this on GitHub's free machines, using the CUDA source compiled for the CPU.

## Limits

- Each per-star number rests on a handful of nights (see the table) and is uncertain by 20-30%.
- Development used the same four stars. No star that the method has never seen has been scored yet.
- The error bars that the code prints are too small, by a factor of about 1.5 to 2. Compare random halves of the pieces instead
  (`iodc/v2.py: halfsplit`).
- The template improvement needs about 10 nights spread over the year. For HD 185144, whose line-of-sight motion from the Earth's
  orbit covers only 8 km/s, more iterations made the tuning nights worse.
- Very bright exposures can saturate the detector. A saturated frame is dropped by a fixed rule; a night with no good frame is lost.
- Cosmic-ray hits smaller than about 8% of the local brightness are not caught by the extraction; the fit rejects most of them later.
- The wavelength scale and exposure mid-times still come from the v1 calibration (PypeIt).
- The iodine reference spectrum is a 1993 scan of the Keck cell.
- One set-up has been tried: HIRES, middle detector, about 5000-6250 A.
- The line-spread function has 11 free parts and several equally good solutions; a single start does not always find the best one.

## Install

    make                    # gcc (or clang) with OpenMP; builds the CPU kernel, the CUDA source compiled for the CPU, and the v1 library
    make check-sync         # CPU and GPU path against the reference
    make test               # unit tests; those that need real spectra or pyodine are skipped
    make cuda               # optional: needs nvcc; then  make check-sync BACKENDS=cpu,emu,cuda

Python 3.10 or later with numpy and scipy. Real data also needs astropy, h5py, barycorrpy and, for the calibration, PypeIt.
`-march=native` is used: build on the machine that runs the code.

## Quick start

    from iodc import data, pipeline, template, combine
    atlas = data.load_atlas('atlas.h5')              # iodine reference: wavelength_air, flux_normalized
    tem   = data.Template('star_template.h5')        # star template in pyodine's layout
    obs   = [data.Obs(f) for f in files]             # planes: flux, error, continuum, wavelength (orders x pixels)
    fit   = pipeline.Fitter(atlas, tem)
    R     = [fit(o) for o in obs]                    # velocities of every piece of every night
    rv, err = combine.chunk_series([r['vel'] - r['dv'] for r in R], None)[:2]      # one velocity per night

The version 2 method (two rounds of template improvement, each night measured with a template that never saw it) is
`iodc.v2.chain_obs(obs, tem)`. `tests/test_synthetic.py` is a complete example on invented data. One night from raw archive frames:
`hires2.night2.process(...)`; the loop over all nights is `scripts/v2/x_all.py`.

| path | content |
|---|---|
| `src/iodk_kernel.h`, `iodk_cpu.c`, `iodk_cuda.cu` | the fit, shared by CPU and GPU |
| `src/iodc.c` | v1 library: model, template stack |
| `iodc/` | wrapper, two-pass fit, template improvement, combination, barycentric correction, injection |
| `hires2/` | version 2 extraction from raw frames |
| `extraction/` | archive download, calibration (PypeIt), v1 extraction and co-adding |
| `scripts/v2/`, `out/`, `docs/` | the scripts, result files, plan, freeze and log behind the numbers above |
| `tests/`, `bench/`, `gpu_pod/` | tests, timing, one-command GPU run |

Data directory (`IODC_DATA`): `atlas/keck_i2_nso1993_003.h5`, `coadd/<HD number>/*.fits`, `templates/<HD number>_template.h5`,
`published/rv.tsv` (VizieR J/A+A/702/A68). No spectra are shipped; `extraction/` and `hires2/` fetch them from the archive.
The scripts in `scripts/v2/` are the ones that were run; `iodc/harness.py`, `iodc/combine.py` and `iodc/published.py` differ from the
frozen copies only in where they look for data, so their checksums differ from the freeze manifest.

## Credit

- **pyodine** (Heeren, Tronsgaard, Grundahl et al. 2023, A&A 674, A164; MIT licence). The observation model, the placement of the pieces,
  the starting values and the rejection rule follow its published source. `NOTICE` has its licence.
- **Keck Observatory Archive (KOA)**, operated by the W. M. Keck Observatory and the NASA Exoplanet Science Institute, under contract
  with NASA. All spectra are public archive data.
- **Published velocities**: Teklu et al. 2025, A&A 702, A68 (VizieR J/A+A/702/A68).
- **PypeIt** for the basic image processing and calibration; **barycorrpy** for the barycentric correction; the **iodine atlas** is the
  1993 NSO scan of the Keck cell.

## AI assistance

Most of this code, its tests and this text were written by AI models (Anthropic's Claude) working under the direction of the
author, who set the goals and reviewed the results. No part has been reviewed by a specialist in precision radial velocities. Check the
method against your own data before relying on it; the test record in `docs/` is there so that you can.

## Licence

MIT (`LICENSE`). pyodine's MIT licence text is in `NOTICE`.
