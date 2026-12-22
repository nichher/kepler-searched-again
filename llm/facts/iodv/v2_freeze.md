# v2 FREEZE

Written before any fit, residual, velocity or statistic of a sealed (even-numbered) night was computed with the v2 extraction.
(Known exceptions, all logged in v2_log.md and v2_plan.md: the sealed nights were part of the old v1 all-night numbers; one sealed night,
HD 10700 20091206, was used to validate the extraction by residual and chunk scatter only; extraction log lines of sealed nights
(S/N, flux ratio, order-match correlation) were read; the frame rule of Amendment 2 was derived from those log lines and one raw-frame look.)

## The frozen method
1. **Extraction** `hires2/extract2.py`, `hires2/night2.py`: aperture +-4.5 px with exact fractional pixel weights, background 5.5-8.5 px both
   sides, pixel flat from up to 10 quartz frames (borrowed from the previous processed night if fewer than 3 match), tracing on the science
   frame, cosmic rays 6 sigma. Wavelength plane from v1. Frame rule: a frame whose worst order-match correlation is < 0.8 is left out
   (time, barycentric velocity and published mean follow the remaining frames); a night with no frame left is a logged failure.
2. **Fit** `iodc/pipeline.py` with `iodc/settings.json` unchanged (two passes, 11-Gaussian LSF, flat weights, Chauvenet), shared kernel
   `src/iodk_kernel.h` version 1, backend `cpu`, double precision.
3. **Template** the star's original deconvolved template plus NITER = 2 joint iterations (`iodc/template.py` Stack, gain 1), leave-one-night-out
   as in `iodc/v2.py: chain_obs` (the night being measured is left out of both stacks; the intermediate full template has seen it at
   weight 1/N, a known small leak). All nights of the star are used (tuning and sealed), as written in v2_plan.md.
4. **Night velocity** `iodc/combine.py: chunk_series` with defaults (chunk offsets and weights from the chunk series of all nights of the star,
   no published value involved); barycentric correction with barycorrpy. A night with fewer than 300 chunk velocities is rejected (rule of gate 2).
5. One setting for all stars. Nothing is chosen per star.

## How NITER = 2 was chosen (tuning nights only, out/v2_scores.txt)
| iterations | 55 Cnc | HD 10700 | HD 185144 | HD 9407 | pooled | three steady stars |
|---|---|---|---|---|---|---|
| v1 extraction, v1 method | 8.29 | 10.67 | 4.02 | 4.44 | 7.71 | 7.40 |
| extract2, 1 (= v1 method) | 7.02 | 3.10 | 1.43 | 3.58 | 4.68 | 2.87 |
| extract2, 2 | 4.46 | 3.18 | 2.51 | 2.11 | 3.38 | 2.68 |
| extract2, 3 | 3.94 | 2.82 | 2.83 | 2.44 | 3.18 | 2.71 |
Rule written in advance (v2_plan.md): adopt a step if pooled d drops >= 5% and at most one star gets worse by > 5%. Step 1 -> 2: -28%, one star
worse (HD 185144): adopted. Step 2 -> 3: -6%, two stars worse (HD 185144 +13%, HD 9407 +16%): not adopted. Stopping rule (a) is met (2.68 < 3).
Honest caveats: 8 to 13 nights with published values per star, so the per-star numbers are uncertain by 20-25%; HD 185144 gets worse with
every iteration (its barycentric range is 8 km/s, so the stack cannot separate star, iodine and detector frames); "all three steady stars
under 3 m/s" holds at iteration 3 on the tuning nights but not at the adopted iteration 2 (HD 10700: 3.18).

## Injection on tuning nights before the freeze (out/v2_inject.txt)
K = 10 m/s sinusoid multiplied into the real spectra, full chain, compared with the same chain on the unchanged spectra:
    2026-12-22T10:25:20Z injection K=10 9407 tune (8 nights, NITER 2): slope 0.9515 +- 0.0374, rms of (recovered - injected) 0.57 m/s
    2026-12-22T10:39:23Z injection K=10 9407 tune model=refined (8 nights, NITER 2): slope 1.0023 +- 0.0327, rms of (recovered - injected) 0.44 m/s
    2026-12-22T10:43:36Z injection K=10 10700 tune (12 nights, NITER 2): slope 0.9484 +- 0.0147, rms of (recovered - injected) 0.47 m/s
    55 Cnc tuning nights, iteration 1: slope ours/published 1.0079 +- 0.0378 (n 13, published rms 55.9 m/s)
    55 Cnc tuning nights, iteration 2: slope ours/published 1.0160 +- 0.0236 (n 13, published rms 55.9 m/s)
    55 Cnc tuning nights, iteration 3: slope ours/published 1.0099 +- 0.0211 (n 13, published rms 55.9 m/s)
    2026-12-22T10:59:02Z injection K=10 10700 tune model=refined (12 nights, NITER 2): slope 0.9925 +- 0.0204, rms of (recovered - injected) 0.44 m/s
The signal is injected as a model ratio, in two forms. With the model of the FIRST template the recovered amplitude is 5% low
(HD 9407 0.952 +- 0.037, HD 10700 0.948 +- 0.015; the second is significant and sits at the edge of the brief's 5% requirement, outside
the plan's 2%). With the model of the REFINED template it is 1.002 +- 0.033 and 0.993 +- 0.020. The real planets of 55 Cnc (tuning
nights, our velocities against the published ones) give 1.016 +- 0.024 at two iterations. Reading adopted for the freeze: the first
form injects the first template's own errors, which the chain then corrects, so part of that artificial signal cannot be found again;
a real Doppler shift is recovered in full. This reading fits the three measurements but is not proven, and it is the one judgement
call in this freeze: read literally with the first form, the plan's adoption rule (slope within 2%) would have kept NITER = 1
(tuning scores in the table above). The report states amplitudes as uncertain by up to 5%.

## What is run after the freeze, once each
1. `scripts/v2/sealed.py`: all nights, scored on the sealed nights; d = ours - published with the mean of the scored nights removed per star;
   rms per star, pooled, and pooled over the three steady stars; the v1 numbers of the same nights from out/gate2_*.txt (v1 extraction and
   method, leave-one-night-out). 55 Cnc is scored like the others (the published velocities contain the planets, so they cancel in d), and its
   planet amplitudes at the published periods are fitted from our velocities and from the published ones on the same nights.
   Whatever comes out is reported. Failed nights are listed, not repaired.
2. Injections on all nights, K = 2, 5, 10 m/s (`scripts/v2/inj_tune.py K STAR all`, both model forms where time allows).
Held-out stars of heldout.md: not run in this session (no new public nights were extracted); stated as not done.

## Manifest
Frozen at **2026-12-22T10:59:32Z** (UTC). SHA-256 over the list below: **5fa75e85d9c7f2abebe81552a63ce0abef2afd111abc39a66916e2451a50a4cd**

    132cc4ce21c3a8b3ac8704a5e7e44c7a1b650bd32513eda15c975d38ecdf0f51  Makefile
    e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855  hires2/__init__.py
    5f52b17adce0139ba0f5d2ec3cbd1f90ca0ab66b6802795b772dcab4dd83b616  hires2/extract2.py
    b05cc258ba32cdd8da141cdbf74d53bcbdfe5ac879bf58efd96e7399b6545146  hires2/night2.py
    e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855  iodc/__init__.py
    f679b7d5f7cd7a9dd90348d1229396e69e6cf69ed98a489827e429a2029cec8a  iodc/combine.py
    c852cebcbb572d3873d9d57728d3fcca4c59f6ae6dfdfe72bca703f3533de34f  iodc/core.py
    36c9bf2111aa80253509eb50a0da0c97f83715d60b07409e1d210233d5c62ef0  iodc/data.py
    7ed3f724b3a7ac4169a924083958d238b890e595ce9713493e66c506959d3f43  iodc/evaluate.py
    e7009d3df68c111c8fa7c8641c2e4e68d43dde44d8fe3fcac44f1d513ab8d0e5  iodc/harness.py
    bad72552794c5c86af654cbfa6b604ecc62c83630a8edc4d90bd2ceea3d35038  iodc/inject.py
    3b11cd1e28c09f1a278197af5f4ce72163e97077c914d7705932e9b1dd539c36  iodc/orbit.py
    e5b833a244ee56d6ab589a72119494bd2c85bdbdfcc596538a2335270c2664b3  iodc/pipeline.py
    a05993cddfc1d75502fa68722ede45ffd4a34e1213a95e8d0288b5c94c688f94  iodc/published.py
    6c34aa1742dd2883054e7850e9b6835b804e9d199e9dc5e5cebb5ff70d6e8b07  iodc/settings.json
    a0c88a9ade16c2be68fc7f0ad57422af7025c6ab364526f6201e5a184adaece5  iodc/template.py
    cfd301a3ad7e48a2b79949f60719bdb7f91a9403f67fa7574ccf8f0c7ebdd40b  iodc/v2.py
    02b643df73a42e240a0dacb53edbdf3457c898a904da6db8ec14ff79ff0ce7ea  scripts/v2/inj_tune.py
    b6874da21f16708c6f4ac0b20b4a91632dcc35bca0a385f70f0aaee90163d953  scripts/v2/sealed.py
    0a1440777ab4f6be767e4bab2ab75228b31b7fb288d1215ab7bb804e322645d2  scripts/v2/x_all.py
    1d08b283eaa86f3d8cf4a708b929c4ff431a53b788eb4e57aed935ba710d8974  src/iodc.c
    0cc286999025aec2d9409e94157f5980928bc9e4164fac1f559fe6940af57983  src/iodc.h
    6b1386f674572842009cd2f077168c4a1180283ac85987fa703a2af027b0a1f0  src/iodk_cpu.c
    ea6f8971ed186ed2dce41ff71c44067d6241bdc530cb00b07e456d28e35389fd  src/iodk_cuda.cu
    9bdec7b90e1f675b756c0df35a093caea35223431ba6f9c0feaf4ab3f0f63cf2  src/iodk_host.h
    c75331c9fdaab481b377b3cfaf15a2c74ac628cc83f8efbac5df814aa29e0c41  src/iodk_kernel.h
    179886fd082debfe0b6b77d1f22ad5606c184a8d45488af6b02de00c23827dbc  tests/check_sync.py
    f4e9248243af8f7e89cc0570898f3726b6aa48482a75792861ee6d6b51497521  tests/ref/sync_data_v1.npz
    f9797faf67854efc208803944d7df04a05469033d6660a3c4a22ab1292330886  tests/ref/sync_v1.json
    4bfeb2a552afd1ab11373576ce0eade198bfd100a6f0c0716813f58aee62cb73  v2_plan.md
