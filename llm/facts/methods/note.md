# A GPU Reimplementation of the Kepler Transiting Planet Search, Checked Against NASA's Released Code

Nicholas Hernandez (Independent Researcher), nicholascraighernandez@gmail.com

**Abstract.** I reimplemented the Kepler Transiting Planet Search (TPS), the module behind the DR25 threshold-crossing events, in C and CUDA for rented consumer GPUs. Gap filling is bit-identical to NASA’s released code and noise whitening agrees to about $10^{-12}$. On a random 10,000-star pilot, rules fixed in advance recover 161 of 162 DR25 confirmed planets (95% interval 96.6–99.98%). A star-by-star comparison with NASA’s full TPS covers 4 of a planned 150 stars; the one difference traces to NASA’s quarter-edge veto, which my code lacks. Flipped-light-curve controls show that vetted noise passes are rare below 30 d but comparable to real passes near 40 d. A full search of 200,038 stars is estimated at \$64–170, against \$60,000 for NASA’s code on rented CPUs. This note makes no planet claim.

## What was rebuilt

TPS (Jenkins 2002; Jenkins et al. 2010) fills short gaps, whitens the light curve with a wavelet noise model, folds the whitened flux over trial periods, phases and 14 durations (1.5–15 h), and reports a multiple-event statistic (MES; detection threshold 7.1; Thompson et al. 2018). I ported gap filling, whitening and the fold to C and CUDA. NASA’s MATLAB code (<https://github.com/nasa/kepler-pipeline>) still runs unmodified under GNU Octave 8.4, but only through quarter stitching. After each detection its transits are zero-weighted and the search repeats, up to six passes. NASA’s vetoes are not ported.

Gap filling and whitening are FP64 on the CPU. The GPU fold uses a certified packed-FP16 screen, with interval arithmetic bounding which phases can hold each period’s extremum, followed by exact FP64 re-evaluation of only those phases. On every rented machine the fold is checked against the CPU reference before searching. Hardware is rented RTX 3090, 4090 and A4000 GPUs (RunPod, Vast.ai).

## Validation against NASA’s code

Gap filling: all 70 `fill_short_gaps` calls on Kepler-7 and all 6,022 calls on a 110-star test set are bit-identical, including the random numbers drawn; the stitched Kepler-7 light curve is byte-identical. Whitening, Kepler-7, all 14 durations: coefficients agree to $7\times10^{-14}$ (relative) and single-event statistics to $4\times10^{-13}\sigma$. The CPU reference fold matches NASA’s C fold kernel on Kepler-7 to a relative MES difference of $6\times10^{-8}$ over 857,049 periods (three durations). On the 110 stars, 15 of the 31 DR25 TCEs on 14 of them were recovered, 14 as the star’s best detection, including every known planet’s primary.

A star-by-star comparison with NASA’s full TPS is under way (4 of 150 stars so far). Three stars agree in period, epoch and maximum MES at all 14 durations. On the fourth, my search gives MES 12.2 at 275.6 d from three events at quarter edges, while NASA’s gives 7.4: its robust-statistic loop (threshold 6.8) re-folds with dominating events removed, and mine has no such loop. I count this as agreement through the veto, 3 of 4 unmodified and 4 of 4 after allowing for it; four stars constrain little.

I found 11 bugs in NASA’s released code, each with a regression test. Examples: the fold’s phase loop accumulates floating-point error and can write past its buffer; `windowSize = windowSize–` is undefined behaviour in C, so even median windows are never made odd (1.5% lower noise estimate at 1.5 h on Kepler-7); and a release-skew error crashes the search after its first detection. Two were found by an LLM code review and confirmed in Octave.

## Recovery and reliability

The pilot is 10,000 DR25 targets drawn at random (seed 20261213) before any search. A DR25 TCE counts as recovered if a detection with MES $\ge7.1$ has a period within 1% and predicted transits covering at least 75% of the TCE’s; this rule was fixed before results. Of 1,696 TCEs, 743 (43.8%) are recovered, the rest being mostly later planets of multi-planet systems and systematics that NASA’s vetoes remove. Confirmed planets: 161 of 162 (99.4%; Clopper–Pearson 95% interval 96.6–99.98%); candidates: 68 of 77. The miss is a second planet found at MES 6.98 in the repeated search. Confirmed planets passed NASA’s own TPS, so this tests agreement with TPS, not independent completeness. Recovery by DR25 MES is in Figure 1b. Injections into planet hosts (detection threshold 6.5) are recovered 17, 21, 32 and 44% in label-MES bins 6.0–6.5 to 7.5–8.0 (true MES $\approx0.87\times$ label).

Following the DR25 reliability approach (Thompson et al. 2018; Bryson et al. 2020), I ran the search and vetter on flipped or scrambled light curves. On held-out DR25 data, vetter v2.6.1 keeps 408 of 438 confirmed planets, passes 82 of 590 known false positives and 18 of 2,235 inverted false alarms, with injection completeness 0.801. In 37,383 flipped stars, 5 of 104 robust detections at 10–30 d passed (vetter v2.4/v2.5; robust means at least three events and MES $\ge7.1$ on unmasked inputs and without the largest event). At 36–46 d, 3 of 96 passed v2.6.1, predicting about 16 noise passes (95% range 3–47) over the full search, against 3 real passes there. At about 40 d, search plus vetter cannot tell real signals from noise; long-period signals are not candidates on the search alone.

## Cost and speed

On Kepler-7 (one core), gap filling takes 7 s instead of 160 s and whitening 2.7 s instead of 279 s. The GPU fold takes 1.7 s per star on an RTX 3090 (mean, 60 stars). The pilot ran 623 stars per pod-hour at \$0.32 per 1,000 stars; later stages were projected at up to \$0.72, so 200,038 stars cost \$64–144 before retries (repository estimate \$170). NASA’s unmodified code is estimated at 10 CPU-hours per star: 2 million CPU-hours, about \$60,000 at \$0.03 per vCPU-hour (from ten stars, none finished in 6 h). With a fast median-filter replacement, measured NASA-path times of 167–5,489 s per star imply \$280–9,150 by the same arithmetic; either way the saving is large, but the factor is uncertain. These costs exclude development and vetting.

PR \#25 added a gap-skipping screen kernel: fold time on 60 stars fell from 117.4 to 100.8 s (1.16$\times$). Output is bit-identical on 60 searched stars (plain, flipped, scrambled, injected), with no MES difference.

![Figure 1](figure.png)

**Figure 1.** (a) Estimated cost of searching all 200,038 DR25 targets: NASA's code on rented CPUs (estimate) and this work at the pilot rate and at the repository estimate. (b) Pilot recovery of DR25 confirmed and candidate TCEs by DR25 MES, with Clopper-Pearson 95% intervals and counts recovered/total.

## Code availability

<https://github.com/nichher/kepler-tps-rewrite> (MIT). Code and vetter v2.6.1: branch `nasa-gpu`, commit 8da5852a; README: `main`, d7f2345f; NASA comparison: `n01-nasa-resumable`, 3351b6e5. NASA’s code is fetched from its repository (commit f58b21df). Code and text were developed with AI assistance (Claude); I am responsible for the content.

## References

- Bryson, S., Coughlin, J., Batalha, N. M., et al. 2020, AJ, 159, 279, doi:10.3847/1538-3881/ab8a30
- Jenkins, J. M. 2002, ApJ, 575, 493, doi:10.1086/341136
- Jenkins, J. M., Chandrasekaran, H., McCauliff, S. D., et al. 2010, Proc. SPIE, 7740, 77400D, doi:10.1117/12.856764
- Thompson, S. E., Coughlin, J. L., Hoffman, K., et al. 2018, ApJS, 235, 38, doi:10.3847/1538-4365/aab4f9
