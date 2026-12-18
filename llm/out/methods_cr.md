### 1. Overstated, unsupported, internally inconsistent, or numerically wrong claims

*(Note: Arithmetic for the Clopper–Pearson interval [161/162 $\to$ 96.6–99.98%], TCE recovery [743/1696 = 43.8%], cost scalings [\$64–144, \$60,000, \$280–9,150], fold speedup [117.4/100.8 = 1.16$\times$], and Poisson scaling [$3 \times 200{,}038/37{,}383 = 16.05$, 95% CI 3.3–46.9] checks out. The issues below are evidentiary or logical.)*

1. **Overstated and unsupported NASA cost baseline (Lines 5, 29, 35).**  
   - **Line 5:** `"A full search of 200,038 stars is estimated at \$64–170, against \$60,000 for NASA’s code on rented CPUs."`  
   - **Line 29:** `"NASA’s unmodified code is estimated at 10 CPU-hours per star: 2 million CPU-hours, about \$60,000 at \$0.03 per vCPU-hour (from ten stars, none finished in 6 h)."`  
   - **Issue:** Ten stars failing to finish in 6 h establishes only a lower bound ($>6$ CPU-hr/star), not an estimate of 10 CPU-hr/star. Worse, this reflects interpreted GNU Octave with an unoptimized median filter rather than NASA's production environment, whereas replacing the median filter drops NASA's path to \$280–9,150 (Line 29). Citing only \$60,000 in the Abstract (and Figure 1a) cherry-picks an uncompetitive baseline.  
   - **Replacement (Line 5):** `"A full search of 200,038 stars is estimated at \$64–170 on rented GPUs, compared with \$280–9,150 for NASA’s code under Octave with a fast median filter (or >\$36,000 unmodified)."`  
   - **Replacement (Line 29):** `"Under Octave without modification, none of ten test stars finished in 6 h, implying >1.2 million CPU-hours (>\$36,000 at \$0.03 per vCPU-hour)."`

2. **Internal contradiction on running NASA's unmodified code (Line 9 vs. Lines 17, 29).**  
   - **Line 9:** `"NASA’s MATLAB code (<https://github.com/nasa/kepler-pipeline>) still runs unmodified under GNU Octave 8.4, but only through quarter stitching."`  
   - **Issue:** Contradicts Line 17 (star-by-star comparison with NASA's "full TPS") and Line 29 (timing "NASA's unmodified code" on 10 stars). Clarify what patches or environment enabled full-TPS execution.  
   - **Replacement (Line 9):** `"NASA’s MATLAB code (<https://github.com/nasa/kepler-pipeline>) runs unmodified under GNU Octave 8.4 only through quarter stitching; running the full TPS requires patching the bugs noted below."`

3. **Undefined denominator in reliability comparison (Line 25).**  
   - **Line 25:** `"At 36–46 d, 3 of 96 passed v2.6.1, predicting about 16 noise passes (95% range 3–47) over the full search, against 3 real passes there."`  
   - **Issue:** The sample for "3 real passes there" is unstated (the 37,383-star subset, the 10,000-star pilot, or all 200,038 stars? With known planets excluded?). Comparing a 200,038-star noise prediction (16) against an unspecified subset ("3 real passes") is invalid.  
   - **Replacement (Line 25):** `"At 36–46 d, 3 of 96 flipped detections passed v2.6.1, predicting about 16 noise passes (95% Poisson interval 3–47) over 200,038 stars, compared with [N] real passes [in the same 37,383-star sample / across all 200,038 stars, excluding known planets]."`

4. **Misattributed discrepancy in Abstract (Line 5 vs. Line 17).**  
   - **Line 5:** `"A star-by-star comparison with NASA’s full TPS covers 4 of a planned 150 stars; the one difference traces to NASA’s quarter-edge veto, which my code lacks."`  
   - **Issue:** Line 17 attributes the discrepancy to NASA's robust-statistic loop (threshold 6.8), not a dedicated quarter-edge veto.  
   - **Replacement (Line 5):** `"A star-by-star comparison with NASA’s full TPS covers 4 of a planned 150 stars; the one discrepancy traces to NASA’s robust-statistic loop, which my code lacks."`

5. **Overstated scope of whitening validation in Abstract (Line 5 vs. Line 15).**  
   - **Line 5:** `"Gap filling is bit-identical to NASA’s released code and noise whitening agrees to about $10^{-12}$."`  
   - **Issue:** Whitening was checked only on Kepler-7, where agreement is $\le 4\times 10^{-13}$.  
   - **Replacement (Line 5):** `"Gap filling is bit-identical to NASA’s released code on 110 test stars, and noise whitening on Kepler-7 agrees to $\le 4\times 10^{-13}$."`

6. **C syntax typo and unqualified "bug" claim (Line 19).**  
   - **Line 19:** `"Examples: the fold’s phase loop accumulates floating-point error and can write past its buffer; \`windowSize = windowSize–\` is undefined behaviour in C, so even median windows are never made odd (1.5% lower noise estimate at 1.5 h on Kepler-7); and a release-skew error crashes the search after its first detection."`  
   - **Issue:** `windowSize–` uses an en-dash instead of `--`. Also, undefined behavior in C may have compiled differently in NASA's DR25 production build; clarify that these bugs are in the public GitHub release as compiled/run today.  
   - **Replacement (Line 19):** `"Examples in the public release as built under GCC/Octave: the fold’s phase loop accumulates floating-point error and can write past its buffer; \`windowSize = windowSize--\` is undefined behaviour in C, leaving even median windows even (1.5% lower noise estimate at 1.5 h on Kepler-7); and a release-skew error crashes the search after its first detection."`

---

### 2. Statistical and methodological weaknesses

1. **Premature end-to-end validation (Line 17).**  
   - **Line 17:** `"A star-by-star comparison with NASA’s full TPS is under way (4 of 150 stars so far)."`  
   - **Issue:** Validating 4 of 150 planned stars (2.7%)—with 1 of 4 diverging by $\Delta\text{MES}=4.8$—is too incomplete to support a methods note claiming validation against NASA's code. Complete the 150-star comparison before publication, or state the exact scope achieved.  
   - **Replacement (Line 17):** *(After completing the run)* `"A star-by-star comparison with NASA’s full TPS on [N] stars shows agreement in period, epoch, and maximum MES at all 14 durations on [K] stars; the remaining [N-K] discrepancies trace to NASA’s unported vetoes."`

2. **Unquantified GPU-vs-CPU accuracy and partial duration check (Line 15).**  
   - **Line 15:** `"The CPU reference fold matches NASA’s C fold kernel on Kepler-7 to a relative MES difference of $6\times10^{-8}$ over 857,049 periods (three durations)."`  
   - **Issue:** Only 3 of 14 durations on 1 star were checked against NASA's C kernel, and the quantitative agreement between the GPU packed-FP16/FP64 fold and the CPU reference (Line 11) is never reported.  
   - **Replacement (Line 15):** `"The CPU reference fold matches NASA’s C fold kernel on Kepler-7 to a relative MES difference of $6\times10^{-8}$ over 857,049 periods (three of 14 durations); the GPU fold matches the CPU reference to [max relative MES difference] across [N] stars and all 14 durations."`

3. **Undocumented vetter and mixed versions across period bins (Line 25).**  
   - **Line 25:** `"On held-out DR25 data, vetter v2.6.1 keeps 408 of 438 confirmed planets, passes 82 of 590 known false positives and 18 of 2,235 inverted false alarms, with injection completeness 0.801. In 37,383 flipped stars, 5 of 104 robust detections at 10–30 d passed (vetter v2.4/v2.5; robust means at least three events and MES $\ge7.1$ on unmasked inputs and without the largest event)."`  
   - **Issue:** The vetter is never defined (rule-based vs. ML, features, training/holdout split). Using v2.4/v2.5 at 10–30 d and v2.6.1 at 36–46 d confounds period dependence with software changes.  
   - **Replacement (Line 25):** `"To assess reliability, I applied a [brief description of vetter architecture and training/holdout split] (v2.6.1), which retains 408/438 held-out DR25 confirmed planets while passing 82/590 false positives and 18/2,235 inverted false alarms (injection completeness 0.801). Re-running v2.6.1 uniformly on 37,383 flipped stars passes [X]/104 robust detections at 10–30 d and 3/96 at 36–46 d (robust: $\ge 3$ events and MES $\ge 7.1$ unmasked and without the largest event)."`

4. **Incomplete injection-recovery reporting (Line 23).**  
   - **Line 23:** `"Injections into planet hosts (detection threshold 6.5) are recovered 17, 21, 32 and 44% in label-MES bins 6.0–6.5 to 7.5–8.0 (true MES $\approx0.87\times$ label)."`  
   - **Issue:** Missing sample sizes ($N$) and uncertainties; unexplained drop in threshold from 7.1 to 6.5; selection bias from injecting only into planet hosts; undefined "label-MES" vs. "true MES."  
   - **Replacement (Line 23):** `"In [N] transit injections into [description of hosts] (searched to MES $\ge 6.5$ to probe sub-threshold behavior), recovery is 17, 21, 32, and 44% ($\pm$ [uncertainties]) across injected-MES bins 6.0–6.5 to 7.5–8.0 (where measured MES $\approx 0.87\times$ injected MES due to [cause])."`

---

### 3. Missing information needed for reproducibility

1. **Input data products and search parameter grid (Line 9).**  
   - **Line 9:** `"TPS (Jenkins 2002; Jenkins et al. 2010) fills short gaps, whitens the light curve with a wavelet noise model, folds the whitened flux over trial periods, phases and 14 durations (1.5–15 h), and reports a multiple-event statistic (MES; detection threshold 7.1; Thompson et al. 2018)."`  
   - **Issue:** Omits input light-curve type (DR25 PDCSAP vs. SAP), period range searched, minimum transit count, and compiler/CUDA versions.  
   - **Replacement (Line 9):** `"TPS (Jenkins 2002; Jenkins et al. 2010) takes DR25 [PDCSAP/SAP] light curves, fills short gaps, whitens the flux with a wavelet noise model, folds over trial periods ([P_min–P_max] d, $\ge$[N_tr] transits), phases, and 14 durations (1.5–15 h), and reports a multiple-event statistic (MES; threshold 7.1; Thompson et al. 2018)."`

2. **Selection of the 110-star validation set (Line 15).**  
   - **Line 15:** `"Gap filling: all 70 \`fill_short_gaps\` calls on Kepler-7 and all 6,022 calls on a 110-star test set are bit-identical, including the random numbers drawn; the stitched Kepler-7 light curve is byte-identical."`  
   - **Issue:** Selection criteria/KIC list for the 110 stars and the RNG implementation matching Octave/MATLAB are unstated.  
   - **Replacement (Line 15):** `"Gap filling (using a matching [RNG name] implementation): all 70 \`fill_short_gaps\` calls on Kepler-7 and all 6,022 calls on a 110-star test set ([selection criteria, KIC list in repository]) are bit-identical; the stitched Kepler-7 light curve is byte-identical."`

3. **Fragmented, mutable code references (Line 39).**  
   - **Line 39:** `"<https://github.com/nichher/kepler-tps-rewrite> (MIT). Code and vetter v2.6.1: branch \`nasa-gpu\`, commit 8da5852a; README: \`main\`, d7f2345f; NASA comparison: \`n01-nasa-resumable\`, 3351b6e5."`  
   - **Issue:** Three unmerged branches are ephemeral. AAS journals strongly recommend a single tagged release archived with a persistent Zenodo DOI.  
   - **Replacement (Line 39):** `"The code, vetter v2.6.1, validation scripts, and KIC lists are archived on Zenodo (doi:[DOI], tag v[X.Y], MIT license; development repository at <https://github.com/nichher/kepler-tps-rewrite>)."`

---

### 4. Wording a journal editor would object to

1. **Internal GitHub jargon (Line 31).**  
   - **Line 31:** `"PR \#25 added a gap-skipping screen kernel: fold time on 60 stars fell from 117.4 to 100.8 s (1.16$\times$)."`  
   - **Issue:** "PR #25" is internal repository shorthand inappropriate for a journal article.  
   - **Replacement (Line 31):** `"Adding a gap-skipping screen kernel reduced total fold time on 60 stars from 117.4 to 100.8 s (1.16$\times$)."`

2. **Informal title overpromising validation (Line 1).**  
   - **Line 1:** `"# A GPU Reimplementation of the Kepler Transiting Planet Search, Checked Against NASA's Released Code"`  
   - **Issue:** "Checked Against" is informal and overstated given the 4-star full-TPS comparison.  
   - **Replacement (Line 1):** `"# A GPU Reimplementation and Preliminary Validation of the Kepler Transiting Planet Search"`

3. **Casual AI-assistance disclosure (Lines 19, 39).**  
   - **Line 19:** `"Two were found by an LLM code review and confirmed in Octave."`  
   - **Line 39:** `"Code and text were developed with AI assistance (Claude); I am responsible for the content."`  
   - **Issue:** Per AAS editorial policy, specify the model/version and scope of AI use cleanly in a dedicated disclosure sentence rather than informal shorthand.  
   - **Replacement (Line 19):** `"Two were identified during AI-assisted code review and confirmed in Octave."`  
   - **Replacement (Line 39):** `"Portions of the code and manuscript text were drafted with assistance from Anthropic’s Claude [model/version]; the author verified all results and takes full responsibility for the content."`

---

### 5. Fit to RNAAS format

- **Word count & Abstract:** ~1,180 words total and ~132 words in the Abstract; both comply with RNAAS limits (1,500 words total; 150-word abstract).
- **Figure:** One two-panel figure complies with the single-figure/table limit. However, **Line 35** (`"**Figure 1.** (a) Estimated cost of searching all 200,038 DR25 targets: NASA's code on rented CPUs (estimate) and this work at the pilot rate and at the repository estimate."`) should be updated to include NASA's fast-median-filter range (\$280–9,150) rather than only the inflated \$60,000 estimate:  
  - **Replacement (Line 35):** `"**Figure 1.** (a) Estimated cost of searching 200,038 DR25 targets on rented hardware: NASA’s code under Octave (unmodified lower bound and fast-median-filter range) versus this GPU implementation (pilot rate and repository estimate)."`
- **Byline (Line 3):** `"Nicholas Hernandez (Independent Researcher), nicholascraighernandez@gmail.com"` should be formatted per AAS/RNAAS author metadata conventions (with ORCID if available, moving the email to correspondence metadata).

---

### Verdict

**Major problems.** The note is premature as submitted: the end-to-end comparison with NASA's full TPS covers only 4 of 150 planned stars, the headline \$60,000 cost comparison rests on an arbitrary 10 CPU-hr/star extrapolation of unoptimized Octave runs, the vetter is undocumented and inconsistent across period bins, and the key 40 d noise-vs-signal comparison lacks a defined denominator for real passes. Complete the validation sample, document and standardize the vetter, and revise the cost benchmark before resubmitting.
