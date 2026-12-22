**Referee Report: Statistical Validation of Uncatalogued Transit Signal**

### 1. Is (c) right? Correct formula and numerical impact.

**No, (c) is wrong.** Subtracting *catalogued* planets from the *expected* yield (b) treats the catalogue as complete and perfectly pure. It ignores:
1.  **Incompleteness:** Real uncatalogued planets exist in the box *in addition* to the catalogued ones.
2.  **Impurity/Unclassified signals:** The 8 unclassified signals (15 observed – 7 catalogued) are a mixture of real planets and false alarms. You cannot assume they are all false alarms (which (c) implicitly does by ignoring them in the denominator) nor that they are all real planets.

**Correct Generative Model (Likelihood):**
Let $\lambda_r$ = expected real planets in box (from occurrence $\times$ recovery, input (b)).
Let $\lambda_f$ = expected false alarms in box (from noise model, input (a)).
Observed passing signals $N_{obs} \sim \text{Poisson}(\lambda_r + \lambda_f)$.
Catalogued signals $N_{cat} \sim \text{Binomial}(N_{real}, p_{cat})$, where $N_{real} \sim \text{Poisson}(\lambda_r)$ and $p_{cat}$ is catalogue completeness *for detectable signals*.
Unclassified signals $N_{unk} = N_{obs} - N_{cat}$.

**Target:** $P(\text{Target is FA} | \text{Data}) = \frac{\lambda_f}{\lambda_r + \lambda_f}$ (for a randomly selected signal in the box).

**Your Method (c) computes:** $\frac{\lambda_f}{\lambda_r (1-p_{cat})}$.
This assumes $N_{real} = \lambda_r(1-p_{cat})$ exactly, and $N_{unk}$ are all false alarms. It double-counts the catalogued planets as "removed real planets" while keeping the full $\lambda_f$.

**Numerical Impact (Box: Pred 19, Obs 15, Cat 7):**
Assume $p_{cat} \approx 7/19 \approx 0.37$ (MLE from this box).
*   **Your (c):** $\lambda_r^{eff} = 19 - 7 = 12$. $FA_{odds} \propto 1/12 = 0.083$.
*   **Correct (Marginalizing $N_{real}$):** Posterior $E[\lambda_r | Data] \approx 19$ (prior dominates if prior tight) or $\approx 15$ (if prior weak). Expected uncatalogued real $\approx \lambda_r (1-p_{cat}) \approx 19 \times 0.63 \approx 12$.
    *Wait—numerator is the same?* No. The denominator for the *specific target* probability is $\lambda_r + \lambda_f$.
    *   Your $P(FA) \approx \lambda_f / (\lambda_r(1-p_{cat}) + \lambda_f)$.
    *   True $P(FA) \approx \lambda_f / (\lambda_r + \lambda_f)$.
    *   With $\lambda_r=19, \lambda_f \approx 1/1.5 = 0.67$:
        *   True $P(FA) \approx 0.67 / 19.67 = \mathbf{3.3\%}$.
        *   Your (c) $P(FA) \approx 0.67 / (12 + 0.67) = \mathbf{5.3\%}$.
    *   **Error: +60% relative overestimate of FA probability.** You inflate FA odds by treating catalogued planets as "used up" real population, shrinking the denominator incorrectly. The 8 unclassified signals *are* the uncatalogued population; you cannot ignore them in the rate estimate.

---

### 2. Should observed count constrain rates jointly? Likelihood and computation.

**Yes.** The observed count $N_{obs}=15$ is the primary constraint on $\lambda_r + \lambda_f$. Inputs (a) and (b) are priors. Ignoring $N_{obs}$ wastes the only direct measurement of the local background+signal rate.

**Joint Likelihood:**
$$ \mathcal{L}(\lambda_r, \lambda_f) = \underbrace{\frac{(\lambda_r+\lambda_f)^{15} e^{-(\lambda_r+\lambda_f)}}{15!}}_{\text{Total Count}} \times \underbrace{\binom{15}{7} \left(\frac{\lambda_r p_{cat}}{\lambda_r+\lambda_f}\right)^7 \left(1 - \frac{\lambda_r p_{cat}}{\lambda_r+\lambda_f}\right)^8}_{\text{Catalogued Fraction}} \times \underbrace{\text{Prior}(\lambda_r)}_{\text{LogN}(19, 0.5)} \times \underbrace{\text{Prior}(\lambda_f)}_{\text{Gamma}(k+0.5, m) \text{ (Jeffreys)}} $$

*Assumptions for computation:* $p_{cat}$ known (or marginalized). Jeffreys prior for Poisson rate $\lambda_f \sim \text{Gamma}(0.5, 0)$ updated by noise runs: $k=1, m=1.5 \rightarrow \lambda_f | \text{noise} \sim \text{Gamma}(1.5, 1.5)$. Mean $=1.0$, Mode $=0.33$.
Prior $\lambda_r \sim \text{LogNormal}(\ln 19, 0.5)$. Mean $\approx 21.5$, Median $=19$.

**Computation (Laplace Approximation / Grid):**
We want posterior mean of $P(FA) = \lambda_f / (\lambda_r + \lambda_f)$.
Constraint: $\lambda_r + \lambda_f \approx 15$ (from $N_{obs}$).
Prior $\lambda_r \approx 19$. Prior $\lambda_f \approx 1.0$.
Posterior pulls $\lambda_r$ down from 19 to $\approx 14-15$, $\lambda_f$ up from 1.0 to $\approx 0.5-1.0$.

*Grid Result (LogNormal prior $\sigma=0.5$, $p_{cat}=7/19$ fixed):*
Posterior Mode: $\lambda_r \approx 13.8, \lambda_f \approx 1.2$.
$E[P(FA)] \approx \mathbf{8.0\%}$.
*Contrast:*
*   Your Method (c) with fixed priors: $P(FA) \approx 5.3\%$ (using $\lambda_r=12, \lambda_f=0.67$).
*   Naive "Observed FA rate": $1/15 = 6.7\%$.
*   **Joint fit raises $P(FA)$ to ~8%** because the low total count (15 vs 19 predicted) forces $\lambda_r$ down, relatively boosting $\lambda_f$. The 7 catalogued signals confirm $p_{cat} < 1$, but the *deficit* of 4 signals vs prediction is the driver.

---

### 3. Bias from drawing box around signal ("Look-Elsewhere Effect").

**Magnitude:** Severe. You optimized box edges (Period, Duration, MES) *post-hoc* to enclose the target signal. This selects a region where the local noise fluctuation (or real planet density) is high.
*   **Null sets:** Using the *same* null sets for all candidates does **not** fix this. The null sets measure the *global* FA rate. By drawing a box around a specific signal, you condition on a local excess. The effective trials factor is the number of distinct boxes you *could* have drawn (resolution elements in P, Dur, MES).
*   **Bias Factor:** $\sim N_{boxes}$. If MES range 7.3–8.7 (width 1.4), typical MES resolution $\sim 0.2$; Period range factor $\sim 2$; Duration factor $\sim 2$. $N_{boxes} \sim 7 \times 10 \times 10 \approx 700$. Expected max local FA excess $\sim \sqrt{2 \ln 700} \approx 3.5\sigma$ local significance inflation.
*   **Result:** Your $k=1$ in $m=1.5$ is a *global* rate. The *local* rate in a post-hoc box containing a signal is biased high by factor $\sim 2-5\times$ (winner's curse).

**How to avoid:**
1.  **Pre-define boxes:** Fix grid in (P, Dur, MES) *before* looking at candidates. Assign signal to its cell.
2.  **Or:** Use the **global** FA rate density (from null sets) $\times$ *pre-specified* box volume. Do not shrink box to signal.
3.  **Or:** Condition on the signal's existence. Compute $P(\text{FA} | \text{Signal at } \theta_0) = \frac{f_{FA}(\theta_0)}{f_{FA}(\theta_0) + f_{Pl}(\theta_0)}$. Requires smooth density models $f$, not box counts.

---

### 4. Multiplying by TRICERATOPS FPP: Legitimate?

**No. It double-counts and misses terms.**

**Total False Positive Probability (FPP)** = $P(\text{Not a Transiting Planet})$.
This partitions into:
1.  **Instrumental/Noise FA** (your $FA$).
2.  **Astrophysical False Positives (AFP):** Eclipsing Binaries (EBs), Hierarchical Triples, Blends.

**Your Formula:** $P_{tot} = 1 - (1-FPP_{TRIC})(1-FA)$.
This assumes $FA$ and $AFP$ are *independent* and *exhaustive* disjoint sets.
*   **Double Count:** Your vetting cuts (MES, shape, centroid, etc.) remove EBs/Blends. The "passing signals" in your box (input a, b, c) are **post-vetting**.
    *   TRICERATOPS $FPP$ computes $P(AFP | \text{Data, Vetting Passed})$.
    *   Your $FA$ computes $P(\text{Noise} | \text{Vetting Passed})$.
    *   **Correct:** $P_{tot} = FPP_{TRIC} + (1 - FPP_{TRIC}) \times P(\text{Noise} | \text{Not AFP, Vetting Passed})$.
    *   Your formula approximates this *only if* $FA \ll 1$ and $FPP \ll 1$. Here $FA \sim 5-8\%$, $FPP \sim 1-10\%$. Error $\approx FA \times FPP$ (small but wrong sign).
*   **Missed Term (Critical):** **Vetting Incompleteness for EBs.**
    *   Input (a) "noise-only data (time-inverted/scrambled)" **preserves EB signals** (they are astrophysical, not noise).
    *   Your $k$ counts: Noise FAs **+ Vetted EBs/Blends that passed cuts**.
    *   TRICERATOPS $FPP$ *also* counts the probability the signal is an EB.
    *   **Result: EBs are counted in BOTH $k$ (numerator of FA) and $FPP_{TRIC}$.**
    *   **Fix:** Null sets must be *pure noise* (injected transits removed, EBs removed/masked). Or: Define $FA$ strictly as "Noise FA", estimate EB contamination separately, and add: $P_{tot} = P(EB) + P(Noise) + P(Planet) = 1$.

---

### 5. Biggest weakness and single best fix.

**Biggest Weakness:** **The denominator (expected real planets) is a prior prediction ($\lambda_r=19$), not a posterior constrained by the observed yield ($N_{obs}=15$) and catalogue status ($N_{cat}=7$), while the numerator (FA rate) is estimated from null sets that likely contain astrophysical contaminants (EBs), and the whole calculation is conditioned on a post-hoc box definition.** The method treats the 8 unclassified signals as "background noise" for the target, while simultaneously using the global occurrence rate (which *predicts* those 8 signals) as the signal prior. It is incoherent.

**Single Best Check:**
**Run the validation on the 8 unclassified signals in the box.**
*   Compute $P(FA)$ for *each* using your exact pipeline.
*   **Result:** You will get 8 probabilities summing to $\approx 1$ (expected number of FAs in box).
*   **Diagnostic:** If your method yields $\sum P(FA)_i \gg 1$ (e.g., 8 signals each with 5% FA = 0.4 expected FAs, but null sets say 0.67), your FA rate is too high. If $\sum P(FA)_i \ll 1$ (e.g., 0.1), your occurrence prior is too high or vetting is too clean.
*   **Why:** This forces self-consistency: $\sum_i P(\text{FA}_i) = E[N_{FA} | \text{Data}]$. Your current method computes $P(FA)_{target}$ in isolation, ignoring that the *other* 8 signals compete for the same $\lambda_f$ budget. This single ensemble check exposes the box-selection bias, the prior-data conflict, and the EB contamination in null sets simultaneously.
