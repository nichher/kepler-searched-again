Let \(\lambda\) be the expected number of recoverable genuine planets in a box, \(c\) the number of passing signals already in a catalogue, \(u\) the number of uncatalogued passing signals, and \(\mu\) the expected number of noise false alarms in the real survey box. Uncertainties: \(\ln\lambda\sim N(\ln 19,\,0.5^2)\) (taking 19 as central/median), and \(k\sim {\rm Pois}(m\mu)\). For a catalogue planet that certainly passes, residual uncatalogued planet intensity is \(r=\lambda-c\), with \(\lambda\ge c\). If astrophysical false positives are also counted, add intensity \(\nu\).

1. **Is removing catalogue planets right?**

Partly. A signal known not to be in a catalogue cannot itself be one of the \(c\) catalogued planets, so catalogue planets must not compete as identities for this candidate. But the correct object is the *residual* uncatalogued rate, and one must not simply replace 19 by \(19-7=12\) and then ignore the other passing signals. The \(u-1\) other uncatalogued passes are a mixture of uncatalogued planets, noise, and possibly astrophysical FPs. They belong in the likelihood.

If the candidate is exchangeable with the other \(u\) uncatalogued passes, the competing-category weights are
\[
N_P=\int r\,{\rm Pois}(u-1;r+\mu)\,L(k;m\mu)\,p(\lambda)p(\mu)\,d\lambda d\mu ,
\]
\[
N_{\rm FA}=\int \mu\,{\rm Pois}(u-1;r+\mu)\,L(k;m\mu)\,p(\lambda)p(\mu)\,d\lambda d\mu ,
\]
up to a common \(1/u\), where \(r=\lambda-c\). With astrophysical FPs replace \(r+\mu\) by \(r+\mu+\nu\) and add a \(N_{\rm astro}\). Equivalently, condition on all \(u\) unknown passes and average \(r/(r+\mu)\) versus \(\mu/(r+\mu)\). Using total likelihood \(u\) with category fraction \(r/(r+\mu)\) gives exactly the same ratio as using the other \(u-1=7\) signals. This is the proper treatment of “signals that pass but whose nature is unknown.” They cannot all be subtracted as planets, nor ignored.

Numbers: \(15-7=8\) uncatalogued passes, one is the candidate and seven are background competitors. A crude residual-rate denominator is \(19-7=12\), not 19; failing to subtract overstates the planet alternative by \(19/12=1.58\). But treating the seven other unknown passes as certainly planets would leave only \(12-7=5\), and treating all eight as planets would leave 4, both wrong. With \(k=1,m=1.5\) and the joint count constraint below, the posterior mean is roughly \(\lambda\simeq15\), hence \(r\simeq8\), with \(\mu\simeq0.8\)–0.9. The resulting candidate FA probability is about 0.12, versus about \(1/(1+12)=0.077\) from the naive residual denominator and \(1/(1+19)=0.050\) without catalogue subtraction. So the issue is a factor of roughly 1.5–2.4 in the odds. Catalogue completeness/duplicate entries should also be modeled rather than subtracting the observed \(c\) blindly.

2. **Joint count constraint**

Yes. The same box count contains information about planet plus false-alarm rates, and ignoring it is wasteful and can produce impossible assignments (e.g. 12 expected residual planets but only 8 residual passes observed). For fixed known \(c\), the likelihood is
\[
L(\lambda,\mu)\propto
{\rm Pois}(k;m\mu)\;{\rm Pois}(u;\lambda-c+\mu)\,
\lambda^{-1}\exp\!\left[-\frac{\{\ln(\lambda/19)\}^2}{2(0.5)^2}\right]p(\mu),
\qquad \lambda\ge c,
\]
with \(u=8\), \(k=1\), \(m=1.5\), and \(p(\mu)\propto\mu^{-1/2}\) for Jeffreys or \(p(\mu)\propto1\) for uniform. If \(\nu\) is retained, replace \(\lambda-c+\mu\) by \(\lambda-c+\mu+\nu\). Candidate odds use the same integrand with \(u-1=7\) and numerator weight \(\mu\) (FA) versus \(r=\lambda-c\) (planet).

Arithmetic for the null term: with \(k=1,m=1.5\),
\[
L_{\rm null}\propto \mu^{1}\,e^{-1.5\mu},\qquad
p_{\rm Jeff}(\mu)=\mu^{-1/2}\Rightarrow
\mu|k\sim {\rm Gamma}(1.5,\;{\rm rate}\ 1.5),
\]
mean \(1.5/1.5=1.0\). Uniform gives \({\rm Gamma}(2,1.5)\), mean \(1.333\). Combining with \({\rm Pois}(8;\lambda-7+\mu)\) and the lognormal \(\lambda\) shifts the posterior toward smaller \(\lambda\): quadrature over \(\lambda\) gives posterior mean \(\lambda\approx15.0\), so \(r\approx8\), and posterior \(\mu\) of order \(0.8\)–0.9. Averaging \(\mu/(r+\mu)\) with the Jeffreys prior gives
\[
P_{\rm FA}\approx 0.12,\qquad O_{\rm FA:P}\approx 0.14:1.
\]
Uniform prior gives about \(P_{\rm FA}\approx0.15\), \(O\approx0.18:1\). These numbers assume the seven catalogue entries are genuine fixed planets and ignore astrophysical FPs among the other seven unknown passes; including the latter would reduce the inferred planet/noise residual.

3. **Post-hoc box edges**

Potentially large and unquantifiable without the selection rule. A box drawn after seeing the signal guarantees that the target lies inside; a fixed box does not. That alone inflates the box count by one, which is one of 15 total or one of 8 uncatalogued passes (6.7% or 12.5%). More importantly, choosing edges and width conditional on the candidate changes the local noise and planet rate; the ordinary look-elsewhere factor is the number of statistically independent box placements/parameter cells from which the chosen box was selected. Candidate-specific likelihood should condition on it and use only the other \(u-1\) signals, as above, but that does not fix the changed parameter-space volume. The neighbouring 6.8-predicted/zero-observed result is not a valid check if that box was also selected post hoc; if both boxes were pre-specified, zero observed with mean 6.8 has \(e^{-6.8}\approx1.1\times10^{-3}\), indicating a serious prediction/selection failure.

Avoid it by pre-registering boxes/selection rules before unblinding, reporting all boxes rather than the selected one, or calibrating the entire adaptive procedure with blind injections and multiplication by the effective number of trial boxes. An independent hold-out season/star sample is the cleanest validation.

4. **Multiplying by TRICERATOPS FPP**

\[
1-(1-P_{\rm FPP})(1-P_{\rm FA})
\]
is valid only if \(P_{\rm FA}\) is defined conditionally on “not an astrophysical false positive.” It is not generally valid for two probabilities both computed after the same vetting cuts. Noise and astrophysical eclipse are mutually exclusive explanations of the same candidate, not independent events. In odds form, if TRICERATOPS supplies \(P_{\rm ast}\), use
\[
O_{\rm ast}=\frac{P_{\rm ast}}{1-P_{\rm ast}},\qquad
P_{\rm nonplanet}=
\frac{O_{\rm ast}+O_{\rm FA}}{1+O_{\rm ast}+O_{\rm FA}} ,
\]
not a product. For example, with \(P_{\rm ast}=0.2\) and \(P_{\rm FA}=0.12\), the product formula gives \(1-0.8\cdot0.88=0.296\), whereas odds combination gives \(O_{\rm ast}=0.25\), \(O_{\rm FA}=0.136\), total \(0.386/1.386=0.278\).

Eclipsing binaries create a real double-counting risk: if the fixed shape/centroid/odd-even vetting cuts already reject an EB population, raw TRICERATOPS FPP still includes those scenarios unless recomputed conditional on passing those cuts. Conversely, EBs that do pass the cuts must appear either in the TRICERATOPS term or in the \(\nu\) term of the box-count likelihood, not in both and not nowhere. The noise-only inverted/scrambled null contains no real EBs, so overlap there is mainly through conditioning on the same cuts.

5. **Biggest weakness and single best check**

The largest weakness is that the planet denominator and box selection are not calibrated end-to-end: an occurrence×recovery model is used for post-hoc boxes, while its neighbouring prediction is 6.8 and none is seen (\(P\sim10^{-3}\)); small-\(m\) null sets are secondary, though sharing the same null copies across candidates also destroys independence across candidates. A single most informative check is a blind, pre-registered hold-out audit: fix boxes and selection rules before unblinding on held-out stars/seasons, run the identical search and vetting, and compare observed versus predicted passing counts and null counts across all boxes. If recovery is in doubt, repeat the same audit with injected transits so injection and selection see exactly the same pipeline. This simultaneously tests the 19-vs-15 residual count, the 6.8-vs-0 failure, and the post-hoc-box bias; increasing \(m\) alone would only tighten the noise term and would not repair a biased denominator or selection.
