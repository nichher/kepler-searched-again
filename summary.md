# autovet summary

updated 2026-12-18 19:34:15Z; attempts 17, accepted 2, lines changed vs v2.6.1: 8; paid OpenRouter spend today (2026-12-18): $0.0026

| version | dev kept | dev FP pass | dev FA | dev J | val kept | val FP pass | val FA | val J (no penalty) |
|---|---|---|---|---|---|---|---|---|
| v2.6.1 baseline | 201/212 | 35/295 | 11/1079 | 0.7785 | 104/115 | 25/148 | 2/516 | 0.7160 |
| best so far | 201/212 | 30/295 | 8/1079 | 0.8077 | 104/115 | 24/148 | 2/516 | 0.7228 |

Injection completeness (stored, not re-scored): dev 0.808, val 0.797

This run: rejected=6, llm-error=3, ACCEPTED=1

## Accepted changes

- #4 (gemini-3.8-flash): Lower the secondary fraction cutoff when the secondary eclipse is detected at very high significance (sec_sig >= 10) so high-SNR eclipsing binaries with deep primaries and shallower secondaries are rejected. | dev J 0.79485 val J 0.71605 | diffs/0004.diff
- #15 (deepseek/deepseek-v4.1-flash-1214): A highly significant positive out-of-transit wing excess (wing_frac > 0.4 and wing_sig > 10) indicates the dip is not confined to the transit window, as seen in inverted/variable light curves, so it should fail rather than only warn. | dev J 0.80775 val J 0.72281 | diffs/0015.diff

## Last 15 attempts

- #3 rejected:dev-J-not-better (gemini)
- #4 ACCEPTED (gemini)
- #5 rejected:patch-failed: patching file /tmp/tmp60rplwqy/section.py patch: **** malformed patch at line 12:     (gemini)
- #6 rejected:no-diff (gemini)
- #7 rejected:no-diff (gemini)
- #8 rejected:no-diff (openrouter)
- #9 rejected:val-worse (gemini)
- #10 rejected:no-diff (openrouter)
- #11 rejected:no-diff (openrouter)
- #12 llm-error: gemini: HTTP 503 UNAVAILABLE; z-ai/glm-5.3:free: openrouter empty; nvidia/nemotron-3-ultra-550b-a55b:free: openrouter empty; google/gemma-4-31b-it:free: HTTP 429 Provider returned error; nvidia/nemotr (-)
- #13 llm-error: gemini: TimeoutError; z-ai/glm-5.3:free: openrouter empty; nvidia/nemotron-3-ultra-550b-a55b:free: openrouter empty; google/gemma-4-31b-it:free: HTTP 429 Provider returned error; nvidia/nemotron-3.5-s (-)
- #14 rejected:tests-failed: test_vet_periodic.py: AssertionError: {'kic': '1', 'period_d': 5.0, 'epoch_mjd': 55000.3, 'duration_h': 3.0, 'n_other': 0, 'n_masked_other': 0, 'crowdsap': nan, 'n_tr': 71, 'depth_ppm': np.float64(16.09882064888805), 'snr' (gemini)
- #15 ACCEPTED (openrouter)
- #16 rejected:no-diff (openrouter)
- #17 llm-error: gemini: TimeoutError; z-ai/glm-5.3:free: HTTP 429 Provider returned error; nvidia/nemotron-3-ultra-550b-a55b:free: openrouter empty; google/gemma-4-31b-it:free: HTTP 429 Provider returned error; nvidi (-)
