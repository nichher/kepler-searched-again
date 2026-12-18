# autovet summary

updated 2026-12-18 23:48:45Z; attempts 34, accepted 3, lines changed vs v2.6.1: 8; paid OpenRouter spend today (2026-12-18): $0.0026

| version | dev kept | dev FP pass | dev FA | dev J | val kept | val FP pass | val FA | val J (no penalty) |
|---|---|---|---|---|---|---|---|---|
| v2.6.1 baseline | 201/212 | 35/295 | 11/1079 | 0.7785 | 104/115 | 25/148 | 2/516 | 0.7160 |
| best so far | 201/212 | 30/295 | 7/1079 | 0.8124 | 104/115 | 24/148 | 1/516 | 0.7325 |

Injection completeness (stored, not re-scored): dev 0.808, val 0.797

This run: rejected=11, llm-error=5, ACCEPTED=1

## Accepted changes

- #4 (gemini-3.8-flash): Lower the secondary fraction cutoff when the secondary eclipse is detected at very high significance (sec_sig >= 10) so high-SNR eclipsing binaries with deep primaries and shallower secondaries are rejected. | dev J 0.79485 val J 0.71605 | diffs/0004.diff
- #15 (deepseek/deepseek-v4.1-flash-1214): A highly significant positive out-of-transit wing excess (wing_frac > 0.4 and wing_sig > 10) indicates the dip is not confined to the transit window, as seen in inverted/variable light curves, so it should fail rather than only warn. | dev J 0.80775 val J 0.72281 | diffs/0015.diff
- #23 (gemini-3.8-flash): Lowering the positive wing-excess significance threshold from 10 to 7 catches inverted-light-curve false alarms with strong out-of-transit wing flares while remaining well above genuine planetary continuum variations. | dev J 0.81238 val J 0.7325 | diffs/0023.diff

## Last 15 attempts

- #20 llm-error: gemini: HTTP 503 UNAVAILABLE; z-ai/glm-5.3:free: HTTP 429 Provider returned error; nvidia/nemotron-3-ultra-550b-a55b:free: openrouter empty; google/gemma-4-31b-it:free: HTTP 429 Provider returned erro (-)
- #21 rejected:eval failed:  1129, in get_code
  File "<frozen importlib._bootstrap_external>", line 1059, in source_to_code
  File "<frozen importlib._bootstrap>", line 488, in _call_with_frames_removed
  File "/tm (openrouter)
- #22 rejected:no-diff (gemini)
- #23 ACCEPTED (gemini)
- #24 rejected:no-diff (openrouter)
- #25 rejected:no-diff (openrouter)
- #26 llm-error: gemini: HTTP 503 UNAVAILABLE; z-ai/glm-5.3:free: HTTP 429 Provider returned error; nvidia/nemotron-3-ultra-550b-a55b:free: openrouter empty; google/gemma-4-31b-it:free: HTTP 429 Provider returned erro (-)
- #27 rejected:no-diff (openrouter)
- #28 llm-error: z-ai/glm-5.3:free: HTTP 429 Provider returned error; nvidia/nemotron-3-ultra-550b-a55b:free: openrouter empty; nvidia/nemotron-3.5-super-vl:free: openrouter empty; recursive/flint-v1.1:free: openroute (-)
- #29 rejected:no-diff (openrouter)
- #30 rejected:dev-J-not-better (openrouter)
- #31 llm-error: nvidia/nemotron-3-ultra-550b-a55b:free: openrouter empty; nvidia/nemotron-3.5-super-vl:free: openrouter empty; nvidia/nemotron-3.5-lightning:free: openrouter empty; nvidia/nemotron-3-nano-omni-30b-a3b (-)
- #32 rejected:no-diff (openrouter)
- #33 rejected:eval failed: r); fails.append(fs)
            ^^^^^^^^^^^^^^^^^^^^^^
  File "/home/runner/work/kepler-tps-rewrite/kepler-tps-rewrite/autovet/evaluator.py", line 52, in _passes
    raise RuntimeError(f (gemini)
- #34 rejected:no-diff (openrouter)
