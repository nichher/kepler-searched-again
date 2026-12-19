# autovet summary

updated 2026-12-19 16:15:46Z; attempts 76, accepted 6, lines changed vs v2.6.1: 11; paid OpenRouter spend today (2026-12-19): $0.0115

| version | dev kept | dev FP pass | dev FA | dev J | val kept | val FP pass | val FA | val J (no penalty) |
|---|---|---|---|---|---|---|---|---|
| v2.6.1 baseline | 201/212 | 35/295 | 11/1079 | 0.7785 | 104/115 | 25/148 | 2/516 | 0.7160 |
| best so far | 202/212 | 28/295 | 7/1079 | 0.8233 | 104/115 | 23/148 | 1/516 | 0.7393 |

Injection completeness (stored, not re-scored): dev 0.808, val 0.797

This run: rejected=8, llm-error=2, ACCEPTED=1

## Accepted changes

- #4 (gemini-3.8-flash): Lower the secondary fraction cutoff when the secondary eclipse is detected at very high significance (sec_sig >= 10) so high-SNR eclipsing binaries with deep primaries and shallower secondaries are rejected. | dev J 0.79485 val J 0.71605 | diffs/0004.diff
- #15 (deepseek/deepseek-v4.1-flash-1214): A highly significant positive out-of-transit wing excess (wing_frac > 0.4 and wing_sig > 10) indicates the dip is not confined to the transit window, as seen in inverted/variable light curves, so it should fail rather than only warn. | dev J 0.80775 val J 0.72281 | diffs/0015.diff
- #23 (gemini-3.8-flash): Lowering the positive wing-excess significance threshold from 10 to 7 catches inverted-light-curve false alarms with strong out-of-transit wing flares while remaining well above genuine planetary continuum variations. | dev J 0.81238 val J 0.7325 | diffs/0023.diff
- #35 (gemini-3.8-flash): Lower the TTV depth consistency p-value threshold from 1e-3 to 1e-4 when timing shifts are coherent, recovering confirmed planets with large TTVs. | dev J 0.8167 val J 0.7325 | diffs/0035.diff
- #50 (nvidia/nemotron-3-nano-omni-30b-a3b-reasoning:free): Add a check for strong negative wing excess to flag inverted dips as failures, reducing inverted false alarm rate while preserving existing behavior. | dev J 0.81989 val J 0.7325 | diffs/0050.diff
- #75 (nvidia/nemotron-3-nano-omni-30b-a3b-reasoning:free): Lower the required wing‑sig magnitude for negative wing‑excess to -5, catching more moderate inverted dips as strong failures and reducing inverted false alarms. | dev J 0.82328 val J 0.73925 | diffs/0075.diff

## Last 15 attempts

- #62 rejected:no-diff (gemini)
- #63 rejected:patch-failed: patching file /tmp/tmpo7bertlx/section.py Hunk #1 FAILED at 1. 1 out of 1 hunk FAILED -- saving rejects to file /dev/null  (openrouter)
- #64 rejected:patch-failed: patching file /tmp/tmptu395bfc/section.py Hunk #1 FAILED at 1. 1 out of 1 hunk FAILED -- saving rejects to file /dev/null  (openrouter)
- #65 rejected:no-diff (openrouter)
- #66 rejected:patch-failed: patching file /tmp/tmp662wmie5/section.py Hunk #1 FAILED at 1. 1 out of 1 hunk FAILED -- saving rejects to file /dev/null  (openrouter)
- #67 rejected:dev-J-not-better (gemini)
- #68 rejected:dev-J-not-better (openrouter)
- #69 llm-error: gemini: TimeoutError; z-ai/glm-5.3:free: HTTP 429 Provider returned error; nvidia/nemotron-3-ultra-550b-a55b:free: openrouter empty; google/gemma-4-31b-it:free: HTTP 429 Provider returned error; nvidi (-)
- #70 llm-error: gemini: TimeoutError; z-ai/glm-5.3:free: HTTP 429 Provider returned error; nvidia/nemotron-3-ultra-550b-a55b:free: openrouter empty; google/gemma-4-31b-it:free: HTTP 429 Provider returned error; nvidi (-)
- #71 rejected:patch-failed: patching file /tmp/tmp7vpthdsr/section.py Hunk #1 FAILED at 1. 1 out of 1 hunk FAILED -- saving rejects to file /dev/null  (openrouter)
- #72 rejected:patch-failed: patching file /tmp/tmp667_d5wh/section.py Hunk #1 FAILED at 1. 1 out of 1 hunk FAILED -- saving rejects to file /dev/null  (openrouter)
- #73 rejected:no-diff (openrouter)
- #74 rejected:patch-failed: patching file /tmp/tmp1041so9x/section.py Hunk #1 FAILED at 1. 1 out of 1 hunk FAILED -- saving rejects to file /dev/null  (openrouter)
- #75 ACCEPTED (openrouter)
- #76 rejected:no-diff (openrouter)
