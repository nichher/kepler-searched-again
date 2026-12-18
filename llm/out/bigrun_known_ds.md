Two real bugs; the BKJD→MJD arithmetic itself is correct.

## 1. High — 100–1600 window discards valid finite ephemeris epochs and turns them into “period alone” leaks
**Lines:** 59–61, used by 84–85.

`e` is converted from full BJD correctly, but line 60 then replaces **every** finite epoch outside BKJD 100–1600 with NaN. `leak_match` subsequently treats that as “epoch unknown” and accepts any detection at the period or a harmonic, regardless of phase.

This is safe only if every input epoch is guaranteed to be an observed Kepler Q0–Q17 mid-time (roughly BKJD 121–1591). It is not safe for catalogues such as `PSCOMP`, whose full-BJD transit reference can be from pre-launch ground data or post-mission follow-up. Those are phase-valid epochs; modulo the period they still match Kepler events.

**Concrete input:** a PSCOMP row with a pre-launch reference epoch  
`KOI/PSCOMP, kic=1000001, period_d=5.0, epoch_bkjd=2454822.0`  
which is BKJD `-11.0` (MJD `54821.5`). A neighboring source has a genuinely different signal at `P=5.0`, `E=54934.5` MJD (2 d away modulo 5 d, well outside the epoch tolerance). With the window, the known epoch becomes NaN and `leak_match` returns `...:epoch-unknown`, classifying the new signal as `leak`. With the finite epoch retained, the phase check fails and the row is `new` with a `known_period_only` annotation.

This also applies above 1600, e.g. a valid Spitzer/ground follow-up transit at BKJD 2000.

**Smallest fix:** after BJD→BKJD conversion, only convert **non-finite** epochs to unknown; do not discard finite epochs based on the mission window. If the known-bad Kirk EB values still need suppression, gate that check on `r['source'] == 'EB_Kirk2016'` (or an explicit bad-EB range), not all catalogues. Keep the finite epoch so `leak_match` uses the phase check at line 91.

## 2. Medium — an unparseable/missing marker in epoch or duration drops the entire known signal
**Lines:** 53–64, especially 54–55, 61–63.

The whole row is parsed inside one `try`, and `except ValueError: pass` drops the row. `r['epoch_bkjd'] or 'nan'` handles an empty field, but not a whitespace-only field or a common missing marker such as `NA`. More seriously, `duration_h` is not used in `leak_match` at all, yet a bad duration value drops a perfectly valid known signal.

**Concrete input:**  
`KOI,1000001,K1.01,CONFIRMED,5.0,170.5,NA`  
with a detection at `P=5.0`, `E=55003.0` MJD. The epoch 170.5 BKJD is valid and converts to 55003.0 MJD, but `float('NA')` raises at line 62; the whole KOI row is skipped. The detection is consequently called `new` rather than `leak`, and `known_period_only` is empty. The same happens for `epoch_bkjd=' '`: `float(' ')` raises and the known row is lost instead of becoming epoch-unknown.

**Smallest fix:** parse epoch and duration independently, defaulting to NaN:
```python
try:
    e = float(r['epoch_bkjd'])
except (TypeError, ValueError):
    e = float('nan')
try:
    dur = float(r['duration_h'])
except (TypeError, ValueError):
    dur = float('nan')
```
Then apply the BJD conversion/window handling to `e`, and only drop the row if `kic` or `period_d` cannot be parsed.

## Checked, not bugs
- Line 59: `BJD - 2454833` is the correct BKJD conversion.
- Line 61: `BKJD + 54832.5` is the correct conversion to MJD.
- Line 60: the chained comparison correctly sends NaN to the unknown-epoch branch.
- For genuine observed Kepler Q0–Q17 mid-times, BKJD is about 121–1591, so the 100–1600 window does not discard those; the problem is applying it to non-observed ephemeris reference epochs as in item 1.
