**Review summary** – The changes for the KBonus stretch goal are largely solid.  
The four C‑level speed‑ups (items 1‑4) are **bit‑identical to the old code for every input** (NaN, Inf, ±0, duplicates, n=1/2, even/odd, s0 near n).  
The MEX wrapper, the Python converter, and the shell hooks are functionally correct; only a few low‑severity nits and one medium‑severity documentation gap remain.

---

### A.  C‑level numerical primitives (items 1‑4)

| # | Severity | File / lines | What goes wrong & when | Smallest fix |
|---|----------|--------------|------------------------|--------------|
| A1 | **verified correct** | `src/octnum.c` 97‑110 (`on_select`) | Hoare quickselect terminates correctly, handles duplicates, Inf, and ±0 (the latter only appears in `on_median`, where a zero‑median falls back to the original full sort). No NaNs are ever passed to `on_select` (callers guard). |
| A2 | **verified correct**
