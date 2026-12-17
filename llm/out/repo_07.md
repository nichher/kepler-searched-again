**HIGH — sure — `src/wt_slide.c:329` and `src/wt_slide_cuda.cu:118`**
Quoted host:
```c
} else { /* WT_METHOD_WELSCH */
    ...
    if (fabs(dmad) >= 1.0) continue;
    double weight = exp(-0.5 * dmad * dmad);
```
CUDA has the identical cutoff:
```c
} else { /* WT_METHOD_WELSCH */
    ...
    if (fabs(dmad) >= 1.0) continue;
    double weight = exp(-0.5 * dmad * dmad);
```
**Failure:** The Welsch weight is `exp(-0.5 * (distance/(cval*MAD))^2)`, which is nonzero for all finite distances. Truncating it at `|dmad| >= 1` discards samples that should still have weight `exp(-0.5) ≈ 0.607` at the cutoff and larger weights just outside. For example, a window with large excursions or a small MAD can drop most samples and return a strongly biased location estimate, and if all samples fall outside the cutoff `sum_w == 0`, producing `NaN`. This changes Welsch detrending and therefore transit detection results; the CUDA port has the same bug.
**Fix:** Remove `if (fabs(dmad) >= 1.0) continue;` from the `WT_METHOD_WELSCH` branches in both files.
