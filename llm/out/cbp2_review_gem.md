NONE

After reviewing the code across all four files for correctness, security, and silent failures:

1) **`cbp_search.py`**:
   - **Template interpolation & ETV fit**: Linear cyclic interpolation in `template()` correctly handles phase wrap-around at 0/1 via modulo indexing `(i0 % nb)` and weight calculation `w = x - i0`. The 2D broadcasting in `chi` computation over shift grid `ds` and window segment `tt` correctly evaluates sum-of-squared residuals.
   - **Core mask phase arithmetic**: `core = np.mod((tt - bd - t0) / P - (a - pp), 1.0) <= (b - a) + 2 * pp` properly measures cyclic distance from window start phase `(a - pp)` to end phase `(b + pp)`, correctly masking core points across boundaries for both standard and phase-wrapped windows (`b > 1.0`).
   - **`_fitted` fallback**: `_fitted` tracks all cadences falling within epoch search windows `[lo, hi]` having $\ge 5$ points. Cadences in sparse epochs ($< 5$ points) receive `_fitted = False`, causing line 131 (`in_windows(ph_all, pw) & ~_fitted(...)`) to reliably revert them to the padded v1 window mask without leaving unmasked gaps.
   - **Multi-detrend matching & injection**: `DETREND_WINS` detrending, filter mask application (`good`), gap calculations, and signal injection loops preserve array dimensions, indexing, and reproducible PRNG seeding.

2) **`cbp_qats.py`**:
   - **Grouping & timing windows**: Logarithmic period grid generation, prediction offset loops (`t[i] + ks * Pp`), and dynamic timing window $W = \max(0.5, \min(0.25 P_{\text{bin}}, 3.0))$ operate cleanly over array bounds.
   - **Phase cluster rule**: `(d < 0.02).sum() < 3` using cyclic distance `d = np.abs(((ph - p) + 0.5) % 1.0 - 0.5)` accurately identifies and removes residual eclipse clusters within a 0.04 total phase window.
   - **Threshold indexing**: Threshold selection `thrS` / `thr1` safely guards against small control sample sizes via bounds-checking `k <= len(fS)`.

3) **`cbp_pixcheck.py`**:
   - **Centroids & difference image**: `w_dif` and `w_img` masking correctly handles NaN/negative values, and `frac_dip_outside_aperture` correctly applies optimal aperture bitwise filter `(ap & 2) > 0`.
   - **Archive/API handling**: URL construction and search result parsing correctly process MAST CSV and S3 public mirror endpoints.

4) **`cbp-full.yml`**:
   - **Data security**: Outputs are bundled into an encrypted tarball (`openssl enc -aes-256-cbc`) with a random 256-bit AES key RSA-OAEP encrypted to `cbp_pub.pem`. Raw CSV files and status text files are explicitly removed (`rm -f ...`) prior to artifact upload.
   - **Shell safety**: Arguments passed to Python inline scripts use heredoc escaping (`'EOF'`) and strict variable quoting, preventing injection risks or unhandled unencrypted outputs in step logs.
