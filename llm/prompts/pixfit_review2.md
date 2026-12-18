Review this Python tool (v2) for correctness bugs (not style). It does multi-source PRF photometry of Kepler/K2 target
pixel files to decide which of several close stars carries a periodic (P/2 ellipsoidal) or transit signal. v2 adds an
ensemble verdict. Check specifically:
1. verdict_from_draws / analyze: the host is called only if it has the largest signed signal in >= 95 % of ensemble
   draws and signal/sigma >= 3. Is the dominance statistic (signed projection of the combined cos/sin amplitudes on
   the phase of the summed nominal fit; signed depth for transits) well defined? Any way a nominally dominant
   neighbour or the target is wrongly favoured (sign, phase reference, candidate set, NaN draws)?
2. make_draws / draw_positions: sky-frame (east, north) offsets converted with TPF.positions (RA scaled by cos dec,
   pixel scale 3.98"), plus per-TPF detector-frame offsets; the PRF shape perturbation via prf_image(scale). Right?
3. Per-draw refit of the common shift (fit_global) and, for K2, reuse of the nominal per-cadence shifts: acceptable?
4. harm_measure: moving-block residual bootstrap coef* = coef + pinv(A) r*; common resample index across sources;
   clipped cadences; combine_harmonic weighting (kappa-scaled e-/s, between-TPF chi inflation). Any bug?
5. Transit path: event_plan / event_depths, whole-event bootstrap with a common index across sources,
   off-phase empirical error, combine_transit pooling when TPFs have different events.
6. run_injections: independent PRF (offset in sky frame converted to detector frame, PRF width scale),
   baseline subtraction (inject minus original on the same measurement), amplitude per TPF = amp * kappa,
   frac normalisation, K2 injection moving with nominal shifts.
7. PRF: PRF class clips before normalising; lattice_sum / prf_image renormalise per phase; check_prf_norm.
8. Weighted least squares with 1/FLUX_ERR pixel weights (_wls) and cond_number.
List each real bug with line number and a concrete fix. Say "no bug" for items that are fine. Be brief.

Keep your reasoning short and put the findings in the answer.
