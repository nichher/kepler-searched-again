{{COMMON}}

## This job
Review a new single/double-transit detector for Kepler long-cadence light curves (st_search.py is the existing
box-filter event finder it builds on). st_feat.py computes per-event features from the PDCSAP flux and Kepler
engineering columns (SAP flux, background, MOM_CENTR, POS_CORR, quality flags); st_train.py builds a training
table (injected trapezoid transits = positives; events of the flipped light curve and events at shared-glitch
times = negatives), trains a gradient-boosting classifier with a star-level train/test split, and reports
injection completeness and real-vs-flipped candidate counts; st_ttv.py tests whether a dip's period range
(from duration + stellar density + data coverage) matches a perturber implied by a TTV super-period
(first-order resonances j:j-1 and a far perturber); st_scan.py runs the catalogue; st-run.yml is the GitHub
Actions workflow (outputs encrypted). Focus on: index/grid alignment between features and the event times
(off-by-one, half-window), leakage between train and test (same star, same event in both), whether the flipped
control is built exactly like the real list, unit errors (days/hours, ppm), the resonance formula and the
coverage test in st_ttv.py, and any way a real transit would be systematically scored as a glitch. Severity-ranked.
