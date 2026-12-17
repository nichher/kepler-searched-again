{{COMMON}}

Review two new analysis scripts for a Kepler transit-search rerun.
1. slb_filter.py: filters detections from an inverted-light-curve search (positive depth = brightening) for self-lensing binary candidates: stellar mass from logg and radius, expected white-dwarf lensing amplitude 2*(R_E/R*)^2 with R_E = sqrt(4 G M_wd a)/c and a from Kepler's third law, crossing duration P*R*/(pi*a), a glitch-date mask (BKJD intervals; detection epochs in MJD = BKJD + 54832.5), known-signal exclusion.
2. pilot_longdur.py: injection/false-alarm pilot comparing two trial-duration grids with a CPU transit search on synthetic light curves.
Report only REAL bugs: wrong physics or unit errors, wrong time-system conversions, wrong statistics, crashes, comparisons that cannot fail or silently drop data. Ignore style. For each: file, line, severity, one-sentence failure scenario, minimal fix. If a file looks correct say so.
