Review these small Python tools. They read public Roman Space Telescope WFI commissioning data from the AWS open-data bucket (S3 listing, header range reads, detector footprints from s_region polygons, L4 parquet source catalogs cross-matched into light curves).

Find real bugs only: wrong results, crashes, silent data loss, pagination or retry errors, wrong coordinate handling (RA wrap, cos(dec)), polygon or point-in-polygon mistakes, cross-match radius or units errors, time-sorting or grouping bugs, normalisation or zero-point errors, and statistics errors in the precision and binned-noise estimates.

For each bug give: file:line, what goes wrong, a concrete failing input, and a minimal fix. Skip style. If there are no real bugs, say so.
