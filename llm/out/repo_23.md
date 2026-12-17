HIGH — confidence: check — `tools/wt_detrend.c` lines 96–99/114 and `tools/wt_detrend_cuda.cu` lines 151–152/192/204  
Code: `if (end3 != end2) mv = (md != 0.0) ? 1 : 0;` passed directly to `wt_flatten(...)` / `wt_flatten_batch_cuda(...)`.
Failure: CLI documents `1 = usable, 0 = masked`, but `wt_slide` is ported from wotan, where mask arrays commonly use True/nonzero = masked. If `wt_flatten` expects wotan’s convention, all supplied masks are inverted: masked points are included and good points excluded, changing every trend and flat output. Confirm `wt_slide.c`’s mask convention; if True means masked, invert `mv` here (or convert before calling `wt_flatten`).
Fix: `mv = (md == 0.0) ? 1 : 0;` if wotan convention, or explicitly convert masks at the API boundary.

MED — confidence: likely — `tools/wt_detrend_cuda.cu` lines 271–285  
Code: `if (multi_star) { ... int r = read_multistar_csv(fp, &b); ... }` only reads `in_paths[0]`.
Failure: Running `wt_detrend_cuda --multi-star a.csv b.csv --output out.csv` silently ignores `b.csv` and exits 0; all stars/points in later files are lost from the output. The usage says `--multi-star` expects one file, so extra files should be rejected rather than ignored.
Fix: In `--multi-star` mode require `n_files == 1` (error otherwise), or explicitly process each supplied multi-star file.

LOW — confidence: likely — `tools/wt_detrend.c` lines 160–161  
Code: `} else if (argv[i][0] != '-' || strcmp(argv[i], "-") == 0) { in_path = argv[i]; }`
Failure: Passing two positional inputs silently overwrites `in_path`, so only the last file is detrended and the first is dropped. Usage specifies one input file; this should be an error.
Fix: Track whether an input was already supplied and reject a second positional argument.
