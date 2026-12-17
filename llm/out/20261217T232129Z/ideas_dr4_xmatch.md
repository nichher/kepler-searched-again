**Real bugs**

1. **Lines 143 and 183 — wrong `nss_two_body_orbit` column name.**  
   `gaiadr4.nss_two_body_orbit` exposes `nss_solution_type`, not `solution_type` (the candidate table has `solution_type`). Once any matched `source_id` exists, the chunk query fails; `tap()` retries three times and the script aborts without writing output.  
   **Fix:** select `nss_solution_type AS solution_type`, or change line 183 to `o.get("nss_solution_type", "")`.

2. **Lines 45 and 51 — TAP error text can leak per-star data to stderr.**  
   Normal logging is counts-only, but on failure the final `RuntimeError` embeds `last`, which for a VOTABLE error contains `text[:300]`. A TAP error response may echo the SQL/`IN(...)` fragment, including chunked `source_id`s, so an uncaught traceback can print per-star identifiers.  
   **Fix:** do not include TAP response bodies or query text in the final exception/stderr message; raise a generic error such as `"TAP query failed after 3 tries"` (keep/redact details internally if needed).

**Not current bugs / notes**

- **RA wrap:** `BOX` is RA 279–302.5, so no wrap occurs. If reused near RA 0/360, both `box_where()` (`BETWEEN`) and `Grid.nearest()` (`r_ra - ra`, unwrapped cell indices) would miss cross-boundary matches. Use a split RA predicate and wrapped RA differences/modulo cell indices.
- **Grid indexing:** Current coordinates are positive, so `int()` truncation is floor here; near-boundary float assignment still cannot miss because the scan is widened by `+1`. For general negative coordinates, use `math.floor(x / cell)`.
- **Period alias:** `P * f / kp` with `f in (0.5, 1, 2)` correctly tests both `kp = P/2` and `kp = 2P`; no direction bug.
- **CSV/VOTABLE/uppercase:** The leading-`<` VOTABLE check and lower-casing of headers are correct.
- **Chunking/duplicates:** `ids` is de-duplicated; one row per matched candidate/KIC/orbit is produced.
