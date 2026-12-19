Gaia DR4 x Kepler KOI cross-match (public catalogues only).
1. fetch.py OUT: DR4 NSS tables in the Kepler box (1-deg RA strips; sync TAP caps at 50000 rows).
2. cones.py koi_hosts.csv OUT/cones 20: DR4 gaia_source cones around KOI hosts (40 OR'ed cones per query).
3. match_nss.py OUT: positional match of box tables to KOI hosts (needs OUT/koi_cum.csv from the NASA Exoplanet Archive cumulative table).
4. hosts.py OUT: per-host table (RUWE, RV flags, co-moving neighbours).
5. stability.py OUT: Holman & Wiegert (1999) S/P-type stability of KOI periods against DR4 binary orbits (needs OUT/nss_masses_hosts.csv).
Run Python with -I. Results are kept outside the repo.
