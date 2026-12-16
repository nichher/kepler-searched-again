# download() for KBonus background sources (sourced by scripts/star_common.sh via KR_DOWNLOAD_HOOK; see
# scripts/kbonus_star.sh). One KBonus file (~8 MB) -> per-quarter files shaped like Kepler llc files.
# env: KB_LIST (lines "pid gaia_source_id mast_path ..."), KB_FLUX psf|sap|auto, KB_MIN_PSFFRAC (0.5: quarter gate),
# KB_MIN_QUARTERS (2: fewer good quarters -> status fail kb-few-good-quarters, no stitch or search),
# KB_FULL_QUARTERS / KB_SHORT_PMAX (99 / 45: every source capped at 45 d unless it has >= KB_FULL_QUARTERS
# good quarters), KB_CACHE (converted
# quarters kept per source for the vetter; KB_CACHE=none keeps nothing).
download() {
  local list=${KB_LIST:-data/lists/kbonus_pilot.txt} path c
  path=$(awk -v p="$KIC" '$1 == p { print $3; exit }' "$list")
  [ -n "$path" ] || fail kb-not-in-list
  curl -fsSL --retry 5 --retry-delay 5 --max-time 600 -o "$W/kb.fits" \
      "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/kbonus-bkg/$path" \
    || curl -fsSL --retry 3 --retry-delay 5 --max-time 600 -o "$W/kb.fits" "https://archive.stsci.edu/hlsps/kbonus-bkg/$path" \
    || fail download
  local crc=0
  python3 tools/kbonus/kbonus_to_llc.py "$W/kb.fits" "$W/fits" "$KIC" --flux "${KB_FLUX:-psf}" \
    --min-psffrac "${KB_MIN_PSFFRAC:-0.5}" --min-quarters "${KB_MIN_QUARTERS:-2}" > "$W/convert.log" 2>&1 || crc=$?
  [ "$crc" = 3 ] && { rm -f "$W/kb.fits"; fail kb-few-good-quarters; }   # nothing worth searching: skipped cheaply
  [ "$crc" = 0 ] || { cat "$W/convert.log" >> "$W/export.log"; fail convert; }
  # Period cap by coverage: with < KB_FULL_QUARTERS good quarters a background source has about one season
  # per year (one quarter every ~372 d), so residuals at quarter edges repeat yearly and TPS reports them at
  # P > 100 d on almost every source (kbv2: 87 % of detections, 6 passes each). Cap at KB_SHORT_PMAX days
  # (45: >= 2 transits inside every quarter of data); near-continuous sources keep DR25's full range.
  local gq; gq=$(awk '/^good quarters/ { print $3 }' "$W/convert.log")
  # kbv4: full-coverage sources gave the same long-period excess (73 % of all detections at P > 45 d), as Kepler
  # targets do without NASA's vetoes (flipped light curves, main run: 48 % of stars any period, 1.7 % at P < 30 d);
  # a background star's long-period candidate could not be confirmed anyway. So every source is capped by
  # default (KB_FULL_QUARTERS=99); the cap also makes each fold pass 37 % faster (40 % fewer trial periods).
  if [ -z "${KR_MAX_PERIOD:-}" ] && [ "${gq:-0}" -lt "${KB_FULL_QUARTERS:-99}" ]; then export KR_MAX_PERIOD=${KB_SHORT_PMAX:-45}; fi
  KB_GOODQ=${gq:-0}
  rm -f "$W/kb.fits"
  c=${KB_CACHE:-/root/kbcache}
  if [ "$c" != none ]; then mkdir -p "$c/$KICP" && cp "$W"/fits/*_llc.fits "$W/fits/MANIFEST" "$c/$KICP/"; fi
  rm -f "$W/fits/MANIFEST"
  NFILES=$(ls "$W"/fits/*_llc.fits | wc -l); DLSRC=kbonus
}
