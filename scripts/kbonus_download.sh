# download() for KBonus background sources (sourced by scripts/star_common.sh via KR_DOWNLOAD_HOOK; see
# scripts/kbonus_star.sh). One KBonus file (~8 MB) -> per-quarter files shaped like Kepler llc files.
# env: KB_LIST (lines "pid gaia_source_id mast_path ..."), KB_FLUX psf|sap|auto, KB_CACHE (converted
# quarters kept per source for the vetter; KB_CACHE=none keeps nothing).
download() {
  local list=${KB_LIST:-data/lists/kbonus_pilot.txt} path c
  path=$(awk -v p="$KIC" '$1 == p { print $3; exit }' "$list")
  [ -n "$path" ] || fail kb-not-in-list
  curl -fsSL --retry 5 --retry-delay 5 --max-time 600 -o "$W/kb.fits" \
      "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/kbonus-bkg/$path" \
    || curl -fsSL --retry 3 --retry-delay 5 --max-time 600 -o "$W/kb.fits" "https://archive.stsci.edu/hlsps/kbonus-bkg/$path" \
    || fail download
  python3 tools/kbonus/kbonus_to_llc.py "$W/kb.fits" "$W/fits" "$KIC" --flux "${KB_FLUX:-psf}" > "$W/convert.log" 2>&1 \
    || { cat "$W/convert.log" >> "$W/export.log"; fail convert; }
  rm -f "$W/kb.fits"
  c=${KB_CACHE:-/root/kbcache}
  if [ "$c" != none ]; then mkdir -p "$c/$KICP" && cp "$W"/fits/*_llc.fits "$W/fits/MANIFEST" "$c/$KICP/"; fi
  rm -f "$W/fits/MANIFEST"
  NFILES=$(ls "$W"/fits/*_llc.fits | wc -l); DLSRC=kbonus
}
