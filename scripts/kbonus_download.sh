# download() for KBonus background sources (sourced by scripts/star_common.sh via KR_DOWNLOAD_HOOK; see
# scripts/kbonus_star.sh). One KBonus file (~8 MB) -> per-quarter files shaped like Kepler llc files.
# env: KB_LIST (lines "pid gaia_source_id mast_path ..."), KB_FLUX psf|sap|auto, KB_MIN_PSFFRAC (0.5: quarter gate),
# KB_MIN_QUARTERS (2: fewer good quarters -> status fail kb-few-good-quarters, no stitch or search),
# KB_FULL_QUARTERS / KB_SHORT_PMAX (99 / 30: every source capped at 30 d unless it has >= KB_FULL_QUARTERS
# good quarters), KB_CACHE (converted
# quarters kept per source for the vetter; KB_CACHE=none keeps nothing).
download() {
  local list=${KB_LIST:-data/lists/kbonus_pilot.txt} path c
  # KB_SHARE=dir (perf: several runs of one source on one machine, scripts/pilot_pod_run.sh KB_VARIANTS_FILE):
  # the converted quarter files of a source are kept there by its first run and reused by the later ones
  # (flipped, scrambled, injected: those transformations happen after this step, in tools/export_tps.py), so the
  # KBonus file is downloaded and converted once per source instead of once per run. The key holds everything the
  # converted files depend on: the conversion settings, the MAST path the source's row in KB_LIST names (a run
  # with another KB_LIST may map the same id to another file) and the converter itself (tools/kbonus/kbonus_to_llc.py,
  # by content hash, so an edited converter never reuses files an older one wrote). The files reused are byte for
  # byte the ones a fresh download would give. A source skipped for too few good quarters is remembered too (no
  # second download). Keys: $KICP.<flux>_<psffrac>_<minq>_<hash of path>_<hash of converter>, 12 hex digits each.
  path=$(awk -v p="$KIC" '$1 == p { print $3; exit }' "$list")
  local sh="" key
  if [ -n "${KB_SHARE:-}" ]; then
    [ -n "$path" ] || fail kb-not-in-list
    key="${KB_FLUX:-psf}_${KB_MIN_PSFFRAC:-0.5}_${KB_MIN_QUARTERS:-2}_$(printf '%s' "$path" | sha256sum | cut -c1-12)_$(sha256sum < tools/kbonus/kbonus_to_llc.py | cut -c1-12)"
    sh="$KB_SHARE/$KICP.$key"
  fi
  if [ -n "$sh" ] && [ -f "$sh/SKIP" ]; then fail kb-few-good-quarters; fi
  if [ -n "$sh" ] && [ -f "$sh/DONE" ]; then
    cp "$sh"/*_llc.fits "$sh/MANIFEST" "$W/fits/" && cp "$sh/convert.log" "$W/convert.log" || fail share-copy
    DLREUSED=1
  else
  [ -n "$path" ] || fail kb-not-in-list
  curl -fsSL --retry 5 --retry-delay 5 --max-time 600 -o "$W/kb.fits" \
      "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/kbonus-bkg/$path" \
    || curl -fsSL --retry 3 --retry-delay 5 --max-time 600 -o "$W/kb.fits" "https://archive.stsci.edu/hlsps/kbonus-bkg/$path" \
    || fail download
  local crc=0
  python3 tools/kbonus/kbonus_to_llc.py "$W/kb.fits" "$W/fits" "$KIC" --flux "${KB_FLUX:-psf}" \
    --min-psffrac "${KB_MIN_PSFFRAC:-0.5}" --min-quarters "${KB_MIN_QUARTERS:-2}" > "$W/convert.log" 2>&1 || crc=$?
  if [ "$crc" = 3 ]; then                                                 # nothing worth searching: skipped cheaply
    rm -f "$W/kb.fits"
    [ -n "$sh" ] && mkdir -p "$sh" && touch "$sh/SKIP"
    fail kb-few-good-quarters
  fi
  [ "$crc" = 0 ] || { cat "$W/convert.log" >> "$W/export.log"; fail convert; }
  if [ -n "$sh" ]; then   # whole directory renamed into place: a reader never sees half of it; a failure only costs the reuse
    rm -rf "$sh.tmp.$$" && mkdir -p "$sh.tmp.$$" && cp "$W"/fits/*_llc.fits "$W/fits/MANIFEST" "$W/convert.log" "$sh.tmp.$$/" && touch "$sh.tmp.$$/DONE" \
      && { [ -e "$sh" ] || mv "$sh.tmp.$$" "$sh"; }
    rm -rf "$sh.tmp.$$"
  fi
  fi
  # Period cap by coverage: with < KB_FULL_QUARTERS good quarters a background source has about one season
  # per year (one quarter every ~372 d), so residuals at quarter edges repeat yearly and TPS reports them at
  # P > 100 d on almost every source (kbv2: 87 % of detections, 6 passes each). Cap at KB_SHORT_PMAX days
  # (45: >= 2 transits inside every quarter of data); near-continuous sources keep DR25's full range.
  local gq; gq=$(awk '/^good quarters/ { print $3 }' "$W/convert.log")
  # kbv4: full-coverage sources gave the same long-period excess (73 % of all detections at P > 45 d), as Kepler
  # targets do without NASA's vetoes (flipped light curves, main run: 48 % of stars any period, 1.7 % at P < 30 d);
  # a background star's long-period candidate could not be confirmed anyway. So every source is capped by
  # default (KB_FULL_QUARTERS=99); the cap also makes each fold pass 37 % faster (40 % fewer trial periods).
  # kbv5 (45-d cap): 'new' detections were flat at ~20 per 5-d bin below 30 d, then 99 / 179 / 353 in 30-35 /
  # 35-40 / 40-45 d (half-quarter roll systematics, ~46 d), 31 % repeating on >= 3 unrelated sources: cap 30 d.
  if [ -z "${KR_MAX_PERIOD:-}" ] && [ "${gq:-0}" -lt "${KB_FULL_QUARTERS:-99}" ]; then export KR_MAX_PERIOD=${KB_SHORT_PMAX:-30}; fi
  # kbv6: 85 of 365 searched sources used all 6 passes, nearly all on systematics; background multi-planet systems
  # past a third detection are negligible. KBonus default 3 passes (~29 % less GPU); KR_PASSES overrides.
  # Stage 1 (kbs2, 5,773 searched): 2,340 sources ran pass 3, which gave 5 vetted passes (4 noise, 1 known KOI)
  # and no background candidate; capping at 2 cuts total fold passes by 20 % (11,913 -> 9,573). Default 2 (cost).
  [ -n "${KR_PASSES:-}" ] || export KR_PASSES=${KB_PASSES:-2}
  KB_GOODQ=${gq:-0}
  rm -f "$W/kb.fits"
  c=${KB_CACHE:-/root/kbcache}
  if [ "$c" != none ]; then mkdir -p "$c/$KICP" && cp "$W"/fits/*_llc.fits "$W/fits/MANIFEST" "$c/$KICP/"; fi
  rm -f "$W/fits/MANIFEST"
  NFILES=$(ls "$W"/fits/*_llc.fits | wc -l); DLSRC=kbonus; [ "${DLREUSED:-0}" = 1 ] && DLSRC=kbonus-shared
}
