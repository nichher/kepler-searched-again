# download() for scripts/bigrun_star.sh passes (sourced by scripts/star_common.sh via KR_DOWNLOAD_HOOK): the KBonus
# source was fetched and converted once into $BR_CACHE/<pid09>/ (same converter and gates as
# scripts/kbonus_download.sh); every pass copies those quarter files instead of downloading again.
# The period cap and pass count follow scripts/kbonus_download.sh exactly (KB_FULL_QUARTERS, KB_SHORT_PMAX,
# KB_PASSES), so a pass here searches what kbonus_star.sh would.
download() {
  local c=${BR_CACHE:-/root/brcache}/$KICP gq
  [ -s "$c/MANIFEST" ] || fail bigrun-cache-missing
  cp "$c"/*_llc.fits "$W/fits/" || fail bigrun-cache-copy
  gq=$(cat "$c/GOODQ" 2>/dev/null)
  if [ -z "${KR_MAX_PERIOD:-}" ] && [ "${gq:-0}" -lt "${KB_FULL_QUARTERS:-99}" ]; then export KR_MAX_PERIOD=${KB_SHORT_PMAX:-30}; fi
  [ -n "${KR_PASSES:-}" ] || export KR_PASSES=${KB_PASSES:-2}
  KB_GOODQ=${gq:-0}
  NFILES=$(ls "$W"/fits/*_llc.fits | wc -l); DLSRC=bigrun-cache
}
