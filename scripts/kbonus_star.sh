#!/bin/bash
# One KBonus background source through the unchanged v2 search (scripts/search_star.sh), with
# scripts/kbonus_download.sh as its download step. Stretch goal: docs/background_stars.md.
# Usage: scripts/kbonus_star.sh PID OUTDIR   env: KB_LIST, KB_FLUX, KB_CACHE, plus search_star.sh's.
export KR_DOWNLOAD_HOOK="$(cd "$(dirname "$0")" && pwd)/kbonus_download.sh"
exec bash "$(dirname "$0")/search_star.sh" "$@"
