#!/bin/bash
# Strict KEY=VALUE reader for the *.conf files (data, never sourced/executed).
# usage: . scripts/oracle/conf.sh; read_conf FILE KEY1 KEY2 ...   -> sets (and exports) each allowed KEY
# Accepted line: blank | # comment | [export ]KEY=VALUE [# comment]
#   VALUE = "double quoted" (no $ ` \ ") | 'single quoted' | bare token [A-Za-z0-9_./:@+,=-]*
# Any other line, a KEY not in the allow-list, or a repeated KEY is an error (returns 1 after printing all problems).
read_conf() {
  local f=$1; shift
  local -A seen=()
  local line k v n=0 bad=0 allowed=" $* "
  local re='^[[:space:]]*(export[[:space:]]+)?([A-Z][A-Z0-9_]*)=("([^"$`\\]*)"|'"'"'([^'"'"']*)'"'"'|([A-Za-z0-9_./:@+,=-]*))[[:space:]]*(#.*)?$'
  [ -f "$f" ] || { echo "::error::conf file $f not found"; return 1; }
  while IFS= read -r line || [ -n "$line" ]; do
    n=$((n + 1))
    [[ $line =~ ^[[:space:]]*(#.*)?$ ]] && continue
    if [[ $line =~ $re ]]; then
      k=${BASH_REMATCH[2]}
      v=${BASH_REMATCH[4]}${BASH_REMATCH[5]}${BASH_REMATCH[6]}
      if [[ $allowed != *" $k "* ]]; then echo "::error::$f:$n: key $k is not allowed (allowed:$allowed)"; bad=1; continue; fi
      if [[ -n ${seen[$k]:-} ]]; then echo "::error::$f:$n: key $k set twice"; bad=1; continue; fi
      seen[$k]=1
      printf -v "$k" '%s' "$v"; export "${k?}"
    else
      echo "::error::$f:$n: not a KEY=VALUE line (conf files are parsed, not executed)"; bad=1
    fi
  done < "$f"
  return $bad
}
