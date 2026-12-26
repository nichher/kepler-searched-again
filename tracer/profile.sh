#!/usr/bin/env bash
# profile.sh PROGRAM SEEDNUMBER GENERATIONS
set -uo pipefail; n=$1; i=$2; g=$3; s=${4:-}; mkdir -p out/p
P=$(find /usr/lib/linux* /usr/lib -name perf \( -type f -o -type l \) 2>/dev/null | grep -v bash | head -1); echo "perf: $P"; export LD_LIBRARY_PATH="$PWD/tools/$n" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
S=$(python3 -c "import json;print(*json.load(open('d/seeds.json'))[$i])"); echo "{\"mode\":\"seed\",\"normal_grid_path\":\"$PWD/d/g\",\"generations\":$g,\"thread_limit\":1,\"voxelsize\":$UM,\"cache_size\":1000000000,\"min_area_cm\":0${s:+,\"local_solver\":\"$s\"}}" > p.json
c="tools/$n/vc_grow_seg_from_seed -v d/v.zarr -t out/p -p p.json --rng-seed 1 --seed $S"
"$P" stat -d -- $c > out/log 2> out/stat.txt; cat out/stat.txt
"$P" record -e cpu-clock -F 500 -o f.perf -- $c > /dev/null 2>&1; "$P" report -i f.perf --no-children --stdio --percent-limit 0.25 2>/dev/null | grep -v '^#' | grep -v '^$' | cut -c1-230 > out/flat.txt; head -70 out/flat.txt
"$P" report -i f.perf --no-children --stdio --sort dso 2>/dev/null | grep -v '^#' | grep -v '^$' > out/dso.txt; cat out/dso.txt
"$P" record -e cpu-clock -F 60 --call-graph dwarf,24000 -o g.perf -- $c > /dev/null 2>&1; "$P" report -i g.perf --children --stdio -g none --percent-limit 1 2>/dev/null | grep -v '^#' | grep -v '^$' | cut -c1-230 > out/tree.txt; head -90 out/tree.txt
for s in $(awk '{print $NF}' /dev/null); do :; done
"$P" annotate -i f.perf --stdio -l 2>/dev/null | grep -E '^ +[0-9]+\.[0-9]+ ' | sort -rn | head -150 | cut -c1-200 > out/lines.txt; head -60 out/lines.txt; rm -rf out/p
