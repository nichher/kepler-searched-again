#!/bin/bash
# Runs on a pod, called by scripts/collect.sh: packs every result file of /root/out/stars that is in
# no earlier batch into a new batch /root/out/batches/bNNNN.tgz (with the failure logs of those
# stars), listed in bNNNN.lst. Batches never change once written; the .lst is written last, so a
# batch without its .lst is redone on the next call. Prints "batch size sha256" for every batch.
set -o pipefail
cd "${POD_OUT:-/root/out}" 2>/dev/null || exit 3
mkdir -p batches
ls stars | sort > /tmp/pb_all.lst
cat batches/*.lst 2>/dev/null | sort > /tmp/pb_old.lst
comm -23 /tmp/pb_all.lst /tmp/pb_old.lst > /tmp/pb_new.lst
n=$(ls batches/*.lst 2>/dev/null | wc -l); b=$(printf 'b%04d' "$n")
if [ -s /tmp/pb_new.lst ]; then
  { sed 's,^,stars/,' /tmp/pb_new.lst
    sed 's,\.txt$,,' /tmp/pb_new.lst | while read -r k; do
      for f in fail/$k.log fail/$k.search.err fail/$k.convert.log fail/$k.anom.err anom/$k.json single/$k.txt; do [ -f "$f" ] && echo "$f"; done
      # big run (scripts/bigrun_star.sh) / combined pass (scripts/combined_star.sh, + equivalence dumps): every pass's result and failure logs (written before the summary in stars/)
      for d in p_*; do [ -d "$d" ] || continue
        for f in "$d/stars/$k.txt" "$d/fail/$k.log" "$d/fail/$k.search.err" "$d/dumps/$k.dump" "$d/dumps/$k.x.dump"; do [ -f "$f" ] && echo "$f"; done; done; done; } > /tmp/pb_files.lst
  tar czf "batches/$b.tgz.tmp" -T /tmp/pb_files.lst && mv -f "batches/$b.tgz.tmp" "batches/$b.tgz" \
    && cp /tmp/pb_new.lst "batches/$b.lst.tmp" && mv -f "batches/$b.lst.tmp" "batches/$b.lst" || exit 4
fi
for f in batches/*.lst; do
  [ -e "$f" ] || continue
  t=${f%.lst}.tgz; echo "$(basename "$t" .tgz) $(stat -c %s "$t") $(sha256sum < "$t" | cut -c1-64) $(wc -l < "$f")"
done
