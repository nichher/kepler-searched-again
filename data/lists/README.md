# Star lists
Drawn from the 200,038 KIC IDs of the NASA Exoplanet Archive DR25 stellar table (keplerstellar,
st_delivname = q1_q17_dr25_stellar; branch `data`, data/dr25_stellar_kepid.csv) by
`random.Random(20261213).shuffle(sorted(ids))`:
- stage2.txt: the 10 stage-1 known-planet hosts + the first 100 shuffled IDs (check mode run)
- pilot10k.txt: shuffled IDs 101..10100 (stage 4 pilot)
- s20k.txt: shuffled IDs 10101..30100; s20k_shards789.txt: its lines with (line-1) mod 10 in 7..9 (relaunch)
- main01.txt .. main09.txt: shuffled IDs 30101..200038 in blocks of 20,000 (main01 = 30101..50100, ..., main09 = 190101..200038, 9,938 IDs): the rest of the full run, in frozen order
