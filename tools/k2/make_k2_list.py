#!/usr/bin/env python3
"""K2 search job list from an S3 key listing (k2_s3_keys.tsv: "key<TAB>size" lines of
s3://stpubdata/k2/public/lightcurves/). One job per EPIC star and campaign: "EPIC CAMPAIGN key [key]";
the two halves of campaign 11 (c111, c112) are one job, as are c101/c102 of campaign 10 where both exist.
Custom apertures (IDs below 201000000: moving objects, clusters, super-stamps) are left out.
Usage: make_k2_list.py k2_s3_keys.tsv > k2_jobs.txt"""
import re
import sys
from collections import defaultdict

jobs = defaultdict(list)
for line in open(sys.argv[1]):
    key = line.split("\t")[0]
    m = re.search(r"/ktwo(\d{9})-c(\d+)_llc\.fits$", key)
    if not m:
        continue
    epic, c = int(m.group(1)), int(m.group(2))
    if epic < 201000000:
        continue
    camp = c // 10 if c >= 100 else c          # c111, c112 -> 11; c102 -> 10
    jobs[(epic, camp)].append(key)
for (epic, camp), keys in sorted(jobs.items(), key=lambda kv: (kv[0][1], kv[0][0])):
    print(epic, camp, *sorted(keys))
