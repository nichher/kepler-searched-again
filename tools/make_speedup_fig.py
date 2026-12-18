#!/usr/bin/env python3
"""Regenerate docs/speedup.png (per-step time panel + cost panel).

Cost panel numbers are those of the README table for all of DR25 (200,038 stars):
  NASA's code, unmodified Octave: > 6 CPU-h/star (10 stars, none finished in 6 h)
      -> > 1.2 million CPU-h -> > ~$36,000 at $0.03/vCPU-h  (lower bound)
  NASA's code with the fast median filter (KR_FAST_MEX=1): 167-5,489 s/star on 20 stars
      -> ~$280-9,150 (range)
  This work: ~$170 (README estimate; pilot rate ~$64)
Usage: python3 tools/make_speedup_fig.py [out.png]
"""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

out = sys.argv[1] if len(sys.argv) > 1 else "docs/speedup.png"
GREY, BLUE = "#9aa5b1", "#2070e8"
plt.rcParams.update({"font.size": 11})
fig, (a, b) = plt.subplots(1, 2, figsize=(15.6, 6.76), dpi=100)

# Left: time per step, Kepler-7, one core (unchanged data)
steps = [("Gap filling", 160, 7, "23x"), ("Quarter stitching", 186, 9, "21x"),
         ("Whitening\n(14 durations)", 279, 2.7, "103x"), ("Transit fold\n(all periods)", 18000, 9, "2,000x")]
h = 0.38
for i, (name, nasa, us, x) in enumerate(steps[::-1]):
    y = i
    a.barh(y + h / 2, us, h, color=BLUE)
    a.barh(y - h / 2, nasa, h, color=GREY)
    a.text(us * 1.15, y + h / 2, f"{us:g} s   {x} faster", color=BLUE, va="center")
    lab = f"{nasa:,} s" + (" (extrapolated)" if nasa == 18000 else "")
    a.text(nasa * 1.15, y - h / 2, lab, va="center")
a.set_yticks(range(4)); a.set_yticklabels([s[0] for s in steps[::-1]])
a.set_xscale("log"); a.set_xlim(1, 1e6)
a.set_xlabel("seconds per star (log scale)")
a.set_title("Time per step, one star (Kepler-7)")
a.legend(handles=[Patch(color=GREY, label="NASA's code (Octave, 1 CPU core)"),
                  Patch(color=BLUE, label="This rewrite (C port, GPU fold)")],
         loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, frameon=False)

# Right: cost for all of DR25 (200,038 stars)
bottom = 1
b.bar(0, 36000 - bottom, bottom=bottom, color=GREY, alpha=0.35, hatch="//", edgecolor=GREY)
b.bar(0, 36000, color="none")
b.annotate("", xy=(0, 2.2e5), xytext=(0, 3.6e4), arrowprops=dict(arrowstyle="-|>", color="#5b6672", lw=2))
b.plot([-0.4, 0.4], [36000, 36000], color="#5b6672", lw=3)
b.text(0, 2.8e5, "> \\$36,000\n(lower bound)", ha="center", va="bottom")
b.bar(1, 9150 - 280, bottom=280, color=GREY)
b.text(1, 9150 * 1.15, "\\$280 - \\$9,150\n(range)", ha="center", va="bottom")
b.bar(2, 170 - bottom, bottom=bottom, color=BLUE)
b.text(2, 170 * 1.15, "~\\$170\n(pilot rate ~\\$64)", ha="center", va="bottom", color=BLUE)
b.set_yscale("log"); b.set_ylim(1, 2e6)
b.set_xticks(range(3))
b.set_xticklabels(["NASA's code,\nunmodified Octave", "NASA's code with\nfast median filter", "This work\n(rented GPU pods)"])
b.set_xlim(-0.6, 2.6)
b.set_ylabel("compute cost, US$ (log scale)")
b.set_title("Cost of one full search of DR25 (200,038 stars)")
b.text(0.5, -0.24, "NASA's code did not finish on any of 10 stars in 6 h: its cost is bounded below, not measured.",
       transform=b.transAxes, ha="center", fontsize=9)
fig.tight_layout()
fig.savefig(out)
