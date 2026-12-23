"""Draws figure.pdf and figure.png from data/*.csv. Needs numpy, scipy and matplotlib. Run it in this folder."""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import beta

BLUE, ORANGE, RED, GREY = "#2a6fbb", "#e08a1e", "#b3261e", "0.45"
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 3.2))

rows = list(csv.DictReader(open("data/nasa_comparison_145.csv")))
def xy(test):
    s = [r for r in rows if test(r["outcome"])]
    return [float(r["nasa_best_mes"]) for r in s], [float(r["rewrite_best_mes"]) for r in s], len(s)
groups = [("agree", lambda o: o == "agree", "o", BLUE, 14),
          ("differ, reason suggested", lambda o: o not in ("agree", "unexplained"), "^", ORANGE, 20),
          ("differ, no reason found", lambda o: o == "unexplained", "X", RED, 42)]
for name, test, mark, col, size in groups:
    x, y, n = xy(test)
    a.scatter(x, y, s=size, marker=mark, color=col, alpha=0.8, linewidths=0, label=f"{name} ({n})", zorder=3)
lim = (4.5, 28)
a.plot(lim, lim, color=GREY, lw=0.8)
a.axhline(7.1, color=GREY, lw=0.8, ls=":"); a.axvline(7.1, color=GREY, lw=0.8, ls=":")
a.set(xscale="log", yscale="log", xlim=lim, ylim=lim, xlabel="Strongest signal, NASA's code (MES)", ylabel="Strongest signal, this rewrite (MES)")
for ax in (a.xaxis, a.yaxis):
    ax.set_major_locator(matplotlib.ticker.FixedLocator([5, 7.1, 10, 15, 20]))
    ax.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g")); ax.set_minor_locator(matplotlib.ticker.NullLocator())
a.legend(loc="lower right", frameon=False, fontsize=7, handletextpad=0.2, labelspacing=0.25, borderaxespad=0.1)
a.set_title("(a) Same 145 stars, both codes", loc="left", fontsize=9)

inj = [r for r in csv.DictReader(open("data/injections.csv")) if r["period_days"] == "1-32" and r["strength_mes"] != "all"]
x = np.arange(len(inj)); n = np.array([int(r["injected"]) for r in inj])
for key, col, mark, name, dx in (("detected", BLUE, "o", "found by the search", -0.08),
                                 ("detected_and_passed_checks", ORANGE, "^", "found and passed the checks", 0.08)):
    k = np.array([int(r[key]) for r in inj]); p = k / n
    lo = np.where(k > 0, beta.ppf(0.025, np.maximum(k, 1), n - k + 1), 0)
    hi = np.where(k < n, beta.ppf(0.975, k + 1, np.maximum(n - k, 1)), 1)
    b.errorbar(x + dx, 100 * p, yerr=100 * np.array([p - lo, hi - p]), color=col, marker=mark, ms=4, lw=1, capsize=2, label=name)
b.set_xticks(x); b.set_xticklabels([r["strength_mes"].replace("-", "\u2013").replace(">=", "\u2265 ") for r in inj], rotation=40, ha="right")
b.set(ylim=(-2, 104), xlabel="Strength of the injected signal (MES)", ylabel="Share of injected planets (%)")
b.legend(loc=(0.33, 0.04), frameon=False, fontsize=7)
b.set_title("(b) 3,935 injected planets", loc="left", fontsize=9)
fig.tight_layout()
fig.savefig("figure.pdf"); fig.savefig("figure.png", dpi=200)
