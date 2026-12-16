# Proposed first screen for README.md

To go in place of the current opening (from the title down to "## Executive summary"), keeping
everything below it. Images are in docs/media/ on this branch. Wording rule: "signal of interest"
until the survey-wide checks pass; never "planet" or "discovery".

---8<---

# Kepler, searched again

**NASA's Kepler planet search (TPS, the code behind DR25), rebuilt for cheap rented GPUs, checked
against NASA's own code, and rerun on Kepler's ~200,000 target stars to look for what the original
search was not built to find.**

[Results page](https://nichher.github.io/kepler-tps-rewrite/) ·
[30-second video](https://nichher.github.io/kepler-tps-rewrite/#story) ·
[Signals and evidence](candidates/README.md) ·
[Rules fixed before results](FREEZE.md) ·
[Reproduce the top signal](https://nichher.github.io/kepler-tps-rewrite/#reproduce)

![KIC 7287677: NASA candidate K04815.01 at 18.37 days and a new 24.25-day signal of interest on the same star](docs/media/hero.png)

> **Status (16 Dec 2026):** two leading signals of interest that are in no NASA list: a 24.25-day,
> about Earth-sized signal beside NASA candidate K04815.01 on KIC 7287677, and a single 15-hour
> transit on KIC 10284655 (NASA's search needs three transits). **Neither is a confirmed planet or a
> planet candidate yet:** the survey-wide false-alarm test is still running. Criticism welcome:
> [open an issue](https://github.com/nichher/kepler-tps-rewrite/issues).

| | |
|---|---|
| **~350x cheaper** | ~$170 for all of DR25 on rented GPUs, against ~$60,000 for NASA's code on rented CPUs (estimate below) |
| **161 of 162** | confirmed planets recovered on the 8,803-star pilot, judged by rules written before any result |
| **Bit-identical** | gap filling matches NASA's code bit for bit; noise whitening to 1 part in 10^12 |
| **11 bugs** | found in NASA's released search code, each with a test (table below) |

---8<---
