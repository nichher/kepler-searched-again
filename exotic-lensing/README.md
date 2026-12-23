# Looking for wormholes and negative masses in Kepler and TESS: a pilot that found nothing

*22-23 December 2026. Not peer reviewed. Planned, run and written with the help of an AI (Claude). Corrections are welcome.*

**In short**
- We tested a search for one-time brightness changes that a wormhole or an object of negative mass would cause by bending a star's light.
- We searched 1,933 light curves (about half Kepler, half TESS). **Nothing held up.**
- **This rules out nothing.** The sample was far too small. It could only have excluded wormholes at least 10,000 times more common than stars. It was a test of the method.
- **We were not first.** The MOA group in Japan searched its own data for wormholes and found none (2013). We first missed this.

## What such an event would look like

![Shapes](templates.png)

A wormhole of the simplest kind (an Ellis wormhole) makes the star brighter, with a shallow dip of about 4% on each side. A negative mass makes a dark gap between two bright spikes. A large star blurs both shapes until they look ordinary.

These objects are speculative. Nobody has ever seen one. This does not test any particular person's theory.

## Result

| | |
|---|---|
| Light curves asked for | 2,000, chosen at random |
| With usable data | 1,933 |
| Passed the automatic cuts | 2, both Kepler, both rejected |
| Planted wormhole events recognised | 41% |
| Planted negative-mass events recognised | 46% |
| False alarms in control searches | 1 in about 3,200 |
| Planted transits mistaken for one | 0 of 1,887 |
| Planted flares mistaken for one | 0 of 979 |
| Planted ordinary microlensing mistaken for one | 4 of 513 |

![Efficiency and controls](pilot.png)

**The two that passed.** KIC 7748177 (quarter 3, 3.4 days long) and KIC 4073450 (quarter 4, 1.2 days). Both look convincing in the light curves that NASA has already corrected. In the raw data the special shape loses its advantage. We think both are slow noise.

**One more trap.** A strong bump on TIC 422526328 (sector 70) looked more like a wormhole than like ordinary microlensing, although it stayed below our threshold. It is asteroid (1109) Tata passing 16 arcseconds from the star. Asteroids would be a serious problem for a larger TESS search.

## How far would a bigger search reach?

The largest number of wormholes per cubic parsec that could hide from each search (95% limits, 220 km/s). Near the Sun there are about 0.15 stars per cubic parsec, so a useful search has to get below that.

| Wormhole throat | This pilot | All Kepler | All TESS (QLP light curves) | MOA 2013, read from a small figure |
|---|---|---|---|---|
| 100 km | 8,400 | 46 | 7.5 | about 2 |
| 1,000 km | 2,200 | 12 | 16 | about 0.04 |
| 10,000 km | 4,500 | 24 | not reached | about 0.0015 |

Even all of Kepler or TESS would not reach the density of stars. A full TESS search would also leave about 30,000 false candidates. **So we stopped here.**

**Source of the MOA limit:** a master's thesis (Tsurumi, Nagoya University, 2013) and the final report of KAKENHI project 23654082 (F. Abe, 2014). The report calls the limit for planet-size throats preliminary. We found no journal version. We could read the limits only from a small figure, so they are good to a factor of about 2.

**Negative masses.** We found no published limit from star lensing in our Galaxy. Please tell us if there is one. MOA's public data (2006-2014) could reach below 1% of the local dark-matter density for some masses, by our estimate. The open question is the false-alarm rate in 2.4 million light curves. We looked at 65 of these curves for a rough estimate and went no further: the archive restricts automated use, so we would ask first.

## What we plan next

We will add both shapes to our small search of the Roman telescope's first bulge season in 2027, because it costs almost nothing extra. We can afford only 2 of the survey's 108 detector fields for one season. That is too little to set a useful limit. It is only a look for something odd.

## Method

- Shapes: wormhole from [Abe 2010](https://arxiv.org/abs/1009.6084), negative mass from [Safonova et al. 2001](https://arxiv.org/abs/gr-qc/0105070), and ordinary microlensing for comparison. All include the size of the star, its darker edge and the exposure time.
- The shapes agree with a separate ray-tracing program to 0.02%.
- The [plan](plan_before_the_run.md) was fixed before we searched any star in the sample (SHA-256 `4971cec95820c9fae525bb2287711e3771e4158ab4925551a6f4017fb10db72a`).
- We never smoothed the light curves first. Smoothing can carve false dips beside a real one: it did so in 9 of 75 test transits.
- Controls: the same light curves turned upside down, and cut into 3-hour blocks and shuffled.
- The program scores how much better the exotic shape fits than the best ordinary one (dips, bumps, flares, steps, waves, microlensing).

## Limits of this work

- The plan assumes lone lenses, spread evenly, all at one speed.
- It covers events from 2.5 hours to 6 days (Kepler) or 1.5 days (TESS).
- The controls miss one-way effects such as asteroids and stray light.
- We tested how NASA's correction changes long events on only 77 stars. It made events longer than a day harder to recognise, so the Kepler numbers for them are too optimistic.

## Code

[src](src) holds the research scripts as we used them, with file paths made relative. They are not a polished tool. Build the C parts first, from this folder:

```
for f in lensc engine engine2 fitc; do gcc -O3 -march=native -fPIC -shared -o src/$f.so src/$f.c -lm; done
python3 src/check_lens.py
```
