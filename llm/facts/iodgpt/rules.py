"""Which rules turn raw frames into spectra and velocities.

  v3.0    (default) the frozen extraction, template, fit and error rules, with a safe choice of what goes into them (list A).
  frozen  exactly the rules frozen on 2026-12-22 before the test on stars never used in development. The held-out scores belong to these.
  next    v3.0 plus corrections found after the freeze (list B). They can change velocities and have not been scored on held-out stars.

A. What `v3.0` does differently from `frozen` (measured effects: docs/defaults.md):
  1. exposures: only those within 60 arcsec (frozen: 108) whose target name is not another star (archive.classify); this holds for the template too
  2. exposure length: where the card EXPTIME contradicts the start and end stamps, ELAPTIME is used (frozen: EXPTIME always)
  3. pixel flat: the night's own, else the nearest night in time (frozen: any stored flat within 120 days, so the result depended on the cache)
B. What `next` does besides:
  1. an exposure-meter reading more than 30% of the exposure away from its middle is not believed; an end stamp up to a minute late is accepted if EXPTIME and ELAPTIME agree (15 s for one of them alone); a frame whose length is still unknown is refused
  2. an order out of place or without its iodine lines is not used; a frame whose wavelength scale rests on fewer than 20 parts of the spectrum is refused
  3. a night or exposure whose pieces of spectrum contradict each other gives no velocity
  4. template: hot stars through the same slit only; narrow slits first; the first exposure night with an instrument profile under 4 px
  5. overscan: the first column is used too (below 0.001 m/s)
  6. blank pixels (a cosmic ray that overflowed) no longer stop the search for the orders; template exposures whose orders are tilted by up to 5 pixels against the hot star are used
  7. a star that has moved by more than 5 km/s is looked for over +-250 km/s (iodc/shift.py) and fitted there; no velocity if its lines are not where the fit ends
Without `next` the checks behind B still run, but only raise a flag (check_...). REVISION goes up when list B changes: nights extracted by an earlier build are then not mixed with new ones."""
import os

NAMES = ('v3.0', 'frozen', 'next')
REVISION = 1      # of list B


def use(name):
    if name not in NAMES: raise ValueError(f"--science must be one of {', '.join(NAMES)}")
    os.environ['IODC_SCIENCE'] = name      # the environment, so that the jobs follow


def name():
    n = os.environ.get('IODC_SCIENCE', NAMES[0])
    if n not in NAMES: raise ValueError(f"IODC_SCIENCE must be one of {', '.join(NAMES)}")
    return n


def frozen():
    """Frozen extraction, template, fit and error rules (v3.0 and frozen): none of list B."""
    return name() != 'next'


def safe():
    """List A applies (v3.0 and next)."""
    return name() != 'frozen'
