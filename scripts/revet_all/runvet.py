"""vet_periodic.py without its per-row PNG plots (metrics identical; plotting is most of the time on a hosted runner)."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
import vet_periodic as vp
vp.plot = lambda *a, **k: None
sys.argv[0] = 'vet_periodic.py'
vp.main()
