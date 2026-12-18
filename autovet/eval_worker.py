"""Evaluate a candidate vet_periodic.py on cached splits, in its own process with a clean environment (the loop starts it
with no secrets in the environment). Usage: python3 -I eval_worker.py CAND.py dev,val [--data-dir DIR]. JSON on stdout."""
import importlib.util, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.append(os.path.join(HERE, '..', 'tools', 'analysis'))
import evaluator as ev

def main():
    cand, splits = sys.argv[1], sys.argv[2].split(',')
    dd = sys.argv[sys.argv.index('--data-dir') + 1] if '--data-dir' in sys.argv else None
    lines = int(sys.argv[sys.argv.index('--lines') + 1]) if '--lines' in sys.argv else 0
    sys.path.insert(0, os.path.dirname(os.path.abspath(cand)))
    spec = importlib.util.spec_from_file_location('vp_cand', cand); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    out = {}
    for sp in splits:
        rows = ev.load(sp, dd)
        out[sp] = ev.score(m.verdict, rows, lines_changed=lines, inj_rows=ev.load_inj(sp, dd))
    json.dump(out, sys.stdout)

if __name__ == '__main__':
    main()
