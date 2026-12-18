#!/usr/bin/env python3
"""Account for every star of one cbp shard. Exit 0 only when the shard is complete.

usage: cbp_account.py --expected KICS.txt --fetch LOG [--fetch LOG2 ...] --status ev_status.txt --events ev.csv
                      [--inj-status ev_inj_status.txt --inj-events ev_inj.csv] --out accounting.txt

A star counts as searched only when it was fetched OK (the LAST fetch log line for it says ok), it has exactly one
status line in each required status file, and that status is not 'no-lc'. Fetch errors are listed separately and are
missing, never searched. Per-star event-row counts in the CSV must equal the status line's event count (catches a
truncated CSV). With injections, every star whose injection status is ok must have >= 1 'inj' row.
"""
import argparse, csv, sys
from collections import Counter


def read_status(path):
    """-> {kic: (status_text, n_events)}, duplicate kics, malformed lines"""
    d, dup, bad = {}, [], []
    try:
        lines = open(path).read().splitlines()
    except OSError:
        return d, dup, ['unreadable ' + path]
    for ln in lines:
        p = ln.split()
        if len(p) < 3 or not p[0].isdigit() or not p[-1].isdigit():
            bad.append(ln[:80])
            continue
        k = int(p[0])
        if k in d:
            dup.append(k)
        d[k] = (' '.join(p[1:-1]), int(p[-1]))
    return d, dup, bad


def read_events(path):
    cnt, inj = Counter(), Counter()
    try:
        with open(path, newline='') as f:
            r = csv.DictReader(f)
            if not r.fieldnames or 'kic' not in r.fieldnames or 'kind' not in r.fieldnames:
                return None, None
            for row in r:
                k = int(row['kic'])
                cnt[k] += 1
                if row['kind'] == 'inj':
                    inj[k] += 1
    except (OSError, ValueError):
        return None, None
    return cnt, inj


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--expected', required=True)
    ap.add_argument('--fetch', action='append', required=True)
    ap.add_argument('--status', required=True)
    ap.add_argument('--events', required=True)
    ap.add_argument('--inj-status')
    ap.add_argument('--inj-events')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    exp_list = [int(x) for x in open(a.expected).read().split()]
    exp = set(exp_list)
    problems = []
    if not exp_list:
        problems.append('expected star list is empty')
    if len(exp) != len(exp_list):
        problems.append(f'expected list has {len(exp_list) - len(exp)} duplicate kics')
    # fetch: last line per kic wins (a retry log comes later)
    last = {}
    for lg in a.fetch:
        try:
            for ln in open(lg).read().splitlines():
                p = ln.split()
                if len(p) >= 2 and p[0].isdigit():
                    last[int(p[0])] = p[1]
        except OSError:
            problems.append('unreadable fetch log ' + lg)
    fetch_err = sorted(k for k in exp if last.get(k) != 'ok')

    def check(label, st_path, ev_path, need_inj):
        st, dup, bad = read_status(st_path)
        cnt, inj = read_events(ev_path)
        if cnt is None:
            problems.append(f'{label}: events csv missing or without kic/kind header')
            cnt, inj = Counter(), Counter()
        if bad:
            problems.append(f'{label}: {len(bad)} malformed status lines (first: {bad[0]!r})')
        if dup:
            problems.append(f'{label}: {len(dup)} duplicate status lines')
        extra = sorted(set(st) - exp)
        if extra:
            problems.append(f'{label}: {len(extra)} status lines for stars not in this shard')
        searched = {k for k in exp if k in st and not st[k][0].startswith('no-lc') and k not in fetch_err}
        for k in sorted(searched):
            if cnt.get(k, 0) != st[k][1]:
                problems.append(f'{label}: kic {k} status says {st[k][1]} events, csv has {cnt.get(k, 0)}')
                searched.discard(k)
            elif need_inj and st[k][0].startswith('ok') and inj.get(k, 0) < 1:
                problems.append(f'{label}: kic {k} ok but no injected events in csv')
                searched.discard(k)
        stray = sorted(set(cnt) - exp)
        if stray:
            problems.append(f'{label}: csv has rows for {len(stray)} stars not in this shard')
        okrows = {k for k in searched if st[k][0].startswith('ok') and (not need_inj or inj.get(k, 0) >= 1)}
        return searched, okrows

    main_ok, _ = check('search', a.status, a.events, False)
    inj_ok = inj_rows = None
    if a.inj_status:
        inj_ok, inj_rows = check('inject', a.inj_status, a.inj_events, True)
    done = main_ok if inj_ok is None else (main_ok & inj_ok)
    # a non-ok injection status (fold-fail, short, eclipse-mask) is accounted for but has no truth rows: it is NOT
    # "injected"; it is reported separately. injected = ok status AND >= 1 inj row.
    not_injectable = sorted(inj_ok - inj_rows) if inj_ok is not None else []
    missing = sorted(exp - done)
    complete = not problems and not missing and not fetch_err and (inj_rows is None or len(inj_rows) + len(not_injectable) == len(inj_ok))
    with open(a.out, 'w') as o:
        print(f'expected={len(exp)} fetch_ok={len(exp) - len(fetch_err)} fetch_errors={len(fetch_err)} '
              f'searched={len(main_ok)}' + (f' injected={len(inj_rows)} not_injectable={len(not_injectable)}' if inj_ok is not None else '') +
              f' missing={len(missing)} complete={int(complete)}', file=o)
        if fetch_err:
            print('fetch_error_kics ' + ' '.join(map(str, fetch_err)), file=o)
        if not_injectable:
            print('not_injectable_kics ' + ' '.join(map(str, not_injectable)), file=o)
        if missing:
            print('missing_kics ' + ' '.join(map(str, missing)), file=o)
        for p in problems:
            print('problem ' + p, file=o)
    sys.stdout.write(open(a.out).read())
    return 0 if complete else 1


if __name__ == '__main__':
    sys.exit(main())
