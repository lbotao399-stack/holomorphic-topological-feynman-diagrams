"""Task 1: exact ranks, generator bases, max weights of P_q(G) for all tabulated cores.
usage: python3 tower_table.py            -> spans.json (consumed by minors.py, write_tex.py)
"""
import json
import os
import sys
import time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import spans as S   # noqa: E402

COMPLETE_COUNT_LIMIT = 400000   # independent orbit count only below this many compositions


def count_orbits(E, q):
    """independent count of convergent orbits (compositions -> orbit rep -> convergence)"""
    import gutil
    from math import comb
    h = S.loops(E)
    N = len(E)
    # number of compositions of h*q into N parts in [1, q-1] (upper bound check on cost)
    tot = sum((-1) ** j * comb(N, j) * comb(h * q - j * (q - 1) - 1, N - 1)
              for j in range(N + 1) if h * q - j * (q - 1) - 1 >= N - 1)
    if tot > COMPLETE_COUNT_LIMIT:
        return None, tot
    autos = gutil.edge_automorphisms(E)
    seen = set()
    n = 0
    for a in gutil.compositions(h * q, N, 1, q - 1):
        r = gutil.orbit_rep(a, autos)
        if r in seen:
            continue
        seen.add(r)
        if gutil.convergent(E, r, q):
            n += 1
    return n, tot


def main():
    t0 = time.time()
    out = {}
    files = S.table_files()
    jobs = []
    for name in ('K4', 'W4'):
        for q in range(3, 8):
            jobs.append((name, q, 'wheel'))
    for q in range(3, 6):
        jobs.append(('W5', q, 'wheel'))
    for q in range(3, 5):
        jobs.append(('W6', q, 'wheel'))
    for name in ('K4+K4', 'V7_1', 'V8_0'):
        for q in (3, 4):
            jobs.append((name, q, 'per5'))
    for (name, q) in sorted(files, key=lambda k: (k[0], k[1])):
        jobs.append((name, q, files[(name, q)]))
    for name, q, src in jobs:
        t = time.time()
        E = S.GRAPHS[name]
        if src == 'wheel':
            rows, meta = S.wheel_rows(len(E) // 2, q)
            srcname = 'cores/wheel.py (all convergent compositions)'
        elif src == 'per5':
            rows, meta = S.per5_rows(name, q)
            srcname = 'fiveloop/per5.py 2-sum (all convergent orbits)'
        else:
            rows, meta = S.load_table(src)
            srcname = os.path.relpath(src, S.CG)
            if 'edges' in meta and meta['edges'] is not None:
                assert tuple(tuple(e) for e in meta['edges']) == E, (name, q)
        Sp, labels = S.span_of(rows)
        rec = {'core': name, 'q': q, 'source': srcname, 'rows': len(rows),
               'V': len({x for e in E for x in e}), 'E': len(E), 'h': S.loops(E),
               'labels': sorted(labels, key=S.BASIS.index), 'rank': Sp.rank,
               'rref': [{k: str(x) for k, x in r.items()} for r in Sp.rref()],
               'witness': [[list(a), {k: str(x) for k, x in v.items()}] for a, v in Sp.witness],
               'maxweight': Sp.maxweight()}
        if Sp.rank:
            M = [[v.get(lab, F(0)) for lab in [min(r, key=S.BASIS.index) for r in Sp.rref()]]
                 for _, v in Sp.witness]
            rec['witness_minor_det'] = str(S.det(M))
        if name.startswith('K5core'):
            rec['orbits_total'] = meta.get('orbits_total')
            rec['complete'] = (meta.get('orbits_total') == len(rows))
        else:
            if src in ('wheel',):
                rec['complete'] = True
                rec.update(meta)
            else:
                n, tot = count_orbits(E, q)
                rec['independent_orbit_count'] = n
                rec['compositions'] = tot
                rec['complete'] = (n == len(rows)) if n is not None else 'not recounted (log)'
        rec['seconds'] = round(time.time() - t, 2)
        out['%s|%d' % (name, q)] = rec
        print('%-12s q=%d rows=%6d rank=%d maxw=%s labels=%s complete=%s  %.1fs' % (
            name, q, len(rows), Sp.rank, rec['maxweight'], rec['labels'], rec['complete'],
            time.time() - t), flush=True)
    for name, v in S.Q2.items():
        out['%s|2' % name] = {'core': name, 'q': 2, 'source': 'alpha=1 (|E|=2h); literature/derived value',
                              'rank': 1, 'labels': list(v), 'rref': [{k: '1' for k in v}],
                              'witness': [[[1] * len(S.GRAPHS[name]), {k: str(x) for k, x in v.items()}]],
                              'maxweight': max(S.weight(k) for k in v), 'complete': True,
                              'V': len({x for e in S.GRAPHS[name] for x in e}), 'E': len(S.GRAPHS[name]),
                              'h': S.loops(S.GRAPHS[name])}
    json.dump(out, open(os.path.join(HERE, 'spans.json'), 'w'), indent=1)
    print('total %.1fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
