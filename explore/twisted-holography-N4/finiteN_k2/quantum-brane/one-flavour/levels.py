"""Extend the balanced-charge rank proof through physical level 24."""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from pathlib import Path
import argparse
import json

from family import Diagonal, S, ZERO, charges, sorted_charge, difference, sparse_rank
from prescribed import C, cycles, rank_mod, trace_sum

EXTRA = [(3,3,4,0,1), (2,2,3,1,2), (1,1,2,2,3), (0,0,1,3,4), (3,4,5,0,0)]
LIMIT = 24


def level(q):
    return 2 * sum(q[:3]) + 3 * sum(q[3:])


def diagonal_all():
    bx = Diagonal((12,12,12,8,8))
    words = defaultdict(list)
    for word in combinations_with_replacement(bx.letters, 2):
        w = S.ALG.wword(word)
        if level(w) <= LIMIT and S.ALG.canon_cyclic(word)[0]:
            words[w].append(word)
    gs = defaultdict(list)
    for w, family in words.items():
        for f in cycles(family):
            gs[w].append(trace_sum(bx, f))
    spaces = {}
    data = {}
    for q in sorted((q for q in charges(bx.box) if level(q) <= LIMIT), key=level):
        multiples = q[:3].count(2)
        expected = (max(0,sum(bool(x) for x in q)-1) if max(q[:3]) <= 1
                    else int(max(q[:3]) == 2 and multiples == 1))
        assert len(gs.get(q, [])) == expected
        hit = defaultdict(lambda: rank_mod.SpanP(S.P1))
        if q == ZERO:
            hit[0].add({0:1})
        for w in charges(q):
            if w in gs:
                for n, span in spaces[difference(q, w)].items():
                    for a in span.piv.values():
                        for g in gs[w]:
                            hit[n+2].add(bx.mul(a, g))
        spaces[q] = {n:h for n,h in hit.items() if h.dim()}
        dims = {n:h.dim() for n,h in spaces[q].items()}
        assert data.setdefault(sorted_charge(q), dims) == dims
    assert len(data) == 480
    return data, Counter(map(sorted_charge, spaces))


def extra_row(q):
    bx = S.Box(q)
    dims = C.counts(q,False)
    ranks = {}
    source = []
    for n in range(max(dims,default=0)+1):
        if not dims.get(n):
            source = []
            continue
        basis, span = S.invariant_basis(bx,n,S.P1)
        assert len(basis) == dims[n]
        witness = S.witness_columns(span)
        current = [ws for ws,_ in basis]
        del basis,span
        if source:
            ranks[n-1] = sparse_rank(bx,source,witness)
        source = current
    S.Box._dtrace.cache_clear()
    S.Box._trace.cache_clear()
    return [[n,d,ranks.get(n,0)] for n,d in dims.items()]


def character(centre):
    """Signed traceless Cartan weights, or unsigned centre multiplicities by length."""
    coeff = {ZERO:Counter({0:1})}
    for i in sorted(range(S.ALG.n), key=lambda x:-level(S.ALG.w[x])):
        w = S.ALG.w[i]
        step = level(w)
        for h in ((1,) if centre else (-1,0,1)):
            old = [(q,d.copy()) for q,d in coeff.items() if level(q)+step<=LIMIT]
            for q,d in old:
                for j in range(1,(LIMIT-level(q))//step+1):
                    qq = tuple(a+j*b for a,b in zip(q,w))
                    row = coeff.setdefault(qq,Counter())
                    sign = 1 if centre or j%2 == 0 else -1
                    for k,n in d.items():
                        row[k+j*h] += sign*n
                    if S.ALG.par[i]:
                        break
    return coeff


def format_counts(row):
    return [[k,n] for k,n in sorted(row.items()) if n]


def solve():
    data, multiplicities = diagonal_all()
    print('diagonal weights',len(data),sum(multiplicities.values()),flush=True)
    controls = []
    for q in EXTRA:
        check = extra_row(q)
        for i, (n,d,r) in enumerate(check):
            prev = check[i-1][2] if i and check[i-1][0] == n-1 else 0
            assert d-r-prev == data[q].get(n,0)
        controls.append([q,check])
        print('control',q,check,flush=True)
    # The only odd centred class lies at threshold.
    data[4,4,4,0,0][7] = 1
    cartan = character(False)
    centre = character(True)
    totals = [[Counter(),Counter()] for _ in range(LIMIT+1)]
    weights = []
    for q, su in sorted(data.items(), key=lambda t:(level(t[0]),t[0])):
        d = cartan.get(q,Counter())
        assert d[0]-d[1] == sum((-1)**ell*n for ell,n in su.items())
        full = Counter()
        for u in charges(q):
            a = data[sorted_charge(difference(q,u))]
            for k,m in centre.get(u,{}).items():
                for n,x in a.items():
                    full[n+k] += m*x
        weights.append([q, multiplicities[q], format_counts(su),format_counts(full)])
        for summary, row in zip(totals[level(q)],(su,full)):
            for n,x in row.items():
                summary[n+sum(q[3:])//2] += multiplicities[q]*x
    by_level = [[i, sum(a.values()),sum(b.values()),format_counts(a),format_counts(b)]
                for i,(a,b) in enumerate(totals)]
    print(by_level[-1],flush=True)
    return dict(prime=S.P1, controls=controls, levels=by_level, weights=weights)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write', action='store_true')
    path = Path(__file__).with_suffix('.json')
    args = parser.parse_args()
    payload = solve()
    text = '{\n' + ',\n'.join('  "'+k+'": '+(
        '[\n    '+',\n    '.join(json.dumps(row) for row in v)+'\n  ]'
        if isinstance(v,list) else json.dumps(v)) for k,v in payload.items())+'\n}\n'
    if args.write:
        path.write_text(text)
    else:
        assert path.read_text() == text
