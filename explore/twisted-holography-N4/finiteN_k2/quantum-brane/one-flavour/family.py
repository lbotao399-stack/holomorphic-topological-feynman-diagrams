"""Complete charge family of the level-24 threshold at physical rank two."""
import argparse
import json
from collections import Counter, defaultdict
from itertools import product
from heapq import heapify, heappop, heappush
from pathlib import Path

from prescribed import C, S, factors, qn, rank_mod, trace_sum

HERE = Path(__file__).resolve().parent
ZERO = (0, 0, 0, 0, 0)


def sector(r):
    return (4-r,) * 3 + (r, r)


def sorted_charge(q):
    return tuple(sorted(q[:3]) + sorted(q[3:]))


def name(q):
    return ''.join(map(str, q))


def difference(x, y):
    return tuple(a-b for a,b in zip(x,y))


def charges(q):
    return product(*(range(x+1) for x in q))


class Diagonal(S.Box):
    """Trace of adjacent traceless diagonal letters diag(x,-x), divided by two."""
    def trace(self, word):
        assert len(word) == 2
        return self.monomial([(x, 0) for x in word])


def diagonal(box, checked):
    bx = Diagonal(box)
    gens = []
    for w, _, f in factors(bx):
        if min(w[:3]) > 0:
            tag = tuple(sorted(f.items()))
            if tag not in checked:
                test = S.Box(w[:3] + tuple(t+1 for t in w[3:]))
                assert not qn.Qn(test, trace_sum(test, f), 1)
                checked.add(tag)
        gens.append((w, trace_sum(bx, f)))
    # Positive-weight recurrence, using any independent set of earlier products.
    spaces = {}
    for q in sorted(charges(box), key=sum):
        hit = defaultdict(lambda: rank_mod.SpanP(S.P1))
        if q == ZERO:
            hit[0].add({0: 1})
        for w, g in gens:
            if S.fits(w, q):
                for n, span in spaces[difference(q, w)].items():
                    for a in span.piv.values():
                        hit[n+2].add(bx.mul(a, g))
        spaces[q] = {n:h for n,h in hit.items() if h.dim()}
    return {q: {n:h.dim() for n,h in sp.items()} for q,sp in spaces.items()}, len(gens)


def central(box):
    # Actual central jet monomials, with exterior multiplicity for odd variables.
    counts = Counter({(box, 0): 1})
    for x in S.Box(box).letters:
        w = S.ALG.w[x]
        for (q,n), c in list(counts.items()):
            j = 0
            while S.fits(w,q):
                j += 1
                q = difference(q,w)
                counts[q,n+j] += c
                if S.ALG.par[x]:
                    break
    return counts


def array(table, last):
    return [table.get(n, 0) for n in range(last+1)]


def sparse_rank(bx, source, witness):
    """Eliminate a column of smallest occupancy in a row of shortest support."""
    p = S.P1
    idx = {x:j for j,x in enumerate(witness)}
    rows, columns = [], [set() for _ in witness]
    for i, ws in enumerate(source):
        r = {idx[k]: v%p for k,v in bx.Q0(ws).items() if k in idx and v%p}
        rows.append(r)
        for j in r:
            columns[j].add(i)
    heap = [(len(r),i) for i,r in enumerate(rows) if r]
    heapify(heap)
    rank = 0
    while heap:
        length,i = heappop(heap)
        a = rows[i]
        if length != len(a):
            continue
        j = min(a, key=lambda k: (len(columns[k]), k))
        rank += 1
        inv = pow(a[j],-1,p)
        for k in a:
            columns[k].remove(i)
        del a[j]
        pivot = [(k,c*inv%p) for k,c in a.items()]
        a.clear()
        for t in sorted(columns[j]):
            r = rows[t]
            scale = r.pop(j)
            for k,x in pivot:
                b = r.get(k,0)
                w = (b-scale*x)%p
                if w:
                    if not b:
                        columns[k].add(t)
                    r[k] = w
                else:
                    del r[k]
                    columns[k].remove(t)
            if r:
                heappush(heap, (len(r),t))
        columns[j].clear()
    return rank


def rank_row(q, dense):
    bx = S.Box(q)
    dims = C.counts(q, False)
    ranks = {}
    last = max(dims, default=0)
    source = []
    for n in range(last+1):
        if dims.get(n):
            basis, span = S.invariant_basis(bx, n, S.P1)
            assert len(basis) == dims[n]
            witness = S.witness_columns(span)
            current = [ws for ws, _ in basis]
            del basis, span
            if source:
                if q == sector(2) and n == 7:
                    # Largest matrix. A pre-existing rank test used this same prime.
                    old = HERE.parent.parent/'threshold-quantum'/'s2_H_2_2_2_2_2_l6_p2147483647.json'
                    log = json.loads(old.read_text())
                    assert log['prime'] == S.P1 and tuple(log['box']) == q
                    assert log['dims']['6'] == len(source) and log['dims']['7'] == len(witness)
                    ranks[6] = log['Q0_ranks']['6']
                    if dense:
                        import flint
                        print('FLINT',len(source),len(witness),flush=True)
                        cols = {k:j for j,k in enumerate(witness)}
                        a = flint.nmod_mat(len(source), len(cols), S.P1)
                        for i, words in enumerate(source):
                            for k,v in bx.Q0(words).items():
                                if k in cols:
                                    a[i,cols[k]] = v%S.P1
                        assert a.rank() == ranks[6]
                        del a
                else:
                    ranks[n-1] = sparse_rank(bx,source,witness)
                if len(source)>1000:
                    print(q, n-1, len(source), ranks[n-1], flush=True)
            source = current
        else:
            source = []
    S.Box._dtrace.cache_clear()
    S.Box._trace.cache_clear()
    return [array(t,last) for t in (dims,ranks)]


def verify(q, row, diag):
    dims, ranks = row
    z = [d-r-a for d,r,a in zip(dims,ranks,[0]+ranks)]
    present = {n:h for n,h in enumerate(z) if h}
    if q == sector(0):
        assert present.pop(7) == 1
    assert present == diag, (q,dims,ranks,z,diag)
    return z


def full_counts(r, rows):
    box = sector(r)
    traceless = rows[name(box)]
    totals = [Counter(), Counter(), Counter()]
    for (w,k), mult in central(box).items():
        for count, seq in zip(totals, rows[name(sorted_charge(w))]):
            for n, d in enumerate(seq):
                if d:
                    count[k+n] += mult*d
    assert dict(totals[0]) == C.counts(box, True)
    return {'SU(2)': traceless, 'U(2)': [array(t,max(totals[0])) for t in totals]}


def leading():
    data = json.loads((HERE.parent.parent/'threshold'/'boundary_ranks.json').read_text())
    result = {}
    for group, rows in data['rational_ranks'].items():
        result[group] = [array({line[0]:line[i] for line in rows}, 12) for i in (1,3,4)]
    return result


def main(write, resume, dense):
    path = HERE/'family.json'
    scratch = HERE/'family.partial'
    rows = json.loads(scratch.read_text()) if resume else {}
    diag = {}
    checked = set()
    gens = {}
    for r in range(5):
        current, n = diagonal(sector(r), checked)
        gens[r] = n
        for q, counts in current.items():
            key = sorted_charge(q)
            assert diag.setdefault(key,counts) == counts
        print('diagonal', r, current[sector(r)], 'quadratics', n, flush=True)
    done = {}
    for q in sorted(diag, key=lambda q: (-2*sum(q[:3])-3*sum(q[3:]),q)):
        tag = name(q)
        if tag not in rows:
            rows[tag] = rank_row(q,dense)
            if write:
                scratch.write_text(json.dumps(rows))
        h = verify(q, rows[tag], diag[q])
        done[tag] = rows[tag] + [h]
        print(tag, sum(rows[tag][0]), sum(h), flush=True)
    assert len(done) == 126
    counts = [full_counts(r,done) for r in range(5)]
    assert counts[0] == leading()
    for group in ('SU(2)','U(2)'):
        print(group, [sum(d[group][2]) for d in counts])
    data = dict(prime=S.P1, order='dimension, outgoing rank, cohomology by length from zero',
                quadratic_counts=gens, jet_fan_checks=len(checked), sectors=counts,
                subcharges=done)
    output = json.dumps(data, indent=1, sort_keys=True) + '\n'
    if write:
        path.write_text(output)
        scratch.unlink(missing_ok=True)
    else:
        assert path.read_text() == output


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('--dense', action='store_true')
    args = parser.parse_args()
    main(args.write, args.resume, args.dense)
