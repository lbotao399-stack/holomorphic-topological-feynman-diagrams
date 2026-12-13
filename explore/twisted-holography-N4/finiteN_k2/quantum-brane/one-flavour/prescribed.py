"""Exact spanning test for coefficients of a prescribed rank-two completion."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path
import sys
import argparse
import json

from primitive import S, qn
import s1_spin_counts as C
from holography import rank_mod


def sum_weights(word):
    return tuple(map(sum, zip(*(S.ALG.w[x] for x in word))))


def variations(word):
    out = {}
    for target, n in S.ALG.Qword(word).items():
        sign, rotated = S.ALG.canon_cyclic(target)
        if sign:
            S.Box.add(out, {rotated: sign * n})
    return out


def cycles(words):
    """A rational kernel basis in the free cyclic words of a fixed weight."""
    pivots = {}
    for word in words:
        col = variations(word)
        lift = {word: 1}
        while col:
            j = min(col)
            if j not in pivots:
                pivots[j] = col, lift
                break
            row, old = pivots[j]
            c = -Fraction(col[j], row[j])
            S.Box.add(col, row, c)
            S.Box.add(lift, old, c)
        if not col:
            yield S.integerize(lift)


def trace_sum(bx, f):
    a = {}
    for word, n in f.items():
        bx.add(a, bx.trace(word), n)
    return a


def factors(bx):
    groups = defaultdict(list)
    for word in combinations_with_replacement(bx.letters, 2):
        w = sum_weights(word)
        if S.fits(w, bx.box) and S.ALG.canon_cyclic(word)[0]:
            groups[w].append(word)
    for w, words in sorted(groups.items()):
        for f in cycles(words):
            test = {}
            for word, n in f.items():
                S.Box.add(test, variations(word), n)
            assert not test
            yield w, S.ALG.pword(next(iter(f))), f


def products(bx, ell):
    if ell % 2:
        return [], []
    generators = list(factors(bx))
    groups = defaultdict(list)
    for j, (w, _, _) in enumerate(generators):
        groups[w].append(j)

    def choices(rem, start, n):
        if n == 1:
            for j in groups.get(rem, []):
                if j >= start:
                    yield (j,)
            return
        for j in range(start, len(generators)):
            w, odd, _ = generators[j]
            if S.fits(w, rem):
                for js in choices(tuple(x-y for x,y in zip(rem,w)), j+odd, n-1):
                    yield (j,) + js

    combos = list(choices(bx.box, 0, ell//2))
    used = sorted(set(i for js in combos for i in js))
    larger = S.Box(bx.box[:3]+tuple(t+1 for t in bx.box[3:]))
    values = {}
    for i in used:
        w, _, f = generators[i]
        if min(w[:3]) > 0:
            assert not qn.Qn(larger, trace_sum(larger, f), 1)
        values[i] = trace_sum(bx, f)
    result = []
    for js in combos:
        a = {0: 1}
        for j in js:
            a = bx.mul(a, values[j])
        if a:
            result.append(a)
    return used, result


def restricted_rank(bx, source, witness, more=()):
    """Sparse elimination restricted to independent matrix entries."""
    ix = {key: i for i, key in enumerate(witness)}

    def row(poly):
        return {ix[k]: v for k, v in poly.items() if k in ix}

    rows = [row(bx.Q0(words)) for words in source]
    extras = [row(poly) for poly in more]
    occurrence = Counter(k for r in rows+extras for k in r)
    order = {j:i for i,j in enumerate(sorted(occurrence, key=occurrence.get))}
    span = rank_mod.SpanP(S.P1)
    for r in sorted(rows, key=len):
        span.add({order[j]: v for j, v in r.items()})
    image = span.dim()
    for r in sorted(extras, key=len):
        span.add({order[j]: v for j, v in r.items()})
    return image, span.dim()


def check(m):
    sector, ell = (4-m,)*3 + (m,m), 7-m
    bx = S.Box(sector)
    dims = C.counts(sector, False)
    ws = {}
    wit = {}
    for j in range(ell-1-(ell % 2 == 0), ell+2):
        basis, span = S.invariant_basis(bx, j, S.P1)
        assert len(basis) == dims[j]
        ws[j] = [words for words, _ in basis]
        wit[j] = S.witness_columns(span)
        del basis, span
    used, prod = products(bx, ell)
    pre, both = restricted_rank(bx, ws[ell-1], wit[ell], prod)
    post, _ = restricted_rank(bx, ws[ell], wit[ell+1])
    before = None
    if prod:
        before, _ = restricted_rank(bx, ws[ell-2], wit[ell-1])
        assert before + pre == dims[ell-1]
    result = dict(charge=sector, length=ell,
                  dimensions=[dims[j] for j in range(ell-1, ell+2)],
                  generators=len(used), products=len(prod),
                  preceding=before, incoming=pre, with_products=both,
                  outgoing=post, cohomology=both-pre)
    print(result, flush=True)
    assert both + post == dims[ell]
    return result


def archive():
    """Replay the rational physical coefficients from the file without CRT caches."""
    base = Path(__file__).resolve().parent.parent.parent
    sys.path.insert(0, str(base/'threshold'))
    from boundary import threshold_words
    entries = json.loads((base/'threshold-quantum'/'s6_O_exact.json').read_text())
    coeffs = {0: list(threshold_words())}
    for m in range(1, 5):
        coeffs[m] = [(Fraction(c), tuple(map(tuple, words)))
                     for words, c in entries[f'O{m}']]
        for c, words in coeffs[m]:
            letters = sum(words, ())
            assert len(letters) == 7-m and c
            assert sum_weights(letters) == (4-m,)*3 + (m,m)
    for m in range(5):
        bx = S.Box((4, 4, 4, m, m))
        result = {}
        for c, words in coeffs[m]:
            bx.add(result, bx.Q0(words), c)
        for j in range(1, m+1):
            for c, words in coeffs[m-j]:
                v = qn.Qn(bx, bx.product(words), j)
                bx.add(result, v, c * (-2)**(j-1))
        print(m, len(coeffs[m]), 'residual terms', len(result), flush=True)
        assert not result
    return [len(coeffs[m]) for m in range(1,5)]


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--archive', action='store_true')
    args = parser.parse_args()
    if args.archive:
        assert archive() == [2122, 4391, 1397, 19]
        sys.exit(0)
    report = dict(prime=S.P1, cases=[check(m) for m in range(1,5)])
    path = Path(__file__).with_suffix('.json')
    data = json.dumps(report, indent=2) + '\n'
    if args.write:
        path.write_text(data)
    else:
        assert data == path.read_text()
