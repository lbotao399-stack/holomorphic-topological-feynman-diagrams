"""Check two gradings by enumeration, then evaluate CE on actual vector jets."""
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path
from random import Random

base = (Path(__file__).resolve().parents[2] /
        'explore/sugra-11d-qme/curvature-coupling/even-weights')


def profiles():
    # Loop over counts directly. Columns are l,r,t, n_X,n_gamma,n_beta, h.
    result = {}
    for l, r, t in product(range(6), range(6), range(2)):
        if l != r and {l, r} != {0, 5}:
            continue
        rows = []
        for x, y, z in product(range(11), range(11), range(6)):
            if x+y+2*z > 10 or (x+z+l+r+t) % 2:
                continue
            for h in range(19):
                if 2*h-x-2*y-3*z+l+r+t != 16:
                    continue
                if 7*x+8*y+15*z-2*h != 7*l+3*r+5*t:
                    continue
                k, rem = divmod(h+y-x, 5)
                if rem:
                    continue
                if (l, r, t) != (5, 5, 1):
                    if y+z and x >= 5:
                        codim = 5-(x-5+y+z-1)
                        assert codim > 0 and codim*(k+1) > y
                    if not (y+z):
                        assert (x < 5 and k > 0) or (x, k) == (8, 0)
                rows.append((x, y, z, h, k))
        if rows:
            result[l, r, t] = sorted(rows)
    check = json.loads((base/'engineering.json').read_text())['absolute']
    expected = {tuple(p['exterior']): sorted(
        (p['degree']-w-b, w-b, b, h, k)
        for w, b, k, h, _ in p['profiles']) for p in check}
    assert result == expected
    return [{'exterior': key, 'count': len(entries),
             'positive_count_translation_tests': [
                 e for e in entries if e[1]+e[2] and e[0] >= 5]}
            for key, entries in sorted(result.items())]


# A monomial field has entries (output index, sorted monomial indices, coefficient).
def bracket(u, v):
    terms = Counter()
    for left, right, sign in [(u, v, 1), (v, u, -1)]:
        for i, a, x in left:
            for j, b, y in right:
                if i in b:
                    c = list(b)
                    c.remove(i)
                    terms[j, tuple(sorted(a+tuple(c)))] += sign*x*y*b.count(i)
    return tuple((j, a, z) for (j, a), z in terms.items() if z)


def sgn(a, b):
    return (-1)**sum((a >> (j+1)).bit_count()
                     for j in range(b.bit_length()) if b & 1 << j)


def forms(jets):
    theta, curvature = Counter(), Counter()
    for u, jet in enumerate(jets):
        for i, a, z in jet:
            if len(a) == 1:
                theta[1 << u, i, a[0]] -= z
            if not a:
                for v, other in enumerate(jets):
                    if u == v:
                        continue
                    for j, b, t in other:
                        if len(b) == 2 and i in b:
                            curvature[(1 << u)+(1 << v), j, sum(b)-i] += (
                                (1 if u < v else -1)*z*t*b.count(i))
    return theta, curvature


def multiply(a, b):
    c = Counter()
    for (p, i, j), x in a.items():
        for (q, k, l), y in b.items():
            if j == k and not p & q:
                c[p+q, i, l] += sgn(p, q)*x*y
    return {u: v for u, v in c.items() if v}


def evaluate(jets, words):
    # Words separated by spaces denote a product of traces.
    a, b = forms(jets)
    top = (1 << len(jets))-1
    z = 0
    for term, coefficient in words.items():
        previous = {0: 1}
        for word in term.split():
            m = {(0, i, i): 1 for i in range(5)}
            for c in word:
                m = multiply(m, a if c == 't' else b)
            new = Counter()
            for (p, i, j), x in m.items():
                if i == j:
                    for q, y in previous.items():
                        if not p & q:
                            new[p+q] += sgn(q, p)*y*x
            previous = new
        z += coefficient*previous.get(top, 0)
    return z


def differential(jets, words):
    z = 0
    for i, j in combinations(range(len(jets)), 2):
        u = bracket(jets[i], jets[j])
        if u:
            others = [f for k, f in enumerate(jets) if k not in (i, j)]
            z += (-1)**(i+j)*evaluate([u]+others, words)
    return z


def tests():
    # Quadratics are z_i^2 times the successor vector. No 1/2 normalization.
    def cycle(sigma):
        return ([[(i, (), 1)] for i in range(len(sigma))] +
                [[(j, (i, i), 1)] for i, j in enumerate(sigma)])
    primitives = {2: (3, {'ta': 3, 'ttt': -1}),
                  3: (10, {'taa': 10, 'ttta': -5, 'ttttt': 1}),
                  4: (35, {'taaa': 35, 'tttaa': -14, 'atatt': -7,
                           'ttttta': 7, 'ttttttt': -1})}
    answer = {}
    for perm in [(1, 0), (1, 2, 0), (1, 2, 3, 0), (1, 0, 3, 2)]:
        n = len(perm)
        scale, words = primitives[n]
        jets = cycle(perm)
        res = evaluate(jets, {'a'*n: 1})
        assert differential(jets, words) == scale*res
        answer[''.join(map(str, perm))] = res
        if n == 4:
            sq = evaluate(jets, {'aa aa': 1})
            assert differential(jets, {'ta aa': 3, 'ttt aa': -1}) == 3*sq
            answer[''.join(map(str, perm))] = [res, sq]
    assert answer['1230'] == [64, 0] and answer['1032'] == [0, 128]

    linear = [[(i, (j,), 1)] for i, j in [(1, 2), (2, 1), (1, 4), (4, 1)]]
    linear.append([(1, (1,), 1), (4, (4,), -1)])
    jets = cycle((1, 0))+linear
    p = {a+' '+b: x*y for a, x in primitives[2][1].items()
         for b, y in primitives[3][1].items()}
    t = evaluate(linear, {'ttttt': 1})
    z = differential(jets, p)
    assert z == 3*t*answer['10'] and z
    rng = Random(12132026)
    mixed = {}
    for n, (scale, words) in primitives.items():
        signatures = []
        # Keep the leading translations and quadratics. Add traceless linear
        # fields to test cancellation among the lower transgression terms.
        for jet in cycle(tuple((i+1) % n for i in range(n))):
            jet.extend((i, (j,), rng.choice([-1, 1]))
                       for i in range(5) for j in range(5) if i != j)
            signatures.append(jet)
        values = [differential(signatures, {word: coefficient})
                  for word, coefficient in words.items()]
        assert sum(values) == scale*evaluate(signatures, {'a'*n: 1})
        assert all(values)
        mixed[n] = values
    return dict(cycles=answer, fifth=t, product_boundary=z, mixed=mixed)


if __name__ == '__main__':
    print(json.dumps({'rows': profiles(), 'jets': tests()}, indent=2))
