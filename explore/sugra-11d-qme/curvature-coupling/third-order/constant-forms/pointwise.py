"""Compare the single Pfaffian formula with every Wick mask at fixed resistance."""
from hashlib import sha256
from itertools import combinations
import json
from math import prod
from random import Random
import subprocess
import sys
import numpy as np
from flint import nmod_mat

P = 1009


def mat(rows):
    return nmod_mat(np.asarray(rows).tolist(), P)


def det(*rows):
    return int(mat(rows).det())


def pfaffian(a):
    """Skew elimination with the order of the surviving indices retained."""
    assert len(a) % 2 == 0
    a = a.copy()
    pf = 1
    while len(a):
        col = np.flatnonzero(a[0])
        if not len(col):
            return 0
        j = col[0]
        if j != 1:
            a[[1, j]] = a[[j, 1]]
            a[:, [1, j]] = a[:, [j, 1]]
            pf = -pf
        z = int(a[0, 1])
        pf = pf*z % P
        u, v = a[:2, 2:]
        m = u[:, None]*v
        a = (a[2:, 2:] - pow(z, -1, P)*(m-m.T)) % P
    return pf


def data(lengths, rng):
    """Positive Schwinger point with uniform path times and equal conductances."""
    axes = [i % 5 for i in range(10)]
    while True:
        p = np.array([[rng.randint(-1, 1) if i != a else 0 for i in range(5)]
                      for a in axes])
        p[8, 4] = -sum(p[:8, 4])
        p[9] = -sum(p[:9])
        p *= 180
        assert not any(p[i, a] for i, a in enumerate(axes))
        i, start, ends, ss = 0, 0, [], []
        lifted = []
        for n, row in zip(lengths, [(1, 0), (1, 1), (0, 1)]):
            sites = [0, *range(i+1, i+n), 11]
            ends.extend(zip(sites, sites[1:]))
            x = p[i:i+n-1]
            lifted.extend(np.array([row[0]*v, row[1]*v]).ravel() for v in x)
            pref = np.vstack([np.zeros(5, int), x.cumsum(axis=0)])
            mean = pref.sum(axis=0)//n
            start += mean
            ss.extend(pref-mean)
            i += n-1
        d = det(*lifted)
        if not d:
            continue
        currents = np.asarray(ss) + start//3
        # Keep the unreduced signed products in the original evaluator small.
        if np.max(np.abs(np.vstack([currents, p]))) > 900:
            continue
        inp = [lengths, currents.ravel(), p.ravel(), axes]
        # Choose the first endpoint of each edge as the positive Grassmann chart.
        vertices = [[] for _ in range(12)]
        for e, (l, r) in enumerate(ends):
            vertices[l].append((e, 1))
            vertices[r].append((e, -1))
        for i in range(10):
            vertices[i+1].append((13+i, 1))
        pp = np.vstack([-currents, p])
        for v in vertices:
            assert not np.any(sum(s*pp[e] for e, s in v))
        if any(mat([s*pp[e] for e, s in v]).rank() != 2 for v in vertices):
            continue
        if any(mat([pp[v[0][0]], pp[v[1][0]], np.eye(5, dtype=int)[axes[i]]]).rank() < 3
               for i, v in enumerate(vertices[1:-1])):
            continue
        return d, vertices, pp, " ".join(str(int(x)) for row in inp for x in row)


def frame(p, label, rng):
    # c0,...,c3,p is the coframe, w0,...,w3 its first four dual vectors.
    while True:
        c = np.array([[rng.randrange(P) for _ in range(5)] for _ in range(4)])
        if label >= 13:
            a = (label-13) % 5
            c[0] = 0
            c[:, a] = 0
            c[0, a] = 1
        rho = det(p, *c)
        if rho:
            break
    w = np.array(mat([*c, p]).inv().tolist(), dtype=int).T[:4]
    if label >= 13:
        assert (c[0] == w[0]).all()
    return rho, c, w


def form(v, p, chart):
    c = [chart[e][1][0] for e, _ in v]
    y = [s*p[e] for e, s in v]
    return det(c[0], y[1], c[1], y[2], c[2])


def draw_chart(vertices, pp, rng, dense=False):
    while True:
        chart = [frame(p, 0 if dense else i, rng) for i, p in enumerate(pp)]
        if all(form(v, pp, chart) for v in vertices):
            return chart


def matrix(vertices, pp, chart):
    """Only the constant and quadratic coefficients at each trivalent vertex."""
    m = np.zeros((69, 69), dtype=int)
    body = 1
    for v in vertices:
        y = [s*pp[e] for e, s in v]
        c = [chart[e][1][0] for e, _ in v]
        z = form(v, pp, chart)
        body = body*z % P
        for (i, (e, s)), (j, (f, t)) in combinations(enumerate(v), 2):
            k = 3-i-j
            for a, x in enumerate(chart[e][2][1:]):
                for b, u in enumerate(chart[f][2][1:]):
                    term = ((y[k]@x)*(c[k]@u) - (y[k]@u)*(c[k]@x))
                    m[3*e+a, 3*f+b] += s*t*int(term % P)*pow(z, -1, P) % P
        for i, (e, s) in enumerate(v):
            for k in range(3):
                a, b = (k+1)%3, (k+2)%3
                cc = c.copy()
                cc[i] = chart[e][1][1+k]
                coeff = det(cc[0], y[1], cc[1], y[2], cc[2])
                m[3*e+a, 3*e+b] -= coeff*pow(s*z*chart[e][0], -1, P) % P
    return (m-m.T) % P, body, [f[0] for f in chart]



def incidence(vertices, pp):
    """Divergence of the three-form flows with both possible external frames."""
    triples = list(combinations(range(5), 3))
    blocks = []
    for e, p in enumerate(pp):
        seen = [(i, s) for i, v in enumerate(vertices) for j, s in v if j == e]
        pivot = next(i for i, t in enumerate(p) if t % P)
        rest = [j for j in range(5) if j != pivot]
        pairs = list(combinations(rest, 2))
        if e >= 13:
            # First 3 annihilate the test vector, last 3 contain the potential.
            axis = (e-13) % 5
            assert axis in rest
            pairs.sort(key=lambda pair: axis in pair)
        m = np.zeros((120, 6), dtype=int)
        for col, (i, j) in enumerate(pairs):
            for k in range(5):
                if k == i or k == j:
                    continue
                row = triples.index(tuple(sorted((i, j, k))))
                for v, s in seen:
                    m[10*v+row, col] = -s*p[k] if i < k < j else s*p[k]
        blocks.append(m)
    return np.hstack(blocks)


def full_support(vertices, pp):
    """One common frame for all 512 coefficients at the original resistances."""
    rng = Random(20261213)
    for trial in range(1, 21):
        chart = draw_chart(vertices, pp, rng, dense=True)
        m, body, rho = matrix(vertices, pp, chart)
        results = []
        for choice in range(1024):
            if choice.bit_count() % 2 == 0:
                continue
            sel = [*range(13), *(13+i for i in range(10) if choice>>i&1 == 0)]
            inds = [3*e+j for e in sel for j in range(3)]
            skew = m[np.ix_(inds, inds)]
            d = int(mat(skew).det())
            if not d:
                break
            pf = pfaffian(skew)
            assert pf*pf % P == d
            val = pf*body*prod(rho[e] for e in sel) % P
            assert val
            results.append((choice, val))
        if len(results) == 512:
            assert sorted(m for m, v in results) == [
                m for m in range(1024) if m.bit_count()%2]
            text = ''.join(f"{m} {v}\n" for m, v in sorted(results))
            return dict(trial=trial, nonzero=len(results),
                        values_sha256=sha256(text.encode()).hexdigest())
    raise AssertionError("no common chart")


def check(lengths, exe):
    rng = Random(20261213)
    d, vertices, pp, data_in = data(lengths, rng)
    words = subprocess.check_output([exe], input=data_in, text=True)
    direct = dict(tuple(map(int, t.split())) for t in words.splitlines())
    assert len(direct) == 512
    flows = incidence(vertices, pp)
    defects = {}
    for mask in range(1024):
        ids = [*range(78)]
        for i in range(10):
            j = 78+6*i+3*((mask>>i) & 1)
            ids.extend(range(j, j+3))
        defect = len(ids) - mat(flows[:, ids]).rank()
        assert (defect+mask.bit_count()) % 2 == 1
        assert (defect == 0) == (direct.get(mask, 0) != 0)
        defects[defect] = defects.get(defect, 0)+1
    for _ in range(2):
        m, body, rho = matrix(vertices, pp, draw_chart(vertices, pp, rng))
        for mask, val in direct.items():
            selected = [*range(13), *(13+i for i in range(10) if mask>>i&1 == 0)]
            ids = [3*e+j for e in selected for j in range(3)]
            pf = pfaffian(m[np.ix_(ids, ids)])
            answer = pf*body*prod(rho[e] for e in selected) % P
            assert answer == val, (lengths, mask, answer, val)
    nonzero = [sum(int(m).bit_count() == k and d != 0 for m, d in direct.items())
               for k in range(1, 10, 2)]
    assert all(nonzero)
    dense = full_support(vertices, pp)
    return dict(determinant=d, nonzero=nonzero, charts=2, masks=len(direct),
                common_dense_frame=dense,
                flow_nullities=defects,
                words_sha256=sha256(words.encode()).hexdigest())


if __name__ == '__main__':
    shapes = ['166', '256', '346', '355', '445']
    print(json.dumps({s: check(list(map(int, s)), sys.argv[1]) for s in shapes},
                     indent=2))
