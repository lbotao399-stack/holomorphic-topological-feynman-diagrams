"""Exact exterior arithmetic for the 60-polarization higher-form probes."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CURRENT = HERE.parents[2] / "collaboration" / "current_complex"
sys.path[:0] = [str(CURRENT / "mixed_integration"), str(CURRENT)]
from six_conserving_nodes import fixture


def axis(i):
    return tuple(int(j == i) for j in range(5))


def terms(form):
    return {sum(1 << j for j in ids): v for ids, v in
            zip(combinations(range(5), {5: 1, 10: 2}[len(form)]), form) if v}


def coefficients(values, degree):
    return tuple(values.get(sum(1 << j for j in ids), 0)
                 for ids in combinations(range(5), degree))


def wedge(a, b):
    out = Counter()
    for x, c in a.items():
        for y, d in b.items():
            if not (x & y):
                n = sum((x >> (j+1)).bit_count() for j in range(5) if y >> j & 1)
                out[x+y] += (-1)**n*c*d
    return {i: v for i, v in out.items() if v}


def contraction(u, a):
    out = Counter()
    for i, v in a.items():
        for j, w in enumerate(u):
            if i >> j & 1:
                out[i - (1 << j)] += (-1)**((i % (1 << j)).bit_count()) * v*w
    return {i: v for i, v in out.items() if v}


def sharp(a):
    return tuple((-1)**j * a.get(31-(1 << j), 0) for j in range(5))


def negate(a):
    return {j: -v for j, v in a.items()}


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def rise(p, x, forms, index, f, added):
    """Choose a new form recovering the specified vector. Retain every signed term."""
    assert sharp(wedge(f, added)) == x[index]
    assert not wedge(terms(p[index]), added)
    assert all(not wedge(f, form) for form in forms.values())
    order = sorted(x)
    moving_sign = (-1)**order.index(index)
    order.remove(index)
    for j, label in enumerate(order):
        polar = contraction(x[label], f)
        fresh = wedge(terms(p[label]), polar)
        if fresh:
            sign = moving_sign * (-1)**j
            yield label, sign, {i: x[i] for i in order if i != label}, {
                **forms, index: added, label: fresh}


def data():
    (base, _), _, samples = fixture()
    assert len(samples) == 60
    x, y = terms(axis(0)), terms(axis(1))
    area = wedge(x, y)
    volume = {28: 1}
    for a in (0, 1):
        p = [*base]
        p[2] = (a, *base[2][1:])
        p[9] = tuple(-sum(v) for v in zip(*p[:9]))
        for mask, (weight, u) in enumerate(samples):
            factor = -60480 * (2*a-1) * weight
            vectors = {i: u[i] for i in range(9)}
            assert all(not dot(p[i], u[i]) for i in vectors)
            assert area == wedge(terms(p[9]), terms(u[9]))
            assert dot(p[6], u[3]) == 1
            split = contraction(u[3], volume)
            ((i, s, v, forms),) = rise(p, vectors, {9: area}, 3, area, split)
            assert i == 2 and s == -1
            assert forms[2] == wedge(x, terms(base[2]))
            # Normalize the three-form functional by the sign moving slot 3.
            yield 3, a, mask, i, factor*s, p, v, forms
            r = negate(contraction(u[3], contraction(u[6], volume)))
            new = wedge(terms(p[6]), y)
            for j, sign, vv, updated in rise(p, v, forms, 6, wedge(x, r), new):
                assert j in [1, 4, 5, 7, 8]
                yield 5, a, mask, j, factor*s*sign, p, vv, updated


def main():
    report = []
    for count in [3, 5]:
        hashes = sha256()
        by_label = Counter()
        for w, a, mask, label, factor, p, v, f in data():
            if count != w:
                continue
            assert len(f) == w and len(v) == 10-w
            assert sorted(list(v)+list(f)) == list(range(10))
            assert all(not wedge(terms(p[i]), b) for i, b in f.items())
            by_label[label] += 1
            line = [a, mask, label, factor, p, sorted(v.items()),
                    sorted((i, coefficients(b, 2)) for i, b in f.items())]
            hashes.update((json.dumps(line, separators=(",", ":"))+"\n").encode())
        report.append(dict(two_forms=count, terms=sum(by_label.values()),
                           last_conversions=dict(sorted(by_label.items())),
                           sha256=hashes.hexdigest()))
    graph = -Fraction(63, 256)
    curvature = 3483648
    assert graph + Fraction(curvature, 1024*24**3) == 0
    return dict(probes=report, graph_numerator=graph.numerator,
                graph_denominator=graph.denominator, curvature=curvature)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
