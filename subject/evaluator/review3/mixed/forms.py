"""Independent checks of mixed forms. Run with Python assertions enabled."""

import sys
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, prod
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import evaluate as api

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def request(edges, dirs, domain, *, word=None, t=None, limits=None, part="real", exterior=()):
    h = sum(d["kind"] == "hol" for d in dirs)
    data = {"domain": domain, "directions": dirs}
    if domain == "fibre":
        data.update(t=t)
    else:
        data.update(part=part, exterior=exterior)
    return {
        "edges": edges,
        "H": h,
        "T": len(dirs) - h,
        "lam": None,
        "word": word,
        "cutoffs": limits,
        "mixed": data,
    }


def number(z):
    if isinstance(z, (tuple, list)):
        return sp.Rational(z[0]) + sp.I * sp.Rational(z[1])
    if hasattr(z, "re"):
        return sp.Rational(z.re) + sp.I * sp.Rational(z.im)
    return sp.Rational(z)


def raw(result):
    return {
        (tuple(map(number, u)), number(phi), mask): number(c)
        for (u, phi), row in result.value.items()
        for mask, c in row.items()
    }


def gaussian(phase, form, variables):
    """Remove coordinates one by one. Real moments come from a translated
    monomial, holomorphic moments from the coefficient linear in z.
    """
    det = sp.Integer(1)
    for z, x in variables:
        phase = sp.expand(phase)
        if z is None:
            pivot = -phase.coeff(x, 2)
            linear = phase.coeff(x, 1)
            assert pivot > 0
            phase = phase.subs(x, 0) + linear**2 / (4 * pivot)
            moments = {}

            def integrate(expr, x=x, moments=moments, linear=linear, pivot=pivot):
                total = 0
                for (m,), value in sp.Poly(expr, x).terms():
                    if m not in moments:
                        moments[m] = sum(
                            comb(m, 2 * k)
                            * factorial(2 * k)
                            * (linear / (2 * pivot)) ** (m - 2 * k)
                            / (factorial(k) * (4 * pivot) ** k)
                            for k in range(m // 2 + 1)
                        )
                    total += value * moments[m]
                return total

            form = {key: integrate(v) for key, v in form.items()}
        else:
            pivot = -phase.coeff(z).coeff(x)
            assert pivot > 0
            linear = phase.coeff(z).subs(x, 0)
            phase = phase.subs(z, 0).subs(x, linear / pivot)
            form = {key: v.subs(x, linear / pivot) for key, v in form.items()}
        det *= pivot
    return sp.expand(phase), form, det


def literal(edges, dirs, times, word):
    """Expand position forms in edge-major order, then integrate their
    coefficients. No incidence minors, Gaussian inverse or Wick routine.
    """
    n, nv = len(edges), max(map(max, edges)) + 1
    fixed = [d.get("fixed", {}) for d in dirs]
    free = [(j, v) for j in range(len(dirs)) for v in range(nv) if v not in fixed[j]]
    spectators = [(j, v) for j, row in enumerate(fixed) for v in sorted(row)]
    columns = free + list(range(n)) + spectators
    labels = {name: i for i, name in enumerate(columns)}
    t = list(map(number, times))
    count = len(free)
    walls = [j for j, d in enumerate(dirs) if "eta" in d]
    weight = sp.Rational(1, 2 ** sum(j in walls for j, _ in free))
    x, y, variables = {}, {}, [[] for _ in dirs]
    src = sp.Integer(0)
    for j, d in enumerate(dirs):
        real = d["kind"] == "real"
        for v in range(nv):
            if v in fixed[j]:
                pair = (fixed[j][v],) * 2 if real else fixed[j][v]
                y[j, v], x[j, v] = map(number, pair)
                continue
            r = sp.Symbol(f"x{j}_{v}")
            z = None if real else sp.Symbol(f"z{j}_{v}")
            x[j, v], y[j, v] = r, (r if real else z)
            variables[j].append((z, r))
            source = number(d.get("source", {}).get(v, 0))
            src += (
                2 * sp.I * source * r
                if real
                else source * z + number(d.get("anti", {}).get(v, 0)) * r
            )
    out = defaultdict(int)
    for signs in product((1, -1), repeat=n * len(walls)):
        sig = {(j, e): signs[i * n + e] for i, j in enumerate(walls) for e in range(n)}
        form, phase, insert = {(): weight}, src, sp.Integer(1)
        for e, (v, w) in enumerate(edges):
            for j, d in enumerate(dirs):
                s = sig.get((j, e), 1)
                if s < 0:
                    eta = d["eta"]
                    insert *= eta[e] if isinstance(eta, (tuple, list)) else eta
                current = (x[j, v] - s * x[j, w]) / t[e]
                phase -= (y[j, v] - s * y[j, w]) * current
                insert *= current ** word.get((e, j), 0)
                row = ((labels[j, v], 1), (labels[j, w], -s), (labels[e], -current))
                new = defaultdict(int)
                for m, c in form.items():
                    for i, entry in row:
                        if i in m or not entry:
                            continue
                        sign = (-1) ** sum(k > i for k in m)
                        key = tuple(sorted(m + (i,)))
                        new[key] += sign * c * entry
                form = new
        row = {
            sum(1 << (i - count) for i in m[count:]): sp.expand(c * insert)
            for m, c in form.items()
            if m[:count] == tuple(range(count))
        }
        row = {m: v for m, v in row.items() if v}
        if not row:
            continue
        denoms = []
        for axis in variables:
            phase, row, det = gaussian(phase, row, axis)
            denoms.append(det * prod(t))
        for m, c in row.items():
            out[tuple(denoms), sp.expand(phase), m] += sp.expand(c)
    return {key: c for key, c in out.items() if c}


def compare():
    z = (0, 0)
    h = {
        "kind": "hol",
        "fixed": {2: ((2, 3), (2, -3))},
        "source": {0: (3, -1), 1: 5},
        "anti": {1: (1, 2)},
    }
    r = {"kind": "real", "fixed": {0: 1, 2: F(2, 3)}, "source": {1: F(-1, 4)}}
    path = [(0, 1), (2, 1)]
    tri = [(0, 1), (2, 1), (0, 2)]
    cases = [
        (path, [h, r], {(0, 0): 1, (0, 1): 2, (1, 1): 1}),
        (path, [r, h], {(0, 1): 1, (0, 0): 2, (1, 0): 1}),
        (path, [r, dict(h, fixed={2: z, 0: z}, source={1: (1, 2)}), h], {(0, 0): 1, (1, 1): 2}),
        (tri, [dict(r, fixed={2: F(-1, 3)})], {(0, 0): 2, (1, 0): 3, (2, 0): 1}),
        (tri, [h, r], {(0, 0): 1, (1, 1): 1, (0, 1): 2}),
        (tri, [dict(r, eta=(-1, 1, -1)), h], {(0, 0): 1, (1, 1): 2}),
        (tri, [{"kind": "real", "eta": 1, "source": {0: 1, 1: 2}}], {(1, 0): 1, (2, 0): 2}),
        (path, [dict(r, eta=(1, -1)), dict(r, eta=(-1, 1))], {(0, 0): 2, (1, 1): 1}),
        (path, [{"kind": "real", "fixed": {0: 1, 1: 2, 2: 3}, "eta": -1}, h], {(1, 0): 3}),
        (path, [{"kind": "hol"}], {}),
        (tri, [{"kind": "real", "fixed": {2: 1}, "source": {0: 1, 1: 2}}, h], {(1, 0): 2}),
        (
            [(2, 1), (1, 0), (0, 2), (1, 2)],
            [{"kind": "real", "fixed": {2: 2}, "source": {0: 1, 1: 2}}],
            {(0, 0): 1, (1, 0): 1, (3, 0): 2},
        ),
        ([(0, 1), (1, 0)], [{"kind": "real", "eta": 1}], {}),
        (
            [(0, 1)],
            [
                {"kind": "real", "fixed": {0: 1, 1: 2}, "eta": 1},
                {"kind": "hol", "fixed": {0: ((1, 3), (1, -3)), 1: z}},
            ],
            {(0, 0): 2, (0, 1): 1},
        ),
    ]
    entries = nonzero = 0
    for i, (edges, dirs, word) in enumerate(cases):
        t = (F(3, 2), F(5, 4), F(4, 3), F(7, 5))[: len(edges)]
        data = request(edges, dirs, "fibre", word=word, t=t)
        got = api.evaluate(**data)
        expected = literal(edges, dirs, t, word)
        assert expected == raw(got), (i, expected, raw(got))
        assert got.method == api.cost_estimate(**data)["route"]
        entries += len(expected)
        nonzero += bool(expected)
    assert nonzero >= 11
    print(
        f"edge-major expansion and sequential integration: {len(cases)} cases, "
        f"{nonzero} nonzero, {entries} coefficient entries"
    )


if __name__ == "__main__":
    compare()
