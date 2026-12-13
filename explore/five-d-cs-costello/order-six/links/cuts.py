"""Finite source polynomials and original colour contractions for the 69 simple closures."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import permutations
from pathlib import Path
from random import Random
import json

import networkx as nx
from flint import fmpz_mpoly_ctx, fmpq

import local as side3
from sides import vectors
from parallel import (
    Q,
    RANKS,
    gamma,
    cross,
    forms,
    original,
    reduce,
    substitute as monomial_sum,
    local as diamond,
    evaluate,
    raw,
    completed,
)

HERE = Path(__file__).resolve().parent
CASES = tuple(sorted(map(int, json.loads((HERE / "local.json").read_text())["geometry"])))


@cache
def geometry(i):
    marks, edges, slot, sockets = side3.geometry(i)
    g = reduce.graphs[i]
    labels = {frozenset((a, b)): v - 10 for a, v, b in (c for c in g["chains"] if len(c) == 3)}
    rest = set(range(10)) - {k for e in edges for k in e}
    graph = nx.Graph([(c[0], c[-1]) for c in g["chains"]])
    d, c = [next(j for j in graph[n] if j in rest) for n in sockets]
    links = tuple(zip((d, c), sockets))
    options = []
    for a, b in permutations(rest - {c, d}):
        left = ((a, b), (a, c), (a, d), (b, c), (b, d))
        used = tuple(j for j, e in enumerate(left) if frozenset(e) in labels)
        slots = tuple(labels[frozenset(left[j])] for j in used)
        options.append((used, left, slots))
    m, row, ids = min(options)
    return (m, row), (marks, edges), ids + slot, links


def evaluate_edges(i, t, layout=geometry):
    records = {}
    segments = iter(t)
    for path in reduce.graphs[i]["chains"]:
        lengths = tuple(next(segments) for _ in path[1:])
        records[frozenset((path[0], path[-1]))] = (path[0], lengths)

    def side(pair):
        T = []
        tails = []
        for x, y in pair:
            a, l = records[frozenset((x, y))]
            T.append(sum(l))
            if x != a:
                l = l[::-1]
            tails.extend(sum(l[k:]) / sum(l) for k in range(1, len(l)))
        return T, tails

    (m, l), (marks, r), ids, links = layout(i)
    return side(l), side(r), ids, side(links)[0]


def substitute(poly, args):
    rational = [fmpq(a.numerator, a.denominator) for a in args]
    return Q(str(monomial_sum(poly, rational)))


def predict(i, t, c, d, layout=geometry):
    (m, _), (marks, _), _, _ = layout(i)
    (ta, sa), (tb, sb), ids, (e, f) = evaluate_edges(i, t, layout)
    q, l, v, w = forms(m)
    A, _, fa = diamond(ta)
    Qa, V, W = (substitute(p, ta + sa) for p in (q, v, w))
    bk, fk, vk, wk, lk, qk = side3.forms(marks)
    B, fb, Z, T, Qb = (substitute(p, tb + sb) for p in (bk, fk, vk, wk, qk))
    H = e + f + fa / A + fb / B
    U = H * A * B
    u, z, g, h = V / A, W / A, Z / B, T / B
    xa, ya = (c * g - u) / H, (f - z - d * g - h) / H
    xb, yb = (u / c - g) / H, (f - z - h - d * u / c) / H
    La = substitute(l, ta + sa + [xa, ya]) / A
    Lb = substitute(lk, tb + sb + [xb, yb]) / B ** side3.lpower(marks)
    Qa /= A**2
    Qb /= B**3

    result = (
        -(c**3)
        * (
            u * La * Lb / H
            + ((u + 2 * c * g) * Qa * Lb + 3 * u * La * Qb) / H**2
            + (9 * u + 6 * c * g) * Qa * Qb / H**3
        )
        / (8 * U**2)
    )
    slots = [substitute(p, tb + sb) for p in vectors(marks)]
    args = [u, z, fa / A, e, f, c, d, B, Z, T, 1 / (B * H), substitute(q, ta + sa) / A] + slots
    assert substitute(cleared(m), args) == result * 8 * U**2 * A
    return result, U


fields = (
    "U",
    "Z",
    "A",
    "E",
    "F",
    "c",
    "d",
    "B",
    "V",
    "W",
    "p",
    "q",
    "a",
    "x",
    "y",
    "xx",
    "xy",
    "yy",
    "r0",
    "r1",
    "r2",
    "m",
    "k",
)
compressed = fmpz_mpoly_ctx.get(fields)


@cache
def cleared(m):
    u, z, h, e, f, c, d, b, v, w, p, qa, a, x, y, xx, xy, yy, r0, r1, r2, q, k = compressed.gens()
    g = e + f + h
    j = f * c - z * c - d * u
    J = (
        (g * c) ** 2 * a
        + g * c * (u * x + j * y)
        + u * u * xx
        + u * j * xy
        + j * j * yy
        + c * c * (g * r0 + 3 * g * q + k)
        + c * u * r1
        + c * j * r2
    )
    L = forms(m)[1]
    ax = (c * v - b * u) * p
    ay = (b * (f - z) - d * v - w) * p
    LL = sum(int(n) * ax ** int(r[7]) * ay ** int(r[8]) for r, n in L.terms())
    M = -c * (u * LL * J * p**3 + qa * ((b * u + 2 * c * v) * J * p**4 + 6 * c * c * u * q * p**3))
    return M


@cache
def reduction(m):
    M = cleared(m)
    out = Counter()
    for r, n in M.terms():
        r = tuple(map(int, r))
        u, z, h, e, f, i, j, b, v, w, p, qa, *tails = r
        assert sum(tails) == 1 and i + j <= 6 and qa <= 1
        k = tails.index(1)
        assert p - b == 3 + v + w and 0 <= v + w <= 2
        a = u + z + h + qa
        b = Q(1, 2) + v + w + (k >= 6) + (k == 10)
        assert p + Q(1, 2) == a + b + e + f
        assert a - h >= 1
        # Check even settings that cancel in the later sum over link powers.
        raw(m, u, z, qa)
        left = (qa, u, z)
        right = (k, v, w)
        ratio = (
            gamma(e + 1)
            * gamma(f + 1)
            * gamma(a)
            * gamma(Q(7, 2) + a - h)
            * gamma(Q(11, 2) + v + w)
            / (
                gamma(Q(5, 2) + p)
                * gamma(a - h)
                * gamma(Q(7, 2))
                * gamma(5 - int(k >= 6) - int(k == 10))
            )
        )
        out[left, right, i, j] += int(n) * ratio / 8
    return {k: v for k, v in out.items() if v}


def integrate(m, right):
    data = Counter()
    for (p, q, i, j), weight in reduction(m).items():
        flag, x, y = p
        a, b = raw(m, x, y, flag)
        c, d = right[q]
        for n, z in enumerate((a * c, a * d + b * c, b * d)):
            data[(i, j), n] += weight * z * (-1) ** (x + y)
    return {
        key: tuple(data[key, j] for j in range(3))
        for key in sorted({key for key, j in data if data[key, j]})
    }


def frame_checks(i, layout=geometry):
    edges = [(x, y) for path in reduce.graphs[i]["chains"] for x, y in zip(path, path[1:])]
    signs = set()
    checks = []
    frames = [
        [(1, 0), (-1, 1), (2, 3), (-2, -4)],
        [(2, -1), (3, 2), (-1, 2), (-4, -3)],
        [(3, 2), (-4, -1), (-1, 3), (2, -4)],
    ]
    for j, p in enumerate(frames):
        seed = i + j
        t = [Q(x) for x in Random(seed).sample(range(1, 50), 19)]
        actual, U = original.density(edges, t, p, omit=9 * j)
        x, y, z, w = [p[k] for k in layout(i)[2]]
        delta = cross(x, y)
        c, d = Q(cross(w, z), delta), Q(cross(x, z), delta)
        value, V = predict(i, t, c, d, layout)
        value *= delta**6
        assert U == V and value and actual**2 == value**2
        signs.add(int(actual / value))
        checks.append(dict(seed=seed, U=int(U), value=str(actual)))
    assert len(signs) == 1
    return signs.pop(), checks


def physical(cases=CASES, layout=geometry, extra=None):
    assert len(CASES) == 69
    profiles = json.loads((HERE / "sides.json").read_text())["profiles"]
    if extra:
        assert not set(profiles).intersection(extra)
        profiles.update(extra)
    terms = {}
    archive = {}
    totals = Counter()
    assignments = checks = 0
    for i in cases:
        sign, calibration = frame_checks(i, layout)
        (l, _), (r, _), order, _ = layout(i)
        right = {tuple(key): (Q(a), Q(b)) for *key, a, b in profiles[side3.tag(r)]["moments"]}
        f = cleared(l)
        poly = {k: tuple(sign * x for x in v) for k, v in integrate(l, right).items()}
        assert all(sum(k) <= 6 for k in poly)
        terms[i] = dict(
            orientation=sign,
            grounded=calibration,
            marks=[l, r],
            source_order=order,
            terms=len(f),
            polynomial=[[u, v, *map(str, row)] for (u, v), row in poly.items()],
        )
        values = {p: evaluate(order, poly, p) for p in permutations(range(4))}
        weights = original.color_weights(i)
        assert set(weights) == set(values)
        for p, row in values.items():
            assignments += 1
            for action, s in reduce.actions(i):
                alt = tuple(p[action.index(j)] for j in range(4))
                assert row == tuple(s * v for v in values[alt])
                checks += 1
            for k, c in weights[p].items():
                for j, x in enumerate(row):
                    totals[k, j] += x * c
        archive[i] = {"".join(map(str, p)): list(map(str, w)) for p, w in values.items()}
    return dict(
        original_graphs=list(cases),
        details=terms,
        original_geometric=archive,
        assignments=assignments,
        signed_automorphism_checks=checks,
        completed_settings=completed.cache_info().currsize,
        local_profiles=raw.cache_info().currsize,
        before_64={k: [str(totals[k, j]) for j in range(3)] for k in RANKS},
        after_64={k: [str(Q(totals[k, j]) / 64) for j in range(3)] for k in RANKS},
    )


def assemble(
    path, emit=None, cases=CASES, layout=geometry, extra=None, previous="parallel.json", empty=()
):
    prev = json.loads((HERE / previous).read_text())
    assert sha256(path.read_bytes()).hexdigest() == prev["remaining_sha256"]
    data = physical(cases, layout, extra)
    digest = sha256()
    removed = Counter()
    remaining = Counter()
    used = set()
    residual = set()
    sparse = Counter()
    with path.open("rb") as f:
        for line in f:
            i, p, weights = json.loads(line)
            if i in cases:
                used.add(i)
                removed["representatives"] += 1
                removed["coefficients"] += len(weights)
                row = data["original_geometric"][i]["".join(map(str, p))]
                for k, w in weights:
                    for j, x in enumerate(row):
                        sparse[k, j] += Q(w) * Q(x)
            else:
                residual.add(i)
                remaining["representatives"] += 1
                remaining["coefficients"] += len(weights)
                digest.update(line)
                if emit:
                    emit.write(line)
    assert used == set(cases) - set(empty)
    assert all(not any(original.color_weights(i).values()) for i in empty)
    assert all(str(sparse[k, j]) == data["before_64"][k][j] for k in RANKS for j in range(3))
    assert len(residual) + len(used) == prev["remaining_outside_mixed"]["graphs"]
    assert all(removed[k] + remaining[k] == prev["remaining_outside_mixed"][k] for k in remaining)
    finite = {
        k: [str(Q(x) + Q(y)) for x, y in zip(prev["finite_channels"][str(k)], data["after_64"][k])]
        for k in RANKS
    }
    pending = prev["pending_including_mixed"]
    data.update(
        sparse_sha256=prev["remaining_sha256"],
        remaining_sha256=digest.hexdigest(),
        removed_sparse=dict(removed),
        remaining_outside_mixed=dict(graphs=len(residual), **remaining),
        pending_including_mixed=dict(
            graphs=pending["graphs"] - len(used),
            representatives=pending["representatives"] - removed["representatives"],
        ),
        finite_channels=finite,
        full_i6_computed=False,
    )
    return data


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("stream", type=Path)
    ap.add_argument("--emit", type=Path)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    if args.emit:
        assert args.emit.resolve() != args.stream.resolve()
        with args.emit.open("wb") as out:
            data = assemble(args.stream, out)
    else:
        data = assemble(args.stream)
    dest = HERE / "cuts.json"
    text = json.dumps(data, sort_keys=True, indent=2) + "\n"
    if args.write:
        dest.write_text(text)
    else:
        assert dest.read_text() == text
    print(
        json.dumps(
            {k: v for k, v in data.items() if k not in ("details", "original_geometric")}, indent=2
        )
    )
