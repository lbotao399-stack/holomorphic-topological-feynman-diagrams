"""Exact rational recombination, ordinary word boundaries, and odd diagonal moments."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from math import comb
from pathlib import Path
import gzip, json, sys
from flint import fmpq_poly as Poly, fmpq_mpoly_ctx
from pivot import Q
from stars import report
from calculate import digest
from plane import split, choose
from ordinary_words import labels
import integrate_z5

FILES = ["products"] + ["path" + str(i) for i in range(1, 8)]


def load(name):
    with gzip.open(name + ".plane.gz", "rt") as f:
        meta, rows = json.load(f)
    return dict(name=name, rows=len(rows), digest=digest(rows), blocks=meta), rows


def join():
    terms = Counter()
    for name in FILES:
        meta, rows = load(name)
        for v in rows:
            terms[tuple(v[:-1])] += Q(v[-1])
    return [[*k, str(v)] for k, v in sorted(terms.items()) if v]


# Expand the numerator in z at the three finite poles and at infinity.
# The resulting rows are checked by a separate polynomial identity below.
y = Poly([0, 1])


def decompose(rows):
    groups = defaultdict(Counter)
    for i, j, k, l, r, n, p, q, factor, c in rows:
        assert j == l <= 0 and r >= 0
        groups[-j, r, n, p, q, factor][i, k] += Q(c)
    result = Counter()
    for (h, r, n, p, q, f), terms in groups.items():
        a = max(0, -min(min(i, k) for i, k in terms))
        N = max(i for i, k in terms) + a
        P = [Poly([]) for _ in range(N + 1)]
        for (i, k), c in terms.items():
            P[i + a][k + a] = c

        def put(i, j, d, M, s, t):
            for x, c in enumerate(M):
                if c:
                    for b, w, u in split(x - s, -t):
                        result[i, j, b, w, d, n, p, q, f] += c * u

        for k, cap in enumerate((a, h, r)):
            x = [0, 1, y][k]
            J = [
                sum(P[i] * comb(i, m) * x ** (i - m) for i in range(m, N + 1))
                for m in range(min(N + 1, cap))
            ]
            for m in range(cap):
                poly = Poly([])
                for i, v in enumerate(J[: m + 1]):
                    for j in range(m - i + 1):
                        t = m - i - j
                        if k == 0:
                            c = (
                                (-1) ** (h + r + j + t)
                                * choose(-h, j)
                                * choose(-r, t)
                                * y ** (m - t)
                            )
                        elif k == 1:
                            c = (
                                (-1) ** (r + t)
                                * choose(-a, j)
                                * choose(-r, t)
                                * (y - 1) ** (m - t)
                            )
                        else:
                            c = (
                                choose(-a, j)
                                * choose(-h, t)
                                * y ** (m - j)
                                * (y - 1) ** (m - t)
                            )
                        poly += v * c
                if k == 0:
                    put(m - a, 0, 0, poly, a + r + m, h)
                elif k == 1:
                    put(0, m - h, 0, poly, a, h + r + m)
                else:
                    put(0, 0, r - m, poly, 2 * a + m, 2 * h + m)
        for m in range(N - a - h - r + 1):
            poly = Poly([])
            for j in range(m + 1):
                for k in range(m - j + 1):
                    poly += (
                        P[N - m + j + k]
                        * (-1) ** (j + k)
                        * choose(-h, j)
                        * choose(-r, k)
                        * y**k
                    )
            put(N - a - h - r - m, 0, 0, poly, a, h)
    return [[*k, str(c)] for k, c in sorted(result.items()) if c]


def recombine(original, parts):
    ctx = fmpq_mpoly_ctx.get(("z", "b"))
    z, b = ctx.gens()
    groups = defaultdict(lambda: defaultdict(Counter))
    for sign, rows in [(1, original), (-1, parts)]:
        for i, j, k, l, r, n, p, q, f, c in rows:
            groups[n, p, q, f][j, l, r][i, k] += sign * Q(c)
    for key, block in groups.items():
        a, d = max(0, -min(j for j, l, r in block)), max(
            0, -min(l for j, l, r in block)
        )
        e = max(r for j, l, r in block)
        h = max(0, -min(min(i, k) for v in block.values() for i, k in v))
        total = ctx.constant(0)
        for (j, l, r), terms in block.items():
            numerator = ctx.from_dict(
                {(i + h, k + h): v for (i, k), v in terms.items() if v}
            )
            total += (
                numerator * (z - 1) ** (j + a) * (b - 1) ** (l + d) * (z - b) ** (e - r)
            )
        assert not total, key
    return len(groups)


def stokes(rows, receipt):
    one = decompose(rows)
    receipt["partial_rows"] = len(one)
    receipt["polynomial_checks"] = recombine(rows, one)
    report("recombined", len(rows), len(one), receipt["polynomial_checks"])
    # Bound the temporary cache used for the few remaining divisions.
    original = integrate_z5.divisions
    integrate_z5.divisions = lru_cache(500)(original.__wrapped__)
    rem = {}
    try:
        ans = integrate_z5.integrate(one, receipt=receipt, tangent=True)
    except ArithmeticError as failure:
        detail = failure.args[0]
        if not isinstance(detail, tuple) or detail[0] != "Remaining diagonal terms":
            raise
        rem = detail[1]
        ans = Counter({t: Fraction(x) for t, x in receipt["boundary"].items()})
        for k, v in receipt["simple_poles"]:
            for t, x in labels(*k).items():
                ans[t] += Fraction(v) * x
        ans = {t: str(x) for t, x in sorted(ans.items()) if x}
    finally:
        integrate_z5.divisions = original
    assert receipt["diagonal_terms"] == len(rem)
    receipt["diagonal"] = [[list(k), v] for k, v in sorted(rem.items())]
    receipt["plain"] = ans


def clean(terms):
    return {t: str(x) for t, x in sorted(terms.items()) if x}


def moment_basis(d):
    # Use J(P)=integral F P/((z-b)b), and L=G-X^2 Y/6.
    # Keep J(Y), J(X^2 Y) and J(L) as independent unknowns until the end.
    A = Counter({k: Q(v) for k, v in d["plain"].items()})
    for (k, l, n, p, q, f), c in d["diagonal"]:
        assert n == 1 and (k, l) in [(-1, 0), (0, -1)] and f in ["", "G"]
        c = Q(c)
        if l == -1:
            c = -c
            p, q = q, p
            f = f.lower()
        if f:
            assert not p and not q
            if f == "G":
                A["J(L)"] += c
            else:
                A["J(L)"] -= c / 2
                A["z3*z3"] += 4 * c
            A["J(X^2 Y)"] += c / 6
        elif p + q == 0:
            A["z3"] += 2 * c
        elif p + q == 1:
            A["J(Y)"] += c * q
        elif p + q == 2:
            A["z5"] += c * [6, 4, 8][p]
        elif p + q == 3 and p:
            if p != 3:
                A["J(X^2 Y)"] += c
        else:
            raise ArithmeticError((p, q, f))
    d["moment_basis"] = clean(A)
    A["z4"] -= 6 * A.pop("J(Y)", 0)
    A["z6"] += Q(80, 3) * A.pop("J(L)", 0)
    v = A.pop("J(X^2 Y)", 0)
    A["z3*z3"] += 24 * v
    A["z6"] -= 40 * v
    d["channels"] = clean(A)


def part(name):
    d, rows = load(name) if name != "total" else ({"name": name}, join())
    d.update(rows=len(rows), digest=digest(rows))
    stokes(rows, d)
    moment_basis(d)
    report("solved", name, d["channels"])
    return d


def sign(channels, count=120):
    bounds = {"1": (Q(1), Q(1))}
    for s in (3, 5, 7):
        factor = Q(2 ** (s - 1), 2 ** (s - 1) - 1)
        eta = sum(
            Q((-1) ** j * comb(k, j), 2 ** (k + 1) * (j + 1) ** s)
            for k in range(count)
            for j in range(k + 1)
        )
        bounds["z" + str(s)] = (factor * eta, factor * (eta + Q(1, 2**count)))
    bounds["z3*z3"] = tuple(x * x for x in bounds["z3"])
    lo, hi = [
        10**28 * sum(extreme(Q(c) * t for t in bounds[k]) for k, c in channels.items())
        for extreme in (min, max)
    ]
    floor = lo.floor()
    assert floor < lo < hi < floor + 1 < 0
    return str(floor)


def results():
    records = [
        json.loads(Path(name + ".words.json").read_text()) for name in FILES + ["total"]
    ]
    total = records.pop()
    assert total["moment_basis"] == total["channels"]
    assert set(total["channels"]) == {"1", "z3", "z3*z3", "z5", "z7"}
    assert total["rows"] == len(join()) and total["digest"] == digest(join())
    for field in ["moment_basis", "channels"]:
        sums = Counter()
        for name, d in zip(FILES, records):
            meta, _ = load(name)
            assert all(meta[k] == d[k] for k in meta)
            for t, x in d[field].items():
                sums[t] += Q(x)
        assert clean(sums) == total[field]

    def brief(d):
        return {
            k: d[k]
            for k in [
                "name",
                "rows",
                "digest",
                "polynomial_checks",
                "partial_rows",
                "diagonal_terms",
                "moment_basis",
                "channels",
            ]
        } | {"word_digest": digest(d)}

    return dict(
        pivot=json.loads(Path("pivot.json").read_text()),
        bridges=json.loads(Path("bridges.json").read_text()),
        parts=[brief(x) for x in records],
        total=brief(total),
        floor_at_10_28=sign(total["channels"]),
    )


if __name__ == "__main__":
    if len(sys.argv) == 1:
        print(json.dumps(results(), indent=1))
    else:
        (name,) = sys.argv[1:]
        assert name in FILES + ["total"]
        d = part(name)
        target = Path(name + ".words.json")
        tmp = target.with_suffix(".tmp")
        tmp.write_text(json.dumps(d, indent=1) + "\n")
        tmp.replace(target)
