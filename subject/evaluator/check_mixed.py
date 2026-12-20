"""Mixed domain checks. Run in subject/evaluator, with the usual dependencies."""

import random
from fractions import Fraction as F
from math import factorial

import evaluate as api

cb = api._boundary_module()
replay = api._load_foundation(
    "mixed_test_data", api.REPO / "subject/foundations/unified/check_unified.py"
)


def request(
    edges,
    dirs,
    domain="local",
    word=None,
    t=None,
    part="real",
    exterior=(),
    limits=None,
):
    h = sum(d["kind"] == "hol" for d in dirs)
    mixed = {"domain": domain, "directions": dirs}
    if domain == "fibre":
        mixed.update(t=t)
    else:
        mixed.update(part=part, exterior=exterior)
    return {
        "edges": edges,
        "H": h,
        "T": len(dirs) - h,
        "lam": None,
        "word": word,
        "mixed": mixed,
        "cutoffs": limits,
    }


def random_fibres():
    rng = random.Random(3007)
    nonzero = slots = walls = 0
    for h, t in replay.PAIRS:
        for _ in range(2):
            nv, edges, times, dirs, words, _, bd = replay.random_mixed(
                rng, h, t, Nmax=4
            )
            word = {(e, a): p for a, row in words.items() for e, p in row.items()}
            kw = request(edges, dirs, "fibre", word, times)
            r = api.evaluate(**kw)
            reference = replay.formula_mixed(nv, edges, times, dirs, words)[0]
            other = replay.route2_mixed(nv, edges, times, dirs, words)[0]
            assert r.value == reference == other
            nonzero += bool(reference)
            walls += len(bd)
            slots += sum(word.values())
            assert api.cost_estimate(**kw)["route"] == r.method
    print(
        "random fibres",
        2 * len(replay.PAIRS),
        "nonzero",
        nonzero,
        "words",
        slots,
        "walls",
        walls,
    )


def real_fibres():
    """Generate the word by moving the *source* in the old, wordless formula.
    The extra fixed-position phase and all contractions with dt are tested.
    """
    from htk.linalg import inverse

    Q = cb.QI
    edges = [(0, 1), (2, 1), (0, 2), (1, 3)]
    fixed = {2: F(-2, 3), 3: F(1, 5)}
    times = (F(2), F(1), F(3), F(4))
    source = {0: F(2, 3), 1: F(-3, 7)}
    # Full-line direction with two free and two fixed vertices.
    count = coeffs = 0
    for edge in range(4):
        a, b = edges[edge]
        shifted = []
        for z in range(3):
            delta = F(z, times[edge])
            src = {
                v: c + delta * (int(a == v) - int(b == v)) for v, c in source.items()
            }
            d = {"kind": "real", "fixed": fixed, "source": src}
            form = cb.formula_total(4, edges, times, [d])[0]
            (((u, p), row),) = form.items()
            shifted.append(
                (
                    u,
                    p + cb.I_UNIT * 2 * delta * (fixed.get(a, 0) - fixed.get(b, 0)),
                    row,
                )
            )
        key = shifted[0][:2]
        quadratic = (shifted[2][1] - 2 * shifted[1][1] + key[1]) / 2
        linear = shifted[1][1] - key[1] - quadratic
        exp = [Q(1)]
        for power in range(1, 7):
            exp.append(
                (linear * exp[-1] + (2 * quadratic * exp[-2] if power >= 2 else 0))
                / power
            )
        masks = set().union(*(r for _, _, r in shifted))
        mat = inverse([[i**j for j in range(3)] for i in range(3)])
        for power in range(1, 7):
            target = {}
            for m in masks:
                poly = [
                    sum(
                        (
                            x * r.get(m, 0)
                            for x, (_, _, r) in zip(row, shifted, strict=True)
                        ),
                        Q(0),
                    )
                    for row in mat
                ]
                c = sum(
                    (exp[power - i] * v for i, v in enumerate(poly) if i <= power), Q(0)
                )
                coeff = (
                    c
                    * factorial(power)
                    / Q(2**power)
                    * [Q(1), -cb.I_UNIT, Q(-1), cb.I_UNIT][power % 4]
                )
                if coeff:
                    target[m] = coeff
            dirs = [{"kind": "real", "fixed": fixed, "source": source}]
            kw = request(edges, dirs, "fibre", {(edge, 0): power}, times)
            assert target and api.evaluate(**kw).value == {key: target}
            count += 1
            coeffs += len(target)
    print("direct Fourier derivatives", count, "nonzero exterior entries", coeffs)


def tight(kw, lo, hi=None, width=F(1, 10**10)):
    if hi is None:
        hi = lo
    result = api.evaluate(**kw, width=width)
    a, b = result.interval
    assert a <= lo <= hi <= b and b - a <= width, (a, b, lo, hi)
    level = result.evidence["enclosure"]["level"]
    cost = api.cost_estimate(**kw, level=level)
    assert cost["route"] == result.method
    assert cost["bound"]["series_cells"] >= result.evidence["enclosure"]["cells"]
    return result


def log_bound(x):
    z = (x - 1) / (x + 1)
    assert 0 < z < 1
    val = sum(2 * z ** (2 * k + 1) / (2 * k + 1) for k in range(35))
    return val, val + 2 * z**71 / (71 * (1 - z * z))


def theta():
    # Machin's identity, consecutive partial sums of the arctangent.
    def atan(m, n):
        return sum(F((-1) ** i, (2 * i + 1) * m ** (2 * i + 1)) for i in range(n))

    lo = 16 * atan(5, 10) - 4 * atan(239, 11)
    hi = 16 * atan(5, 11) - 4 * atan(239, 10)
    kw = request([(0, 1)] * 3, [{"kind": "real", "fixed": {1: 0}}])
    r = tight(kw, lo, hi, width=F(1, 1000))
    assert r.evidence["charts"] == 6
    print("real two-loop theta encloses pi, charts", r.evidence["charts"])


def analytic():
    edges = [(0, 1), (1, 2)]
    hol = {"kind": "hol", "fixed": {0: (0, 0), 2: (0, 0)}, "source": {1: 1}}
    real = {"kind": "real", "fixed": {2: 0}}
    dirs = [hol, real]
    tight(request(edges, dirs), -1)
    tight(request(edges, dirs, word={(0, 0): 3, (1, 0): 2}), F(1, 60))
    tight(request(edges, [dict(hol, anti={1: 2}), dict(real, source={1: 3})]), -1)
    for eta in [-1, 1]:
        boundary = [
            {"kind": "hol", "fixed": {1: (0, 0)}, "source": {0: 1}},
            {"kind": "real", "eta": eta},
        ]
        tight(request([(0, 1), (1, 0)], boundary), F(-eta, 2))
    for domain, den, x in [("uv", 2, F(4, 3)), ("ir", 4, F(3, 2))]:
        args = request(edges, dirs, domain, {(0, 1): 2}, limits=(1, 2))
        lo, hi = log_bound(x)
        result = tight(args, -hi / den, -lo / den)
        assert result.interval[1] < 0
        print(
            domain,
            "tree square logarithm denominator",
            den,
            "argument",
            x,
            "level",
            result.evidence["enclosure"]["level"],
        )

    # A fixed position on a complex line leaves a one-form. The dt coefficient
    # is independent of the chosen orientation of the exterior labels.
    for s in (1, -1):
        h = {"kind": "hol", "fixed": {0: (s, s), 1: (0, 0)}}
        # -s t^-2 exp(-1/t); at endpoints 1 and 2, exp(-1)-exp(-1/2).
        kw = request([(0, 1)], [h], "box", limits=(1, 2))
        centers = []
        for r in [F(1), F(1, 2)]:
            centers.append(sum((-r) ** i / factorial(i) for i in range(30)))
        c = s * (centers[0] - centers[1])
        tight(kw, c - F(2, factorial(30)), c + F(2, factorial(30)))
    # One explicit fixed exterior differential coupled to a holomorphic
    # heat edge by wedge multiplication, phase from the real source.
    h = {"kind": "hol", "fixed": {0: (0, 0), 1: (0, 0)}}
    d = {"kind": "real", "fixed": {1: 0}, "source": {0: F(1, 2)}}
    kw = request(
        [(0, 1)],
        [d, h],
        "uv",
        {(0, 0): 1},
        part="imag",
        exterior=[(1, 0)],
        limits=(1, 2),
    )
    center = sum((-F(1, 4)) ** i / factorial(i) for i in range(20)) / 2
    tight(kw, center, center + F(1, factorial(20)))
    for k in [0, 1, 2, 3, 4, 8, 12]:
        dirs = [real | {"fixed": {1: 0}}]
        kw = request([(0, 1)], dirs, "uv", {(0, 0): 2 * k}, limits=(1, 2))
        tight(kw, F(factorial(2 * k), 4**k * factorial(k)))
    print(
        "local, source specialization, both wall signs, finite boxes, imaginary part, powers through 24: pass"
    )


def boundary_words():
    q = cb.QI
    # Direct half-line integration. For the free tail with eta=+1
    # the odd projected source is i sin(2 k x). The cosine derivative
    # gives i k exp(-k^2 t), with no leftover boundary factor.
    edge = [(0, 1)]
    k = F(3, 2)
    d = {"kind": "real", "fixed": {1: 0}, "source": {0: k}, "eta": 1}
    for j in range(9):
        kw = request(edge, [d], "fibre", {(0, 0): j}, (2,))
        real = imag = F(0)
        for m in range(j // 2 + 1):
            u = j - 2 * m
            coeff = (
                F(factorial(j), factorial(m) * factorial(u) * 8**m)
                * k**u
                * (-1) ** (u // 2)
            )
            if u % 2:
                imag += coeff
            else:
                real += coeff
        result = api.evaluate(**kw)
        val = result.as_sympy()
        import sympy as sp

        assert (
            sp.simplify(
                val
                - (sp.Rational(real) + sp.I * sp.Rational(imag))
                * sp.exp(-2 * sp.Rational(k) ** 2)
            )
            == 0
        )
        # For the free head and eta=-1 the image is even in the signed
        # difference at odd j and cancels before integration.
        kw["edges"] = [(1, 0)]
        d["eta"] = -1
        r = api.evaluate(**kw)
        assert sp.simplify(r.as_sympy() + (0 if j % 2 else val)) == 0
        d["eta"] = 1
    # One of two parallel currents contracts with the dt insertion.
    # Both contribute the same covariance. Omitting it gives zero.
    for times in [(1, 2), (3, 4), (5, 9)]:
        a, b = times
        kw = request(
            [(0, 1), (0, 1)],
            [{"kind": "real", "fixed": {1: 0}}],
            "fibre",
            [(0, 0)],
            times,
        )
        result = api.evaluate(**kw)
        assert result.value == {
            ((a + b,), q(0)): {1: q(F(b, 2 * a * (a + b))), 2: q(F(-1, 2 * (a + b)))}
        }
    print("wall projection j=0..8 in both orientations, three cross-contractions: pass")


def invalid():
    edges = [(0, 1), (1, 2)]
    dirs = [
        {"kind": "hol", "fixed": {0: (0, 0), 2: (0, 0)}, "source": {1: 1}},
        {"kind": "real", "fixed": {2: 0}},
    ]
    kw = request(edges, dirs)
    errors = [
        kw | {"word": [(0, 1)]},
        kw | {"word": [(1, 3)]},
        kw | {"word": {(1, 0): -1}},
        kw | {"lam": [[1], [2]]},
        kw | {"cutoffs": (1, 2)},
        kw | {"width": 0},
        request(edges, dirs, "bad"),
        request(edges, dirs, "box", limits=(1, 2)),
        request(edges, dirs, "uv", limits=(1, 1)),
        request(edges, dirs, "fibre", t=(1, 0)),
        request(edges, dirs, "local", part="bad"),
        request(edges, dirs, exterior=[(1, 0)]),
        request(edges, dirs, exterior=[(1, 2), (1, 2)]),
        request(edges, [dirs[0], {"kind": "real", "fixed": {1: 1}}]),
        request(edges, [dirs[0], {"kind": "real", "fixed": {1: 0}, "source": {1: 1}}]),
        request(edges, [dirs[0], {"kind": "real", "fixed": {"2": 0}}]),
        request(edges, [{"kind": "hol", "fixed": {0: (0, 0), 1: (0, 0)}}, dirs[1]]),
    ]
    for case in errors:
        for method in (api.evaluate, api.cost_estimate):
            try:
                # The coefficient bound is still meaningful for a graph
                # failing (MA). The actual subset test is part of evaluation.
                method(**case)
            except (ValueError, TypeError, api.UnsupportedCase):
                continue
            assert method == api.cost_estimate and case is errors[-1], case
    try:
        api.evaluate(**kw, width=F(1, 100), max_cells=1)
    except ArithmeticError as e:
        assert "budget" in str(e)
    else:
        raise AssertionError
    print("invalid inputs", len(errors), "and cell-budget rejection: pass")


if __name__ == "__main__":
    random_fibres()
    real_fibres()
    analytic()
    theta()
    boundary_words()
    invalid()
