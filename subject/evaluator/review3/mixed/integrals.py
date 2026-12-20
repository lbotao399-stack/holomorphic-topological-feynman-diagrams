"""Check certified intervals against separate algebraic or rational proofs."""

from fractions import Fraction as F
from math import comb, factorial, prod

from forms import api, request


def enclose(name, data, center, error=0, width=F(1, 10**7)):
    result = api.evaluate(**data, width=width)
    lo, hi = result.interval
    assert lo <= center - error <= center + error <= hi and hi - lo <= width, (
        name,
        float(lo),
        float(hi),
        float(center),
    )
    meta = result.evidence["enclosure"]
    level = meta["level"]
    cost = api.cost_estimate(**data, level=level)["bound"]
    charts = len(result.series.charts)
    assert charts <= cost["charts"]
    assert meta["cells"] == charts * (level + 1) <= cost["series_cells"]
    assert all(len(chart.exponents) == cost["dimension"] for chart in result.series.charts)
    # The previous level must have failed the requested error test.
    for j in sorted({0, 1, 2, max(0, level - 1)}):
        interval = result.series.interval(j)
        assert interval.lower <= center - error <= center + error <= interval.upper
        if j == level - 1:
            assert interval.upper - interval.lower > width
    try:
        result.series.interval(level, max_cells=meta["cells"] - 1)
    except ArithmeticError:
        pass
    else:
        raise AssertionError("cell limit ignored")
    print(f"{name}: charts {charts}, level {level}, width <= {width}")


def local():
    # Parallel edges, all but one current fraction used as simplex coordinates.
    for signs, powers in [((1, -1), (2, 1)), ((1, -1, 1), (1, 1, 0))]:
        n, m = len(signs), sum(powers)
        edges = [(0, 1) if s == 1 else (1, 0) for s in signs]
        d = {"kind": "hol", "fixed": {1: (0, 0)}, "source": {0: F(2, 3)}, "anti": {0: (1, 2)}}
        word = {(e, 0): p for e, p in enumerate(powers)}
        expected = (-1) ** (n - 1) * F(2, 3) ** (n - 1 + m) / factorial(n - 1 + m)
        expected *= prod(s ** (1 + p) * factorial(p) for s, p in zip(signs, powers, strict=True))
        enclose(
            f"parallel {n}",
            request(edges, [d], "local", word=word),
            expected,
            width=abs(expected) / 10,
        )
    # Two overlapping fixed intervals. Set t1=1. Two beta integrals remain.
    edges = [(0, 1), (1, 2), (2, 3)]
    h0 = {"kind": "hol", "fixed": {0: (0, 0), 2: (0, 0)}, "source": {1: 1}, "anti": {3: 2}}
    h1 = {"kind": "hol", "fixed": {1: (0, 0), 3: (0, 0)}, "source": {2: (0, 1)}}
    real = {"kind": "real", "fixed": {3: 0}, "source": {1: 3, 2: 1}}
    word = {(0, 0): 1, (1, 1): 1}
    kw = request(edges, [h0, h1, real], "local", word=word)
    # (-1) from the orientation, (-1)^2 from the two currents, i^2=-1.
    enclose("overlapping defects", kw, F(1, 4), width=F(1, 40))


def wall_star():
    # One free real vertex and three distinct fixed vertices. One edge
    # is incoming with eta=-1. The two outgoing edges have eta=+1.
    data = request(
        [(1, 0), (0, 2), (0, 3)],
        [{"kind": "real", "fixed": {1: 0, 2: 0, 3: 0}, "eta": (-1, 1, 1), "source": {0: 2}}],
        "local",
    )
    # atan(1/2)+atan(1/3)=pi/4. Twelve alternating terms bound -4*pi.
    center = -16 * sum(
        F((-1) ** j, (2 * j + 1) * m ** (2 * j + 1)) for j in range(12) for m in (2, 3)
    )
    error = 16 * sum(F(1, 25 * m**25) for m in (2, 3))
    enclose("real wall star", data, center, error, width=F(1, 4))


def log_ratio(x):
    # log x = 2 atanh((x-1)/(x+1)), bounded by a geometric tail.
    u = (x - 1) / (x + 1)
    assert 0 < u < F(1, 4)
    center = 2 * sum(u ** (2 * j + 1) / (2 * j + 1) for j in range(14))
    return center, 2 * u**29 / (29 * (1 - u**2))


def sections():
    edges = [(0, 1), (1, 2)]
    hol = {"kind": "hol", "fixed": {2: (0, 0), 0: (0, 0)}, "source": {1: (2, 1)}}
    real = {"kind": "real", "fixed": {2: 0}}
    extra = {"kind": "hol", "fixed": {2: (0, 0), 0: (0, 0)}}
    for domain, a in (("uv", F(2)), ("ir", F(3))):
        for n, part in ((1, "imag"), (2, "real")):
            kw = request(
                edges,
                [hol, real] + [extra] * n,
                domain,
                word={(0, 1): 2, (1, 1): 2},
                part=part,
                exterior=[(3, 2), (2, 0)] if n == 2 else [(2, 0)],
                limits=(2, 3),
            )
            # Integral of 1/(t*(a+t)^(2+n)), including both faces.
            log, err = log_ratio(3 * (a + 2) / (2 * (a + 3)))
            center = log + sum(
                ((a / (a + 3)) ** j - (a / (a + 2)) ** j) / j for j in range(1, 2 + n)
            )
            factor = (1 if n == 2 else F(-1, 2)) / a ** (2 + n)
            enclose(
                f"{domain} exterior {n}", kw, factor * center, abs(factor) * err, width=F(1, 10**9)
            )


def box_value(eta, part):
    # x=1/sqrt(t), 1/2 <= x <= 1. The real exponential argument has
    # absolute value <= 13/16. Integrate all Laurent monomials exactly.
    def integral(j):
        return (1 - F(1, 2) ** (2 * j + 1)) / (2 * j + 1)

    k = F(1, 4)
    val = F(0)
    for d, sign in [(F(1, 4), 1), (F(3, 4), eta)]:
        for m in range(21):
            for j in range(m + 1):
                coeff = F((-1) ** m * comb(m, j), factorial(m)) * d ** (2 * j) * k ** (2 * (m - j))
                power = 3 + 2 * j - m
                val += 2 * sign * d**3 * coeff * (integral(power + 1) / 2 - k * k * integral(power))
    shift = int(part == "imag")
    trig = sum((-1) ** j * k ** (2 * j + shift) / factorial(2 * j + shift) for j in range(11))
    # Each alternating remainder is <= 1/21! and each exact factor
    # has absolute value <= 1. Four such units also cover the cross term.
    return val * trig, F(4, factorial(21))


def boxes():
    for part, eta in [("real", 1), ("imag", -1)]:
        wall = {"kind": "real", "fixed": {0: F(1, 2), 1: F(1, 4)}, "eta": eta}
        tree = {"kind": "real", "fixed": {1: F(1, 2)}, "source": {0: F(1, 4)}}
        ext = {"kind": "hol", "fixed": {0: (0, 0), 1: (0, 0)}}
        kw = request(
            [(0, 1)],
            [wall, tree, ext],
            "box",
            word={(0, 0): 2, (0, 1): 2},
            part=part,
            exterior=[(2, 0)],
            limits=(1, 4),
        )
        enclose(f"wall box {part}", kw, *box_value(eta, part))


def nonsquare():
    kw = request(
        [(0, 1)], [{"kind": "real", "fixed": {0: 0, 1: 0}}], "uv", limits=(2, 3), exterior=[(0, 0)]
    )
    result = api.evaluate(**kw, width=F(1, 10**10))
    lo, hi = result.interval
    assert 0 < lo and lo**2 < F(1, 2) < hi**2 and hi - lo <= F(1, 10**10)
    assert result.series.interval(0).upper > result.series.interval(0).lower
    print("nonsquare constant denominator: positive tail, squared interval contains 1/2")


if __name__ == "__main__":
    local()
    wall_star()
    sections()
    boxes()
    nonsquare()
