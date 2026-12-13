"""The twenty exact all-input period coordinates at sixth order."""

from collections import defaultdict
from fractions import Fraction as F
import json
from math import comb
from pathlib import Path

from flint import fmpq, fmpq_mpoly_ctx
import sympy as sp

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
CTX = fmpq_mpoly_ctx.get(("rank", "pi2", "u", "v", "w"))
N, t, u, v, w = CTX.gens()
x, y, z = (v - w) / 2, (u + w) / 2, (v - u) / 2
VARS = (u, v, w)
SLOTS = range(1, 4)


def load(name):
    return json.loads((BASE / name).read_text())


def read_poly(p):
    a, b = sp.symbols("N pi2")
    return sum(
        fmpq(str(r)) * N**i * t**j
        for (i, j), r in sp.Poly(sp.sympify(p, locals={"N": a, "pi2": b}), a, b).terms()
    )


fifth = load("../order-five/assembly.json")
a2 = -(N**2) / 4
k2 = -(3 * N**2 + 10) / 20
k3 = -(2 * N**2 + 5) / 30
k4 = (
    CTX.constant(fmpq(1, 24))
    + N**2 * (fmpq(1102559, 5443200) - 35701 * t / 1935360)
    + N**4 * (fmpq(4216, 212625) - 130727 * t / 92897280)
)
k5 = read_poly(fifth["i5_divided_by_a_epsilon_pi_nu_squared"])
brackets = {(0, 1): x, (0, 2): y, (1, 2): z, (0, 3): -x - y, (1, 3): x - z, (2, 3): y + z}


def empty():
    return {(i, r): CTX.constant(0) for i in SLOTS for r in (0, 1)}


def theta():
    weights = {"4": k4, "3+1": a2 * k3, "2+2": k2**2, "2+1+1": a2 * k2, "1+1+1+1": a2**2}
    data = load("degree_4.json")["total"]
    assert set(weights) == set(data)
    q, r = empty(), empty()
    n = 0
    for part, scale in weights.items():
        for trace, d, (i, j, k), a, b in data[part]["coefficients"]:
            assert i + j + k == 6
            n += 1
            factor = scale * N**d if d >= 0 else scale // N ** (-d)
            if d < 0:
                assert factor * N ** (-d) == scale
            term = factor * fmpq(a, b) * x**i * y**j * z**k
            if len(trace) == 1:
                t0, t1, t2, t3 = trace[0]
                assert t0 == 0 and sorted(trace[0]) == list(range(4))
                table = q if t1 < t3 else r
                table[t2, 0] += term
            else:
                assert len(trace) == 2 and trace[0][0] == 0
                q[trace[0][1], 1] += term
    for m in SLOTS:
        assert q[m, 0] == r[m, 0]
    assert n == 1548
    return q


def tree(i):
    # Pair orders i,6-i, including equal-pair factor. The CE differential is -tree(0).
    q = empty()
    sign = -1 if i % 2 == 0 else 1
    for b in SLOTS:
        c, d = [j for j in SLOTS if j != b]
        a = brackets[0, b]
        e = brackets[c, d]
        weight = (-1) ** (b + 1) * (a**i * e ** (6 - i) + a ** (6 - i) * e**i)
        if i == 3:
            weight = weight / 2
        # Words 0bcd,0bdc and their reversals. Opposite pairs are 0c and 0d.
        q[c, 0] += weight
        q[d, 0] += sign * weight
        if i % 2:
            q[b, 1] -= 4 * weight  # The overall division by N is applied later.
    return q


def scaled_tree(i, k):
    return {(a, b): q * (k if b == 0 else k // N) for (a, b), q in tree(i).items()}


def detector(q):
    a = q[2, 0]
    return a.subs({"u": 3, "v": 1, "w": -1})


def known():
    pairs = theta()
    assert detector(pairs) == read_poly(load("degree_4.json")["normalized_known_theta_detector"])
    ts = empty()
    for i, k, expected in [(1, a2 * k5, 34), (2, k2 * k4, -20), (3, a2 * k3**2, 8)]:
        assert detector(tree(i)) == expected
        if i % 2:
            assert k == N * (k // N)
        for key, value in scaled_tree(i, k).items():
            ts[key] += value
    assert detector(ts) == read_poly(
        fifth["order_six_complete_tree_detector_divided_by_epsilon_pi_nu_cubed"]
    )
    differential = {k: -h for k, h in tree(0).items()}
    assert detector(differential) == 64
    h = {k: pairs[k] + ts[k] for k in ts}
    assert detector(h) == 64 * read_poly(
        fifth["order_six_tree_plus_theta_detector_divided_by_64_epsilon_pi_nu_cubed"]
    )
    return differential, h


def basis(j):
    a, b, c = (VARS[k % 3] ** 2 for k in range(j - 1, j + 2))
    X = b**3 - c**3
    Y = a * (b**2 - c**2)
    Z = a**2 * (b - c)
    T = b * c * (b - c)
    return (-(X + 15 * Y + 15 * Z) / 32, Y + Z, Y + T, Y - Z - T)


def components(f):
    # Solve the representative row, then verify every matching and trace.
    by = defaultdict(lambda: CTX.constant(0))
    out = {}
    for b in range(2):
        for powers, val in f[1, b].to_dict().items():
            d, j, i, k, l = map(int, powers)
            assert 0 <= d <= 6 and d % 2 == b and j in (0, 1)
            assert i + k + l == 6 and i % 2 == k % 2 == l % 2 == 0
            by[d, i // 2, k // 2, l // 2] += val * t**j
        for d in range(b, 7, 2):
            factor = -32 * by[d, 0, 3, 0]
            Y = by[d, 1, 2, 0] + 15 * factor / 32
            Z = by[d, 2, 1, 0] + 15 * factor / 32
            T = by[d, 0, 2, 1]
            det = (Y - Z - T) / 3
            out[d] = (factor, Z + det, T + det, det)
    for (m, b), a in f.items():
        assert a == sum(N**d * sum(c * v for c, v in zip(out[d], basis(m))) for d in range(b, 7, 2))
    assert out[0][3] == 0 and out[1][3] == 6 * out[2][3]
    assert all(out[1][j] == -out[0][j] for j in (0, 1, 2))
    return out


def ratio(p):
    return [str(p.to_dict().get((0, j, 0, 0, 0), 0)) for j in (0, 1)]


def signs(out):
    def series(k, n):
        return sum((F((-1) ** j, k ** (2 * j + 1) * (2 * j + 1)) for j in range(n)), F(0))

    lo = (16 * series(5, 10) - 4 * series(239, 11)) ** 2
    hi = (16 * series(5, 11) - 4 * series(239, 10)) ** 2
    assert F(98696044, 10**7) < lo < hi < F(98696045, 10**7)
    A = sum(N**j * out[j][3] for j in (0, 2, 4, 6))
    B = sum(N**j * out[j][3] for j in (1, 3, 5))

    def positive(poly, base, degree=0):
        lower = []
        for i in range(degree + 1):
            ends = []
            for bound in (lo, hi):
                q = sum(
                    F(str(c)) * bound ** int(j) * comb(int(k), i) * base ** (int(k) - i)
                    for (k, j, *_), c in poly.to_dict().items()
                    if k >= i
                )
                ends.append(q)
            assert min(ends) > 0
            lower.append(int(min(ends) * 10**12))
        assert all(lower)
        return lower

    for n in range(2, 6):
        positive(-A, n)
        positive(2 * (N - 1) * A + N * B, n)
    tests = [(-A, 6), (2 * A + (N - 1) * B, 6), (-2 * A * (N * N - 3 * N + 3) - N * (N - 1) * B, 8)]
    assert all(max(k for (k, *_) in p.to_dict()) == d for p, d in tests)
    lower = [positive(p, 6, d) for p, d in tests]
    # The exceptional trace ratio is transcendental at every integer rank.
    a, b = A.subs({"pi2": 0}), B.subs({"pi2": 0})
    formula = (
        4428318172090626 * N**6
        + 24969420873571309 * N**4
        - 122648502969267600 * N**2
        + 134268161332032000
    )
    assert (A * b - a * B) * 13341352737444420648960000 == t * N**5 * formula
    m = sp.Symbol("m")
    coeffs = list(
        reversed(
            sp.Poly(
                4428318172090626 * (m + 4) ** 3
                + 24969420873571309 * (m + 4) ** 2
                - 122648502969267600 * (m + 4)
                + 134268161332032000,
                m,
            ).all_coeffs()
        )
    )
    assert all(c > 0 for c in coeffs)
    return dict(
        small_ranks=[2, 3, 4, 5],
        shift=6,
        scaled_lower_bounds=lower,
        trace_ratio_numerator=list(map(int, coeffs)),
    )


def solve():
    differential, known_part = known()
    for m in SLOTS:
        assert differential[m, 0] == basis(m)[0] and differential[m, 1] == 0
    determined = {k: -known_part[k] - differential[k] / 720 for k in differential}
    out = components(determined)
    # Check a separate consequence at the determining input.
    four = load("quadratic/assembly.json")["four_loop_divided_by_epsilon_pi_nu_cubed"]
    four0 = sum(fmpq(c) * t**k for k, c in enumerate(four["0"]))
    bare0 = detector(determined).subs({"rank": 0}) - four0
    assert bare0 == read_poly("-330357414695983/7945938000000+2998089548227*pi2/711659520000")
    for j in (0, 1, 2, 3):
        a = basis(2)[j].subs({"u": 3, "v": 1, "w": -1})
        assert a == [64, -88, -152, 0][j]
    return dict(
        columns=["differential", "Y+Z", "Y+T", "Y-Z-T"],
        coefficient_pair=["rational", "pi^2"],
        add_unknown_to_column_zero=[2, 4, 6],
        independent_determined_coordinates=20,
        rows=[[ratio(c) for c in out[d]] for d in range(7)],
        bare_detector_constant=ratio(bare0),
        signs=signs(out),
    )


if __name__ == "__main__":
    print(json.dumps(solve(), indent=2))
