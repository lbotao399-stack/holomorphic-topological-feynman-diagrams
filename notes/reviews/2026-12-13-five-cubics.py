"""Exact manuscript checks using the individual graph data and direct matrix contractions."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
import gzip
import json

import numpy as np
import sympy as s
from sympy import Rational as Q

BASE = Path(__file__).resolve().parents[2] / "explore/five-d-cs-costello"
FIVE = BASE / "order-five"
SIX = BASE / "order-six"
N, P, x, y, z = s.symbols("N pi2 x y z")
CYCLIC = {x: 1, y: 1, z: -1}
k2 = -Q(1, 2) - 3 * N**2 / 20
k3 = -Q(1, 6) - N**2 / 15
k4 = (
    Q(1, 24)
    + N**2 * (Q(1102559, 5443200) - 35701 * P / 1935360)
    + N**4 * (Q(4216, 212625) - 130727 * P / 92897280)
)


def read(f):
    return json.loads(f.read_bytes())


def power_checks():
    counts = Counter()
    margins = Counter()
    terms = 0
    for i in range(50):
        fname = f"graph{i:02d}.json"
        gz = (FIVE / "numerators" / (fname + ".gz")).read_bytes()
        data = json.loads(gzip.decompress(gz))
        values = read(FIVE / "values" / fname)
        assert sha256(gz).hexdigest() == values["original_numerator_sha256"]
        assert data["graph"] == values["graph"] == i
        assert data["all_original_marked_vertices"] == list(range(10))
        assert data["pole"] == "13/2"
        modes = data["mode_receipts"]
        counts["modes"] += len(modes)
        counts["nonzero"] += sum(any(m["terms"]) for m in modes)
        counts["before"] += sum(sum(m["terms"]) for m in modes)
        # Every edge adding no new connectivity makes one independent cycle.
        cuts = []
        cycles = []
        for mask in range(1, 511):
            labels = list(range(6))
            h = 0
            flags = [(mask >> j) & 1 for j in range(9)]
            for (a, b), take in zip(data["edges"], flags, strict=True):
                if take:
                    u, v = labels[a], labels[b]
                    h += int(u == v)
                    labels = [u if y == v else y for y in labels]
            cuts.append(flags)
            cycles.append(h)
        cuts = np.array(cuts, dtype=np.int16).T
        cycles = np.array(cycles, dtype=np.int16)
        for table in data["coefficients"]:
            powers = np.array([t for t, w in table["terms"] if w], dtype=np.int16)
            if not len(powers):
                continue
            assert len(powers) == len(table["terms"])
            counts["collected"] += len(powers)
            assert np.min(powers) >= 0 and np.max(powers) <= 3
            assert np.all(powers.sum(axis=1) == 13)
            powers += np.array(data["chain_degrees"], dtype=np.int16) + 1
            assert np.all(powers.sum(axis=1) == 26)
            for j in range(0, len(powers), 4096):
                diff = 2 * powers[j : j + 4096] @ cuts - 13 * cycles
                assert np.min(diff) > 0
                margins.update(map(int, diff.min(axis=1)))
        assert values["normalized_pi_channels"] == ["pi^2", "pi^4"]
        terms += sum(
            N ** int(d) * (Q(a) + Q(b) * P) for d, (a, b) in values["color_rank_values"].items()
        )
    assert counts == dict(modes=532, nonzero=432, before=3570572, collected=418530)
    return s.expand(terms), dict(counts=counts, twice_minimum_margin=dict(sorted(margins.items())))


def elementary(i, j):
    u = s.zeros(4)
    u[i, j] = 1
    return u


def test(m=2, double=False):
    j, k = [v for v in (1, 2, 3) if v != m]
    w = (0, m, j, k) if double else (0, j, m, k)
    arr = [None] * 4
    for i, b in enumerate(w):
        arr[b] = elementary(i, (i ^ 1) if double else (i + 1) % 4)
    return arr


def theta(part, inputs):
    val = 0
    for traces, power, (a, b, c), num, den in part["coefficients"]:
        t = s.Integer(1)
        for labels in traces:
            u = s.eye(4)
            for i in labels:
                u = u * inputs[i]
            t *= s.trace(u)
        if t:
            val += Q(num, den) * t * N**power * x**a * y**b * z**c
    return val


def tree(a, b, inp):
    total = 0

    def combine(i, j, l):
        return inp[i] * inp[j] - (-1) ** l * inp[j] * inp[i]

    for m, (u, v) in enumerate(((x, y + z), (y, x - z), (-x - y, z)), 1):
        j, k = [t for t in range(1, 4) if t != m]
        for l, r in sorted({(a, b), (b, a)}):
            X = combine(0, m, l)
            Y = combine(j, k, r)
            total += (-1) ** (m + 1) * u**l * v**r * (s.trace(X * Y) - s.trace(X) * s.trace(Y) / N)
    return s.expand(total)


def fifth(four):
    data = read(FIVE / "known_terms.json")["total"]
    inp = test()
    trees = [tree(a, 5 - a, inp).subs(CYCLIC) for a in (1, 2)]
    assert trees == [14, -4]
    th = [theta(data[label], inp).subs(CYCLIC) for label in ("3", "2+1", "1+1+1")]
    assert th == [-557 * N**2 / 3960, -8821 * N**2 / 249480, 6101 * N**2 / 249480 - Q(5491, 20790)]
    k = s.expand(
        (trees[0] * k4 + trees[1] * k2 * k3 + th[0] * k3 + th[1] * k2 - th[2] * N**2 / 4 + four)
        / 30
    )
    assert k == s.expand(
        Q(1, 120)
        + N**2 * (64649 * P / 21288960 - Q(98477, 3991680))
        + N**4 * (Q(53281, 3402000) - 130727 * P / 92897280)
    )
    return k, dict(
        trees=list(map(str, trees)), theta=list(map(str, th)), four=str(four), fifth=str(k)
    )


def odd_log(k5):
    # Extract the odd coefficients of log F from F' = F (log F)'.
    b = s.I / 2
    F = [1, b * N, k2, b * N * k3, k4, b * N * k5]
    L = [0]
    for j in range(1, 6):
        L.append(s.expand(F[j] - sum(k * L[k] * F[j - k] for k in range(1, j)) / j))
    c = [s.cancel(L[j] / (b * N)) for j in (1, 3, 5)]
    assert c[:2] == [1, Q(1, 3)]
    assert c[2] == s.expand(Q(2, 15) + N**2 * (5717 * P / 266112 - Q(1638293, 7484400)))

    def pi(n):
        def arc(q):
            return sum(Q((-1) ** i, (2 * i + 1) * q ** (2 * i + 1)) for i in range(n))

        return 4 * (arc(2) + arc(3))

    assert Q(986, 100) < pi(8) ** 2 < pi(9) ** 2 < Q(987, 100)
    assert c[2].coeff(N, 2).subs(P, Q(987, 100)) < 0
    bounds = [c[2].subs({N: r, P: Q(q, 100)}) for r, q in ((4, 986), (5, 987))]
    assert bounds == [Q(151561, 7484400), -Q(1819637, 47900160)]
    u, v = s.symbols("u v")
    assert (
        s.expand(sum(a * (x + u * x**3 + v * x**5) ** n for a, n in zip(c, (1, 3, 5)))).coeff(x, 5)
        == c[2] + u + v
    )
    # tanh(b x)/b solves T'=1+T^2/4.
    t = [0, 1]
    for j in range(2, 8):
        t.append(sum(t[a] * t[j - 1 - a] for a in range(j)) / s.Integer(4 * j))
    coeffs = t[1::2]
    assert coeffs == [1, Q(1, 12), Q(1, 120), Q(17, 20160)]
    a2 = k2.coeff(N, 2)
    a4 = k4.expand().coeff(N, 4)
    assert a2 + t[3] == k3.coeff(N, 2)
    assert s.expand(a4 + t[3] * a2 + t[5]) == k5.coeff(N, 4)
    diff = s.expand(t[3] * a4 + t[5] * a2 + t[7])
    assert diff == Q(50851, 40824000) - 130727 * P / 1114767360
    return dict(
        logarithm=list(map(str, c)),
        rank_4_lower_and_5_upper=list(map(str, bounds)),
        tanh=list(map(str, coeffs)),
        seventh_minus_sixth_top=str(diff),
    )


def table_tex(rows):
    # Read the typeset rational numbers without importing the generator.
    f = BASE.parents[1] / "notes/5d-cs-all-orders/sections/six_table.tex"
    i = 0
    for line in f.read_text().splitlines():
        if " & $1$ &" not in line and " & $\\pi^2$ &" not in line:
            continue
        fields = (
            line.replace("\\frac{", "")
            .replace("}{", "/")
            .replace("}", "")
            .replace("$", "")
            .rstrip("\\")
            .split("&")
        )
        assert fields[0].strip() == ("" if i % 2 else str(i // 2))
        assert [Q(t.strip()) for t in fields[2:]] == [Q(pair[i % 2]) for pair in rows[i // 2]]
        i += 1
    assert i == 14
    return i * 4


def constant_tree():
    # Matrix units act on the first two dimensions. All remaining diagonal
    # entries are equal, hence the last coordinate has multiplicity N-2.
    B, C, D, A = s.symbols("b C S S2")
    C2 = s.symbols("C2")
    I = s.eye(3)
    J = s.diag(1, 0, 0) - I / N
    E = s.zeros(3)
    E[0, 1] = 1
    X = (J, J, E, E.T)

    def trace(U):
        return U[0, 0] + U[1, 1] + (N - 2) * U[2, 2]

    def vertex(i, j, c, d):
        u, v = X[i], X[j]
        return c * (u * v - v * u) + B * N * d * (u * v + v * u - 2 * trace(u * v) * I / N)

    values = [
        trace(vertex(0, 1, C, D) * vertex(2, 3, C, D)),
        -trace(vertex(0, 2, C, D) * vertex(1, 3, C, D)),
        trace(vertex(0, 3, C2, -A) * vertex(1, 2, 1, 0)),
    ]
    vals = [s.expand(s.cancel(v)).subs(N, 0) for v in values]
    assert s.expand(sum(vals) - (C - 2 * B * D) ** 2 + C2 - 2 * B * A) == 0
    assert vals == [-4 * B * C * D + 8 * B**2 * D**2, C**2 - 4 * B**2 * D**2, -C2 + 2 * B * A]
    # The repeated external momentum on leg 2 makes the last bracket zero.
    # Nonconstant coefficients of the functional equation determine every order.
    q = [s.Integer(1), -s.I]
    for n in range(2, 101):
        q.append(sum(q[j] * q[n - j] for j in range(1, n)) / (2**n - 2))
        assert q[n] == (-s.I) ** n / s.factorial(n)
    return dict(trees=list(map(str, vals)), order_six=str(q[6]), through=100)


def sixth(k5):
    raw = read(SIX / "degree_4.json")["total"]
    weights = {
        "4": k4,
        "3+1": -(N**2) * k3 / 4,
        "2+2": k2**2,
        "2+1+1": -(N**2) * k2 / 4,
        "1+1+1+1": N**4 / 16,
    }
    rows = read(SIX / "tensor/components.json")["rows"]
    U, V, W = (x + y - z) ** 2, (x + y + z) ** 2, (-x + y + z) ** 2
    cyc = []
    for m in range(1, 4):
        X, Y, Z, T = V**3 - W**3, U * (V**2 - W**2), U**2 * (V - W), V * W * (V - W)
        basis = [s.expand(w) for w in (-(X + 15 * Y + 15 * Z) / 32, Y + Z, Y + T, Y - Z - T)]
        assert (
            s.Matrix(
                [
                    [
                        w.coeff(x, i).coeff(y, j).coeff(z, 6 - i - j)
                        for i in range(7)
                        for j in range(7 - i)
                    ]
                    for w in basis
                ]
            ).rank()
            == 4
        )
        if m == 2:
            cyc = [w.subs(CYCLIC) for w in basis]
            assert cyc == [64, -88, -152, 0]
        if m == 1:
            assert basis[0] == s.expand(y**6 + (x - z) ** 6 - (x + y) ** 6 - z**6)
        for double in (False, True):
            inp = test(m, double)
            lower = sum(theta(v, inp) * weights[k] for k, v in raw.items())
            lower += sum(
                tree(i, 6 - i, inp) * w
                for i, w in enumerate((-(N**2) * k5 / 4, k2 * k4, -(N**2) * k3 * k3 / 4), 1)
            )
            given = sum(
                N**i * (Q(a) + Q(b) * P) * t
                for i, row in enumerate(rows)
                if i % 2 == double
                for (a, b), t in zip(row, basis)
            )
            assert not s.expand(given + lower + (0 if double else basis[0] / 720)), (m, double)
        U, V, W = V, W, U
    assert all(
        Q(a) + Q(b) * P + Q(c) + Q(d) * P == 0 for (a, b), (c, d) in zip(rows[0][:3], rows[1][:3])
    )
    assert rows[0][3] == ["0", "0"]
    assert all(Q(a) == 6 * Q(b) for a, b in zip(rows[1][3], rows[2][3]))
    return dict(
        typeset_entries=table_tex(rows),
        theta_entries=sum(len(r["coefficients"]) for r in raw.values()),
        rows=len(rows),
        trace_tests=6,
        cyclic=list(map(str, cyc)),
        dimension=5 + 3 * 6 - 3,
    )


if __name__ == "__main__":
    four, support = power_checks()
    k5, values = fifth(four)
    print(
        json.dumps(
            dict(
                support=support,
                assembly=values,
                phase=odd_log(k5),
                constant=constant_tree(),
                sixth=sixth(k5),
            ),
            indent=2,
        )
    )
