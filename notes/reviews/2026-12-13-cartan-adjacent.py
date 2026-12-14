"""Adjacent five-length arithmetic via a grounded four-terminal network."""

from collections import Counter
from itertools import combinations, product
from pathlib import Path
import json

from flint import fmpq, fmpq_mat
import sympy as s

here = Path(__file__).resolve().parent
base = here.parents[1] / "explore/five-d-cs-costello/order-six"
x, y = s.symbols("x y")
cases = [(49, 3, 14), (52, 7, 14), (53, 7, 13), (54, 7, 11), (57, 8, 11), (65, 13, 14)]


def network(E, T, vs):
    L = fmpq_mat(len(vs) - 1, len(vs) - 1)
    for edge, t in zip(E, T, strict=True):
        for i, j in product([vs.index(k) for k in edge], repeat=2):
            if max(i, j) + 1 < len(vs):
                L[i, j] += fmpq(1 if i == j else -1, t)
    return L, s.Rational(str(L.det())) * s.prod(T)


def rational_class(q):
    # Prime divisors of odd order over the y-line. Include the point at infinity.
    num, den = s.cancel(q).as_numer_denom()
    assert num != 0
    parts = frozenset(
        f.monic()
        for f, k in s.Poly(num * den, y, domain=s.QQ).factor_list()[1]
        if k % 2
    )
    return parts ^ (
        frozenset([None]) if sum(f.degree() for f in parts) % 2 else frozenset()
    )


def genus(*parts):
    # Over the complex constants, rational square classes are decided by odd divisors.
    seen = {frozenset()}
    for a in parts:
        seen |= {b ^ a for b in seen}
    m = len(seen)
    d = sum(1 if f is None else f.degree() for f in frozenset.union(*parts))
    assert m * (d - 4) % 4 == 0
    g = 1 + m * (d - 4) // 4
    assert g >= 0
    return g


def check(E, i, j):
    assert {k for k, edge in enumerate(E) if 0 in edge or 7 in edge} == {0, 1, 2, i, j}
    remaining = [k for k in range(3, 15) if k not in (i, j)]
    vs = [1, 2, 3, 4, 5, 6, 8, 9]
    N, V = network([E[k] for k in remaining], [k + 1 for k in remaining], vs)
    B = N.inv()
    p, q, r = [vs.index(z) for z in (E[i][0], E[j][0], 8)]
    u, l, w, g, f, h = map(
        lambda z: s.Rational(str(z)),
        (B[p, p], B[q, q], B[p, q], B[p, r], B[q, r], B[r, r]),
    )
    X = x + u - w
    Y = y + l - w
    a = X + Y
    d = g - f
    U = w * a + X * Y
    W = f * X + g * Y
    R = h * a - d * d
    C = s.cancel((U * R - W**2) / a)
    B = [s.expand(b) for b in (U - W, R - W, W)]
    D = [s.expand(sum(B) - b) for b in B]
    pencils = [a, C, *B, *D]
    matrix = []
    for z in pencils:
        F = s.Poly(V * z, x, y)
        row = [int(F.nth(i, j)) for i in range(2) for j in range(2)]
        assert min(row) >= 0 and row[0] + row[1] > 0 and row[2] + row[3] > 0
        assert (
            s.expand(sum(row[k] * m for k, m in enumerate([1, y, x, x * y])) - V * z)
            == 0
        )
        matrix.append(row)
    for values in product((1, 3), repeat=5):
        T = list(range(1, 16))
        for k, b in zip((0, 1, 2, i, j), values):
            T[k] = b
        _, actual = network(E, T, list(range(10)))
        expected = V * (
            C
            + sum(n * m for n, m in zip(D, T[:3]))
            + a * sum(z * m for z, m in combinations(T[:3], 2))
        )
        assert expected.subs({x: T[i], y: T[j]}) == actual
    roots = [s.cancel(-z.subs(x, 0) / z.diff(x)) for z in pencils]
    assert len(set(roots)) == 8

    def at(z, k):
        return s.cancel(z.subs(x, roots[k]))

    for k, t in enumerate((d, Y, Y + d)):
        assert s.cancel(at(a, k + 5) * D[k].diff(x) - t * t) == 0
    for k, t in enumerate((Y * (Y + d), d * (Y + d), -d * Y)):
        assert s.cancel(at(a, k + 2) * B[k].diff(x) - t) == 0
    z = rational_class(C.subs(x, 0))
    w = rational_class(a.subs(x, 0))
    words = Counter()
    letters = Counter()
    tally = []

    def count(*radicals):
        words[genus(*radicals)] += 1
        tally.append(genus(*radicals))
        for r in [radicals[0]] + [b ^ c for b, c in zip(radicals, radicals[1:])]:
            letters[genus(r)] += 1

    count(w, z)
    for j in (0, 2, 3, 4, 5, 6, 7):
        q = rational_class(at(C, j))
        count(q, z)
        if j >= 5:
            assert q == rational_class(pencils[j].diff(x))
    for k in range(3):
        p = rational_class(at(a, 2 + k))
        for j in range(3):
            if j != k:
                count(p, rational_class(at(C, 5 + j)), z)
        count(p, w, z)
    assert max(words) <= 5 and max(letters) <= 1
    return dict(
        pencils=matrix,
        elementary=tally[1:8],
        transport=tally[8:],
        words=dict(sorted(words.items())),
        letters=dict(sorted(letters.items())),
    )


def transport():
    A, C, B = s.symbols("A C B", positive=True)
    Ax, Cx, Bx = s.symbols("A_x C_x B_x")
    angle = s.atan(B / s.sqrt(A * C))
    dax = sum(angle.diff(t) * v for t, v in zip([A, C, B], [Ax, Cx, Bx]))
    assert (
        s.simplify(
            dax * s.sqrt(A)
            - (A * C * Bx - B * (C * Ax + A * Cx) / 2) / (s.sqrt(C) * (A * C + B * B))
        )
        == 0
    )
    L, U, V, Z = s.symbols("lambda A_s B_s C_w")
    # Wlog A=U+L, Wlog B=V+L, W C=Z.
    t = dax.subs({Ax: A * (U + L), Bx: B * (V + L), Cx: Z})
    assert (
        s.simplify(
            t / s.sqrt(A) / B
            - ((V + L / 2 - U / 2) * C - Z / 2) / (s.sqrt(C) * (A * C + B**2))
        )
        == 0
    )
    a, b, ad, bd = s.symbols("a b ad bd")
    l = (ad - bd) / (a - b)
    flow = (x + a) * l - ad
    assert s.cancel((flow + bd) / (x + b) - l) == 0
    div = (
        (U + l) / 2
        - (U + (flow + ad) / (x + a)) / 2
        - (flow + bd) / (x + b)
        + flow.diff(x)
    )
    assert s.cancel(div) == 0
    t, q = s.symbols("t q", positive=True)
    assert s.cancel(s.log((t - q) / (t + q)).diff(t) / q - 2 / (t * t - q * q)) == 0
    return 5


def main():
    E = json.loads((base / "census/receipt_10.json").read_text())["census"]["core_rows"]
    cases_ = {g: check(E[g]["edges"], i, j) for g, i, j in cases}
    archive = json.loads((base / "cartan/adjacent.json").read_text())["cores"]
    for g, row in cases_.items():
        a = archive[str(g)]
        assert row["pencils"][:5] == [
            [a[key][j][i] for j in range(2) for key in ("constant", "linear")]
            for i in range(5)
        ]
        assert row["elementary"] == a["rational"] and row["transport"] == a["transport"]
    return dict(
        cores=cases_,
        determinants=len(cases_) * 32,
        transport=transport(),
        max_genus=max(max(z["words"]) for z in cases_.values()),
        max_letter=max(max(z["letters"]) for z in cases_.values()),
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
