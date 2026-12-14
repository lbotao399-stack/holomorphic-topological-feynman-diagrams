"""One-partner curl ring and classical raw-column checks in pure_three.md."""

from pure_bound import apply, basis, insert
import sympy as sp
import json


def quotient():
    w, z, q, b = sp.symbols("w z q b")
    x, y = z - b * w, z + w
    p = b * (1 + b) * w**2 / 2 - b * q
    X, Y = [2, x], [2, y]
    for j in range(2, 6):
        X.append(sp.expand(x * X[-1] - p * X[-2]))
        Y.append(sp.expand(y * Y[-1] - q * Y[-2]))
    relations = [X[j] + b * Y[j] - (1 + b) * z**j for j in range(1, 6)] + [
        (z * z - z * x + p) * (z * z - z * y + q)
    ]
    assert sp.expand(relations[0]) == sp.expand(relations[1]) == 0
    wq = (b + 2) * w**3 / 6 + w * w * z / 2
    q2 = (b + 1) * (b + 2) * w**4 / 12
    assert sp.expand(relations[2] + 3 * b * (b + 1) * (w * q - wq)) == 0

    def rem(f, eqs):
        return sp.factor(sp.reduced(f, eqs, q, w, z, domain=sp.QQ.frac_field(b))[1])

    delta = -12 * (q * q - q2)
    assert (
        rem(
            relations[3] + b * (b + 1) * (delta + (2 * b + 4) * w**3 * z) / 6,
            [w * q - wq],
        )
        == 0
    )
    assert rem(relations[5] - b * (delta + (b + 5) * w**3 * z) / 12, [w * q - wq]) == 0
    basis = [q * q - q2, w * q - wq, w**3 * z]
    overlap = rem(q2 * w - wq * q, basis)
    assert sp.expand(overlap - (2 * b + 1) * (b + 2) * w**5 / 36) == 0
    assert rem(relations[4], basis + [overlap]) == 0
    results = {}
    for sample in (2, -2, sp.Rational(-1, 2), 3, -3):
        G = sp.groebner(
            [v.subs(b, sample) for v in relations], q, w, z, order="lex", domain=sp.QQ
        )
        lm = {g.LM(order="lex").exponents for g in G.polys}
        exceptional = sample in (-2, sp.Rational(-1, 2))
        assert lm == {(2, 0, 0), (1, 1, 0), (0, 3, 1)} | (
            {(0, 5, 0)} if not exceptional else set()
        )
        results[str(sample)] = sorted(lm)
    return dict(overlap=str(overlap), leading=results)


def trial(a, n, q):
    rows = []
    for r in (2, 3):
        tab = {}
        size = 0
        for m in basis(a, r, n + a):
            size += 1
            insert(tab, apply({m: 1}, q))
        rows.append([size, len(tab)])
    d = rows[1][0] - rows[0][1] - rows[1][1]
    expected = (
        [0, 0, 0, 0, 1, 4, 10, 17, 24][n]
        if n < 9
        else 6 * n - 24 + int(q[1] == -2) * (n - 8)
    )
    assert d == expected
    return dict(a=a, J=a + n, charges=q, columns_ranks=rows, H3=d)


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                ring=quotient(),
                raw=[
                    trial(a, n, q)
                    for a in [4, 6]
                    for n in range(4, 10 if a == 4 else 7)
                    for q in ([(1, 2), (1, -2)] if n >= 9 else [(1, 2)])
                ],
            ),
            indent=2,
        )
    )
