"""Direct elimination on the older triangle formulas, with angle symbolic."""

from pathlib import Path
import sys

D = Path(__file__).resolve().parents[2] / "explore/line-defects/4d-cs-crossing/chambers"
sys.path.insert(0, str(D))
import pair as r
import sympy as s
import json

c = r.c
A, U = s.symbols("A U")


def jet(n):
    w = r.weights((n, 0, 0, 0))
    v = sum(k * r.kernel(i, j) for (i, j), k in w.items())
    v = s.expand(v.subs(r.t, s.pi - A)).xreplace({s.pi: U})
    out = {}
    for (a, p), v in s.Poly(v, A, U).terms():
        parity = a % 2
        b = s.expand(v * r.y**parity)
        coeff = 0
        other = 0
        for t in s.Add.make_args(b):
            d = t.as_powers_dict().get(r.y, 0)
            if d % 2:
                other += t * r.y ** (-d) * (1 - c * c) ** (d // 2)
                continue
            coeff += t * r.y ** (-d) * (1 - c * c) ** (d // 2)
        assert not s.cancel(other)
        if u := s.factor(coeff):
            out[a, p] = u
    assert set(out) == {(0, 0), (0, 2), (2, 0), (1, 0), (1, 2), (3, 0)}
    assert not s.cancel(3 * out[0, 2] + out[2, 0]) and not s.cancel(
        out[1, 2] + out[3, 0]
    )
    return [out[0, 0], out[0, 2], out[1, 0], out[1, 2]]


def check():
    ref = json.load(open(D / "pair_density.json"))
    T = s.Matrix([jet(n) for n in range(0, 9, 2)])
    for i, row in enumerate(T.tolist()):
        for x, y in zip(row, ref["powers"][str(2 * i)], strict=True):
            assert not s.cancel(x - s.sympify(y))
    dets = []
    for e in [3, 4]:
        Y = [0, 1, 2, e]
        W = T.extract(Y, range(4))
        value = s.factor(W.det(method="domain-ge"))
        assert not s.cancel(value - s.sympify(ref[f"det_024{2*e}"]))
        dets.append(value)
    gcd = s.Poly(s.gcd(*(v.as_numer_denom()[0] for v in dets)), c).monic().as_expr()
    assert gcd == c**2 and T.subs(c, 0).rank() == 2
    z = s.Symbol("z")
    P = s.Poly(800 * z**4 + 7103 * z**3 + 15550 * z**2 + 8964 * z - 512, z)
    assert not s.cancel(
        dets[0]
        - c**2 * P.as_expr().subs(z, 4 * c * c - 2) / (3200601600000 * (c * c - 1) ** 5)
    )
    prime = next(
        p
        for p in s.primerange(3, 100)
        if P.LC() % p and P.set_modulus(p).is_irreducible
    )
    return dict(
        entries=len(T), determinants=list(map(str, dets)), gcd=str(gcd), witness=prime
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=1))
