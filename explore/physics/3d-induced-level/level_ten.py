"""Polynomial matrices in the two-flavour, neutral abelian model, spins 9 and 10."""

import json
from math import factorial
from derivatives import letters, q0, lin
from level_eight import Rank, quotient
from pure_bound import apply, basis, solution, word
import sympy as sp


def functionals():
    # At u=1 the detector (dual labels included) has degree <= 7 in v.
    t = sp.symbols("t")
    values = []
    for z in range(1, 9):
        q = (1, z)

        def evaluate(v):
            ans = 0
            for m, c in v.items():
                (i, r), (_, s), *tail = m
                assert i in (1, 2)
                d = 1 + r + s
                if tail == [(5, j) for j in range(1, 5) if j != d]:
                    ans += (
                        sp.Rational(int(c.numerator), int(c.denominator))
                        * (-z if i == 1 else 1)
                        * (-1) ** (d - 1)
                        * sp.Rational(factorial(r) * factorial(s), factorial(d))
                    )
            return ans

        for m in basis(1, 3, 10):
            assert not evaluate(apply({m: 1}, q))
        w = {}
        for m, c in solution(q, 3, 1, 0).items():
            word(w, m + ((5, 4),), c)
        assert not apply(w, q)
        a = apply(w, q, "two")
        assert not apply(a, q)
        values.append((z, evaluate(a)))
    f = sp.factor(sp.interpolate(values, t))
    assert sp.expand(f - t * (t - 1) * (t + 1) ** 2 * (t**2 + 1) / 2) == 0
    return dict(polynomial=str(f), samples=[[j, str(a)] for j, a in values])


def spin(J):
    sec = letters(J)
    top = max(r for r, a in sec)
    K = {}
    ranks = {}

    def record(tag, ms, op):
        for m in ms:
            assert not lin(op, op(m))
        result = Rank([op(w) for w in ms]).report()
        assert set(result[1]) <= {"0,1", "1,1", "-1,1"}
        ranks[tag] = result

    for r in range(3, top + 1):
        K[r] = [m for m in sec.get((r, r), []) if all(w[0][0] in "ps" for w in m)]
        record(f"K{r}", K[r], quotient)
    for (r, a), ms in sorted(sec.items()):
        if r >= 3:
            record(f"D{r},{a}", ms, q0)
    rank = lambda tag: ranks.get(tag, [0])[0]
    h = {
        (r, a): len(ms) - rank(f"D{r},{a}") - rank(f"D{r-1},{a}")
        for (r, a), ms in sec.items()
        if r >= 4
    }
    k = {r: len(K[r]) - rank(f"K{r}") - rank(f"K{r-1}") for r in range(4, top + 1)}
    assert all(v >= 0 for v in h.values())
    assert {key: v for key, v in h.items() if v} == (
        {(4, 0): 1, (4, 1): 1, (4, 4): 1} if J == 10 else {}
    )
    assert {key: v for key, v in k.items() if v} == ({4: 1} if J == 10 else {})
    if J == 10:
        record("D2,6", sec[2, 6], q0)
        assert len(sec[3, 6]) - rank("D2,6") - rank("D3,6") == 1
        for a in range(8, J + 1):
            if (3, a) in sec:
                record(f"D2,{a}", sec[2, a], q0)
                assert len(sec[3, a]) - rank(f"D2,{a}") - rank(f"D3,{a}") == 0
    chi = sum((-1) ** r * len(v) for (r, a), v in sec.items())
    p = [0, 3, 3 * ((3 * J - 5) // 2), 0, int(J == 10)]
    p[3] = -chi + p[0] - p[1] + p[2] + p[4]
    return dict(
        J=J,
        chi=chi,
        series=p,
        dimensions={f"{r},{a}": len(v) for (r, a), v in sorted(sec.items())},
        quotient_dimensions={r: len(v) for r, v in K.items()},
        ranks=ranks,
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(detector=functionals(), spins=[spin(j) for j in (9, 10)]), indent=2
        )
    )
