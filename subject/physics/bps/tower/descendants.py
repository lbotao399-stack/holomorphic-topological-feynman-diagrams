"""Supertranslations, their lowering operators, and the top component of the dressed states."""

from itertools import combinations_with_replacement, product

import sympy as sp

from operators import (
    N,
    base,
    fermions,
    graviton,
    hair,
    middle,
    primary_at,
    restrict,
    square,
    top,
    translate,
)


def lower(p, i):
    ans = {}
    for m, v in p.items():
        sign = 1
        for j, x in enumerate(m):
            if (N.LJ[x] >> i) & 1:
                y = N.lid(N.LJ[x] ^ (1 << i), N.LP[x], N.LQ[x], N.LC[x])
                s, key = N.ksort(m[:j] + (y,) + m[j + 1 :])
                if s:
                    coeff = N.pc(N.LJ[x]) - 1 + N.LP[x] + N.LQ[x]
                    N.padd(
                        ans,
                        key,
                        v * sign * s * coeff * (-1) ** N.pc(N.LJ[x] >> (i + 1)),
                    )
            sign *= (-1) ** N.LPAR[x]
    return ans


def three(p):
    for i in range(3):
        p = translate(p, i)
    return p


def commutators():
    letters = [N.lid(j, 0, 0, a) for j, a in product(range(1, 8), range(3))]
    for i in range(3):
        w = graviton(i)
        assert not N.Q0(w) and not N.Qn(w, 1)
        assert all(not translate(w, j) for j in range(3))
        for op in (translate, lower):
            nonzero = total = 0
            for pair in combinations_with_replacement(letters, 2):
                if not N.ksort(pair)[0]:
                    continue
                p = {pair: 1}
                a = N.Qn(op(p, i), 1)
                b = op(N.Qn(p, 1), i)
                assert not N.plin([(1, a), (1, b)])
                total += 1
                nonzero += bool(b)
            assert total == 222
            print(
                "flavour",
                i + 1,
                op.__name__,
                "pairs",
                total,
                "nontrivial cancellations",
                nonzero,
            )
        # On jets, the classical commutator is a derivation. Use the full ghost complex.
        tested = 0
        for j, p, q, a in product(range(8), range(3), range(3), range(3)):
            letter = {(N.lid(j, p, q, a),): 1}
            for op in (translate, lower):
                assert not N.plin(
                    [(1, N.Q0(op(letter, i), False)), (1, op(N.Q0(letter, False), i))]
                )
                tested += 1
        print("classical full-ghost tests", tested)


def coefficient(p):
    return restrict(p).get(fermions, 0)


def scalar_free():
    assert top == {fermions: 7680}
    assert not N.Q0(base) and not N.Q0(primary_at(1))
    assert not N.pmul(N.Q0(square), top)
    assert not N.plin(
        [(3, N.pmul(N.Q0(square), middle)), (2, N.pmul(square, N.Q0(top)))]
    )
    assert not three(square)
    assert all(not translate(square, i) for i in range(3))
    for p in (base, middle, top, square):
        assert all(
            not N.apply(op, p) for op in (N.D_E, N.D_F, N.D_12, N.D_21, N.D_23, N.D_32)
        )
    print("three inputs, cyclic sum, diagonal, radial")
    terms = []
    for name, p in zip(("base", "middle", "top"), (base, middle, top)):
        r = three(p)
        diagonal, radial = [], []
        for i, j in product(range(3), repeat=2):
            v = N.pmul(graviton(j), lower(r, i))
            u = N.pmul(graviton(j), N.pmul(lower(square, i), r))
            if i == j:
                diagonal.append(coefficient(v))
                radial.append(coefficient(u))
            else:
                assert not coefficient(v) and not coefficient(u)
        assert len(set(diagonal)) == len(set(radial)) == 1
        terms.append((coefficient(hair(p)), diagonal[0], radial[0]))
        print(name, *terms[-1])
    m = sp.Symbol("m", integer=True, nonnegative=True)
    # Common 4^m removed. K differentiates a spectator square at most once.
    a, b = 0, 0
    for (c, u, v), weight, exponent in zip(
        terms, (1, m / 4, m * (2 * m + 1) / 12), (m, m - 1, m - 1)
    ):
        a += c * weight
        b += weight * (u + exponent * v / 4)
    assert sp.expand(a + 3840 * (m + 2) * (2 * m + 3)) == 0
    assert sp.expand(b + 2560 * (m + 2) * (2 * m + 3) * (2 * m + 5)) == 0
    print("cyclic sum / 4^m", sp.factor(a))
    print("diagonal / 4^m", sp.factor(b))
    for n in range(4):
        p = primary_at(n)
        z = hair(p)
        assert not N.Q0(p) and not N.Q0(z)
        assert coefficient(z) == 4**n * a.subs(m, n)
        assert not hair(z)
        for i in range(3):
            v = N.pmul(graviton(i), three(p))
            assert translate(z, i) == v
            assert coefficient(lower(v, i)) == 4**n * b.subs(m, n)
        print("full component test", n, len(p), len(z), coefficient(z))


if __name__ == "__main__":
    commutators()
    scalar_free()
