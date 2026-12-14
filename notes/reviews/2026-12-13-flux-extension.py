"""Independent exterior signs for the punctured flux extension.

The five left exterior generators in order are v1, v2, db1, db2, db3.
The normal polyvector directions are absent in this test family.
"""

import itertools
import json
import sympy as sp

x, y = sp.symbols("x y")
w = sp.symbols("w1:4")
bar = sp.symbols("b1:4")
s = sum(a * b for a, b in zip(w, bar))
N = sp.Symbol("N")


def add(*terms):
    out = {}
    for a in terms:
        for k, v in a.items():
            out[k] = out.get(k, 0) + v
    return out


def mul(*terms):
    out = {0: sp.S.One}
    for a in terms:
        next_ = {}
        for i, x in out.items():
            for j, y in a.items():
                if i & j:
                    continue
                swaps = sum(
                    (j % (1 << k)).bit_count() for k in range(5) if (i >> k) & 1
                )
                ix = i | j
                next_[ix] = next_.get(ix, 0) + (-1) ** swaps * x * y
        out = next_
    return out


def scale(n, F):
    return {k: n * v for k, v in F.items()}


def contraction(F, k):
    return {
        i ^ (1 << k): (-1) ** (i % (1 << k)).bit_count() * v
        for i, v in F.items()
        if (i >> k) & 1
    }


def diff(F, t):
    return {i: v.diff(t) for i, v in F.items()}


def dol(F):
    return add(*(mul({1 << (2 + i): 1}, diff(F, t)) for i, t in enumerate(bar)))


def div(F):
    return add(diff(contraction(F, 0), x), diff(contraction(F, 1), y))


def equal(A, B):
    for i in A.keys() | B.keys():
        assert sp.cancel(A.get(i, 0) - B.get(i, 0)) == 0, (i, A, B)


P = {3: 1}
volume = {28: 1}
radial = add(*(scale(b, contraction(volume, i + 2)) for i, b in enumerate(bar)))
U = scale(-2 / s**3, radial)
a = [scale(1 / s**2, contraction(radial, i + 2)) for i in range(3)]
flux = mul(P, U)


def D(F):
    return add(dol(F), scale(N, div(mul(flux, F))))


def lift(i, f):
    return add({0: w[i] * f}, scale(N, div(scale(f, mul(P, a[i])))))


def verify():
    f = sp.Function("f")(x, y)
    g = sp.Function("g")(x, y)
    H = f.diff(x) * g.diff(y) - f.diff(y) * g.diff(x)
    for i in range(3):
        equal(dol(a[i]), scale(w[i], U))
        equal(D(lift(i, f)), {})
        equal(div(lift(i, f)), {})
        equal(div(mul(lift(i, f), lift(i, g))), {})
    signs = []
    for i, j, k in itertools.permutations(range(3)):
        sign = 1 if (j - i) % 3 == 1 else -1
        b = sign * bar[k] / s
        equal(dol({0: b}), add(scale(w[i], a[j]), scale(-w[j], a[i])))
        equal(mul(a[i], a[j]), scale(-b / 2, U))
        raw = div(mul(lift(i, f), lift(j, g)))
        corrected = add(raw, D({0: N * b * H}))
        target = scale(-sign * N**2 / 2, div(scale(H, mul(P, diff(U, w[k])))))
        equal(corrected, target)
        signs.append(sign)
    # Witness and triple. Work modulo dbar for w3 times the derivative of U.
    C = div(scale(x, P))
    equal(C, {2: 1})
    equal(add(scale(w[2], diff(U, w[2])), U), dol(diff(a[2], w[2])))
    equal(div(scale(y, C)), {0: 1})
    # The pointwise substitution for any change of lifts contains two equal
    # odd derivatives. No normal polyvector generator affects this identity.
    for mask in range(4):
        assert not contraction(contraction({mask: 1}, 1), 1)
    return {
        "tangent_functions": "arbitrary f and g",
        "ordered_permutation_signs": signs,
        "repeated_indices": 3,
        "witness_divergence_coefficient": "-1/2",
        "outer_bracket_scalar": "1/2",
        "repeated_contractions_checked": 4,
    }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2, sort_keys=True))
