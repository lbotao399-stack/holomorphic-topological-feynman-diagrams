"""Read the flux columns of Braun, Kimura and Watari, arXiv:1401.5908v1
Table 2. The signs in a family vary independently. Compare against the
integral matrices without using any printed multiplicities.
"""

import sys
from fractions import Fraction
from itertools import product
from math import isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from k3_levels import catalog, disc, forms, matrices

# Rows encode [a b c]/[d e f]/gamma. imD is i/sqrt(D).
# g4,g6 use the definitions under Table 1, imag signs are implicit.
table = {
    24: "888/111/g6 606/101/g4 603/201/im2 602/301/im3 602/111/g6 601/601/im6 "
    "444/222/g6 303/202/g4 303/101/onei 302/302/2im6 301/222/g6 "
    "222/111/2g6 201/201/oneim2",
    23: "611/611/2im23 312/312/4im23 6-11/611/2im23",
    22: "622/311/2im11 3-11/622/22im11",
    21: "777/111/g6 633/211/2im7 111/111/twosqrt3 2-11/633/2im7",
    20: "505/101/g4 501/501/im5 322/322/2im5 101/101/onetwoi 3-22/322/2im5",
    19: "511/511/2im19 5-11/511/2im19",
    18: "666/111/g6 333/222/g6 222/111/2g6",
    16: "404/101/g4 402/201/im2 401/401/im4 401/101/g4 202/202/g4 "
    "202/101/onei 201/201/one 101/101/2g4",
    15: "555/111/g6 411/411/2im15 212/212/4im15 4-11/411/2im15",
    14: "422/211/2im7 211/211/oneim7 2-11/211/oneim7 2-11/422/2im7",
    12: "444/111/g6 303/101/g4 301/301/im3 301/111/g6 222/222/g6 111/111/2g6",
    11: "311/311/2im11 3-11/311/2im11",
    9: "333/111/g6 111/111/sqrt3",
    8: "202/101/g4 201/201/im2 101/101/onei",
    7: "211/211/2im7 2-11/211/2im7",
    6: "222/111/g6",
    4: "101/101/g4",
    3: "111/111/g6",
}


def labels(s):
    return int(s[0]), int(s[1:-1]), int(s[-1])


def root(n):
    assert isqrt(n) ** 2 == n
    return isqrt(n)


def gamma(key, E):
    # (x,z) denotes x+i z/sqrt(E).
    signs = (-1, 1)
    if "im" in key:
        r, t = key.split("im")
        u = int(r == "one")
        v = int(r if r and r != "one" else 1)
        z = Fraction(v * root(E * int(t)), int(t))
        assert z.denominator == 1
        return {(u * i, int(z) * j) for i, j in product(signs, repeat=2)}
    if key in {"g6", "2g6", "twosqrt3", "sqrt3"}:
        scale = root(3 * E) // 3
        assert 3 * scale**2 == E
        base = {(0, 2 * i) for i in signs} | set(product(signs, repeat=2))
        mult = {
            "g6": [(1, 0)],
            "2g6": [(2, 0)],
            "twosqrt3": [(2, 1), (2, -1)],
            "sqrt3": [(0, 1)],
        }[key]
        return {
            (i * x - j * z, scale * (i * z + 3 * j * x))
            for x, z in base
            for i, j in mult
        }
    if key == "one":
        return {(i, 0) for i in signs}
    factor = {
        "g4": [(1, 0)],
        "2g4": [(2, 0)],
        "onei": [(1, 1)],
        "onetwoi": [(1, 2), (1, -2)],
    }[key]
    units = {(i, 0) for i in signs} | {(0, i) for i in signs}
    return {
        (i * x - j * z, root(E) * (i * z + j * x)) for x, z in units for i, j in factor
    }


def printed(A, B, key):
    D, E = disc(A), disc(B)
    (_, b, c), (_, e, f) = A, B
    result = set()
    charges = set()
    for x, z in gamma(key, E):
        u = Fraction(z - e * x, 2 * f)
        v = Fraction(-b * x * E - z * root(D * E), 2 * c * E)
        w = Fraction(-b * u * E + root(D * E) * (e * u + 2 * B[0] * x), 2 * c * E)
        assert all(i.denominator == 1 for i in (u, v, w))
        charges.add(Fraction((x * x * E + z * z) * D, 4 * c * f))
        result.add((x, int(u), int(v), int(w)))
    assert len(charges) == 1
    return charges.pop(), result


def check():
    declared = set()
    errors = {}
    for q, material in table.items():
        for row in material.split():
            left, right, k = row.split("/")
            A, B = labels(left), labels(right)
            declared.add((q, catalog(A, B)))
            charge, S = printed(A, B, k)
            if charge != q:
                correction = {"222/111/2g6": "sqrt3", "3-11/622/22im11": "2im11"}[row]
                errors[q] = charge
                print(row, "charge", charge, "instead of", q, "using", correction)
                charge, S = printed(A, B, correction)
            assert charge == q
            assert S == matrices(A, B, q)
    assert errors == {18: 24, 22: 2662}
    calculated = set()
    for q in range(1, 25):
        fs = list(forms(q * q // 3))
        for i, A in enumerate(fs):
            for B in fs[i:]:
                if disc(A) * disc(B) <= q * q and matrices(A, B, q):
                    calculated.add((q, catalog(A, B)))
    assert calculated == declared and len(declared) == 66
    print("all", len(declared), "charge and surface labels recovered")
    print("all gamma sets after the two replacements agree with the integral matrices")


if __name__ == "__main__":
    check()
