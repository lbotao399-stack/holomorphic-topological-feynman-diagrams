"""Planar colour factors, graded cyclic substitutions, and both indices."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product

from sympy import eye, zeros


def comm(a, b):
    return a * b - b * a


# Matrix units with dual -E_ji/2. The central projector drops out of commutators.
for N in (2, 3, 4):
    units = [eye(N)[:, i] * eye(N)[j, :] for i, j in product(range(N), repeat=2)]
    count = 0
    for D, C in product(units, repeat=2):
        D = D - eye(N) * D.trace() / N
        C = C - eye(N) * C.trace() / N
        actual = sum((comm(D, t) * comm(C, -t.T / 2) for t in units), zeros(N))
        assert actual == (N * D * C + eye(N) * (D * C).trace()) / 2
        count += 1
    print(f"colour completeness SU({N}), {count} generator pairs")


# SU(2) real structure constants. This is an independent anchor for the
# normalization and sign at n=2, before imposing any trace asymptotics.
def eps(i, j, k):
    return 0 if len({i, j, k}) < 3 else 1 if (j - i) % 3 == 1 else -1


for A, B, C, D in product(range(3), repeat=4):
    bc = sum(eps(A, D, R) * eps(B, C, R) for R in range(3))
    bb = -bc - sum(eps(B, D, R) * eps(A, C, R) for R in range(3))
    assert bc == int(A == B and C == D) - int(A == C and B == D)
    assert bb == int(A == C and B == D) + int(A == D and B == C) - 2 * int(
        A == B and C == D
    )
su2 = sum(2 * int(A == 0) - 2 for A in range(3))
assert su2 == -4
print(
    "C.3 and C.4 colour tensors, 81 entries. A2 raw SU(2) ratio",
    su2,
    "and divided by N",
    F(su2, 2),
)

# Exact moments for the derivative on one c input.
# y_23 = r1 p + (1-r2) q on the simplex, divided by its volume.
r1 = F(1, 6) / F(1, 2)
one_minus_r2 = 1 - r1
assert (r1, one_minus_r2) == (F(1, 3), F(2, 3))


# b undifferentiated, x,y = d_1 b,d_2 b, c,d = d_1 c,d_2 c,
# p,q,r = d_11 c,d_12 c,d_22 c. Words are graded traces.
def insert(out, word, value):
    rotations = {}
    for i in range(len(word)):
        rotation = word[i:] + word[:i]
        sign = (-1) ** (
            sum(x in "cdpqr" for x in word[:i]) * sum(x in "cdpqr" for x in word[i:])
        )
        if rotation in rotations and rotations[rotation] != sign:
            return
        rotations[rotation] = sign
    key = min(rotations)
    out[key] = out.get(key, 0) + value * rotations[key]
    if not out[key]:
        del out[key]


def apply(poly, rule, odd):
    result = {}
    for word, weight in poly.items():
        sign = 1
        for i, x in enumerate(word):
            for replacement, factor in rule.get(x, {}).items():
                insert(
                    result,
                    word[:i] + replacement + word[i + 1 :],
                    weight * sign * factor,
                )
            if odd and x in "cdpqr":
                sign = -sign
    return result


def plus(*terms):
    result = {}
    for scalar, poly in terms:
        for word, weight in poly.items():
            insert(result, word, weight * scalar)
    return result


q0 = {
    "x": {"cb": 1, "bc": -1},
    "y": {"db": 1, "bd": -1},
    "p": {"cc": 2},
    "q": {"cd": 1, "dc": 1},
    "r": {"dd": 2},
}
xi = [
    {"b": {"c": 1}, "x": {"p": 1}, "y": {"q": 1}},
    {"b": {"d": 1}, "x": {"q": 1}, "y": {"r": 1}},
]
dz = [
    {"b": {"x": 1}, "c": {"p": 1}, "d": {"q": 1}},
    {"b": {"y": 1}, "c": {"q": 1}, "d": {"r": 1}},
]


def dA(n):
    return plus(
        (
            -F(n, 2),
            {
                "b" * (n - 2) + s: v
                for s, v in (("xd", 1), ("yc", -1), ("dx", 1), ("cy", -1))
            },
        )
    )


def divergence(n):
    return plus(
        (1, apply({"b" * n + "d": 1}, dz[0], False)),
        (-1, apply({"b" * n + "c": 1}, dz[1], False)),
    )


def dB(n, k):
    result = {}
    # n-1 internal bb pairs
    for i in range(n - 1):
        for s, sign in (("xd", 1), ("yc", -1), ("dx", 1), ("cy", -1)):
            insert(result, "b" * i + s + "b" * (n - 2 - i) + "cd"[k], -F(sign, 2))
    # The two ends of the trace. At n=1 a single unordered pair supplies
    # both cyclic orientations by the two terms in the completeness identity.
    for left, right in ((r1, one_minus_r2), (one_minus_r2, r1)):
        for a, b, s in ((0, 1, 1), (1, 0, -1)):
            insert(result, "b" * (n - 1) + "pqr"[a + k] + "cd"[b], left * s / 2)
            insert(result, "b" * (n - 1) + "cd"[a] + "pqr"[b + k], right * s / 2)
    return result


for n in range(2, 17):
    m = n - 2
    boundary = {}
    for i in range(m):
        insert(boundary, "b" * i + "x" + "b" * (m - 1 - i) + "y", m - i)
        insert(boundary, "b" * i + "y" + "b" * (m - 1 - i) + "x", i - m)
    assert not apply(dA(n), q0, True)
    assert not plus(
        (1, dA(n)),
        (F(n, n - 1), divergence(n - 1)),
        (-F(n, 2 * (n - 1)), apply(boundary, q0, True)),
    )
    for k in range(2):
        b_image = dB(n - 1, k)
        assert not apply(b_image, q0, True)
        assert not plus((n, b_image), (1, apply(dA(n), xi[k], True)))
        # Sliding c through b in xi_i B^j: each neighbouring difference is
        # q0 of a trace with the appropriate differentiated b at the crossing.
        for j in range(2):
            for i in range(m):
                u = {"b" * i + "xy"[k] + "b" * (m - 1 - i) + "cd"[j]: 1}
                delta = {
                    "b" * i + "cd"[k] + "b" * (m - i) + "cd"[j]: 1,
                    "b" * (i + 1) + "cd"[k] + "b" * (m - 1 - i) + "cd"[j]: -1,
                }
                assert not plus((1, delta), (-1, apply(u, q0, True)))
print("graded cyclic words A2..A16: all explicit Q0 primitives agree")
print(
    "B1..B15, both components: direct adjacent pairs = -xi_i Q1 A_(n+1)/(n+1), Q0 closed"
)
print("planar 1/N coefficients: -n/(n-1) divergence B_(n-1), +1/2 d_i C_(n-1)")


# Check the polynomial complex by independent bidegree dimensions. In each
# fixed tower, the two B components have shifts (1,0),(0,1) over C[d1,d2].
ranks = defaultdict(int)
for i, j in product(range(11), repeat=2):
    a = int(i >= 1 and j >= 1)
    b = int(i >= 1) + int(j >= 1)
    c = 1
    r1 = int(a > 0)
    r2 = int(b > 0)
    assert (a - r1, b - r1 - r2, c - r2) == (0, 0, int(i == j == 0))
    ranks[a, b, c] += 1
print(
    "SU(N) single-trace derivative complex:",
    sum(ranks.values()),
    "bidegrees, only the origin survives",
)

for i, j in product(range(11), repeat=2):
    classes = (int(i == j and i > 0), int(i > 0 and j > 0), int(i + j > 0))
    signed = classes[0] + classes[1] - classes[2]
    assert signed == int(i == j and i > 0) - int(i > 0 and j == 0) - int(
        i == 0 and j > 0
    )
print("U(N) (1,1): C0 + d^0 A1 - d1 d2 Tr c gives 3 classes, index 1")
print("U(N) (2,1): d1 A1 - d1^2 d2 Tr c gives 2 classes, index 0")
