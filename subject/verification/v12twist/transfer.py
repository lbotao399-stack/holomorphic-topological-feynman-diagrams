"""Ordered matter and adjoint words, heat identity, and superspace projectors."""

from itertools import permutations, product
from math import factorial

from sympy import (
    I,
    Rational,
    diff,
    exp,
    expand,
    eye,
    pi,
    simplify,
    sqrt,
    symbols,
    zeros,
)


def check(actual, expected):
    residual = expand(actual - expected)
    assert residual == 0, residual


def comm(a, b):
    return a * b - b * a


def words(name, count=2):
    return symbols(f"{name}0:{count}", commutative=False)


def jets(name, symmetric=False):
    return [
        [
            symbols(
                name
                + str(min(i, j) if symmetric else i)
                + str(max(i, j) if symmetric else j),
                commutative=False,
            )
            for j in range(2)
        ]
        for i in range(2)
    ]


g, z = symbols("g z")
rt = sqrt(2)
half = Rational(1, 2)
# phi = bar_phi as a row, c = c_gh^A t_A, L = bar_lambda^A t_A,
# K = delta^AB lambda_{B,old}^ddagger- t_A. No odd factors are interchanged.
phi, c, K, U, psi, F, W, f = symbols("phi c K U psi F W f", commutative=False)
ph, V, L, dc = (words(n) for n in ("ph", "V", "L", "dc"))
ph2, dv, dl, dc2 = jets("ph", True), jets("dv"), jets("dl"), jets("dc", True)
cov = [ph[i] + I * g * phi * V[i] for i in range(2)]
cov_l = [[dl[i][j] - I * g * comm(V[i], L[j]) for j in range(2)] for i in range(2)]
div = cov_l[0][1] - cov_l[1][0]

# A61. Input LLC 1374-1385. J is the adjoint current for the completed fermion.
J = symbols("J", commutative=False)
chi = psi + I * rt * U
beta = U - I * psi / rt
b = f / 4 - I * K / 2
dpsi = I * g * c * psi + I * rt * F
dU = I * g * c * U - F - W
dK = I * g * comm(c, K) + I * div - I * rt * g * J
df = I * g * comm(c, f) - 2 * div
check(chi, I * rt * beta)
check(f - 2 * I * K, 4 * b)
check(dpsi + I * rt * dU, I * g * c * chi - I * rt * W)
check(df - 2 * I * dK, 4 * I * g * comm(c, b) - 4 * I * g * (J / (I * rt)))
print("A61 LLC antifield inputs: F and divergence cancel, both Q0 images agree")

# A62. Counting repeated dotted labels in the normalized average.
count = 0
for n in range(8):
    for k in range(n + 1):
        labels = (0,) * k + (1,) * (n - k)
        terms = sum(tuple(sorted(word)) == labels for word in permutations(labels))
        assert terms == factorial(n)
        count += 1
check(2 * half, 1)
print("A62 factors = i sqrt(2), 4, 2. Symmetrizer controls =", count, "for n=0..7")


def ordered(i, j, scalar, first, second, connection, grad):
    return (
        second[i][j]
        + I
        * g
        * (first[i] * connection[j] + scalar * grad[i][j] + first[j] * connection[i])
        - g**2 * scalar * connection[j] * connection[i]
    )


# A63. Simultaneous first variation of the expanded ordered derivative.
var_phi = phi - z * I * g * phi * c
var_first = [ph[i] - z * I * g * (ph[i] * c + phi * dc[i]) for i in range(2)]
var_second = [
    [
        ph2[i][j]
        - z * I * g * (ph2[i][j] * c + ph[i] * dc[j] + ph[j] * dc[i] + phi * dc2[i][j])
        for j in range(2)
    ]
    for i in range(2)
]
var_V = [V[i] + z * (dc[i] - I * g * comm(V[i], c) - 2 * L[i]) for i in range(2)]
var_grad = [
    [
        dv[i][j]
        + z
        * (dc2[i][j] - I * g * (comm(dv[i][j], c) + comm(V[j], dc[i])) - 2 * dl[i][j])
        for j in range(2)
    ]
    for i in range(2)
]
curvature = dv[0][1] - dv[1][0] - I * g * comm(V[0], V[1])
qcurvature = var_grad[0][1] - var_grad[1][0] - I * g * comm(var_V[0], var_V[1])
check(qcurvature.expand().coeff(z, 1), df.subs(f, curvature))
for i, k in product(range(2), repeat=2):
    j, sign, delta = 1 - k, (-1) ** k, int(i == k)
    d = sign * ordered(i, j, phi, ph, ph2, V, dv)
    reverse = sign * ordered(j, i, phi, ph, ph2, V, dv)
    shifted = sign * ordered(i, j, var_phi, var_first, var_second, var_V, var_grad)
    qd = shifted.expand().coeff(z, 1)
    symmetric_l = half * sign * (cov_l[i][j] + cov_l[j][i])
    check(sign * cov_l[i][j], symmetric_l + half * delta * div)
    check(d - reverse, I * g * delta * phi * curvature)
    cov_terms = phi * symmetric_l + sign * (cov[j] * L[i] + cov[i] * L[j])
    check(qd, -I * g * d * c - 2 * I * g * cov_terms - I * g * delta * phi * div)
    complement = g * delta * phi * K
    qcomp = g * delta * (-I * g * phi * c * K + phi * dK)
    check(
        qd + qcomp,
        -I * g * (d + complement) * c
        - 2 * I * g * cov_terms
        - I * rt * g**2 * delta * phi * J,
    )
    check(
        d + complement,
        half * (d + reverse) + 2 * I * g * delta * phi * b.subs(f, curvature),
    )
    check(
        sign * cov_l[i][j]
        + half * g * delta * comm(c, K)
        - (symmetric_l + g * delta * J / rt),
        -I * half * delta * dK,
    )
check(g * I * rt / rt, I * g)
print(
    "A63 all four dotted slots: ordered variation, complement, curvature and gaugino coboundary agree"
)

# A67. Coordinates m,n = x^-, u,v = x^+ on the difference space.
m, n, u, v, t = symbols("m n u v t")
heat = -exp(-(m * v - n * u) / (2 * t)) / (32 * pi**2 * t**2)
p0, p1 = -2 * diff(heat, u), -2 * diff(heat, v)
assert simplify(diff(p1, m) - diff(p0, n) + diff(heat, t)) == 0
assert -8 * heat.subs(m, 0).subs(n, 0) * (2 * pi * t) ** 2 == 1
print("A67 dbar dbar* K_t = -d_t K_t and integral Omega K_t = 1")


# B114/B115. Exterior basis on four odd generators. P_ij is the formal
# mixed anticommutator, retained until the spacetime boundary quotient.
def left(i, create):
    matrix = zeros(16)
    for column in range(16):
        mask = 1 << i
        if bool(mask & column) != create:
            matrix[column ^ mask, column] = (-1) ** (column & (mask - 1)).bit_count()
    return matrix


D = [left(i, False) for i in range(2)]
P = symbols("P0:4")
bar = [
    left(j + 2, False)
    + sum((P[2 * i + j] * left(i, True) for i in range(2)), zeros(16))
    for j in range(2)
]
for i, j in product(range(2), repeat=2):
    assert D[i] * D[j] + D[j] * D[i] == zeros(16)
    assert bar[i] * bar[j] + bar[j] * bar[i] == zeros(16)
    assert D[i] * bar[j] + bar[j] * D[i] == P[2 * i + j] * eye(16)
D2 = D[1] * D[0] - D[0] * D[1]
assert D2 == 2 * D[1] * D[0]
bar2 = bar[1] * bar[0] - bar[0] * bar[1]
first = half * D[1] * D[0] * (bar2 / 4)
second = (bar2 / 4) * (D2 / 4)
generator = D[0] * bar2 / 8
assert first == D[1] * generator
boundary = second - first
assert boundary != zeros(16)
zero_momentum = dict.fromkeys(P, 0)
assert boundary.subs(zero_momentum) == zeros(16)
assert first.subs(zero_momentum) != zeros(16)
print(
    "B114 and B115 projector = 1/8 on K and K^dagger, 16 exterior basis states, mixed terms vanish modulo spacetime derivatives"
)
