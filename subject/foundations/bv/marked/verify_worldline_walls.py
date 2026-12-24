#!/usr/bin/env python3
"""Independent controls for the pure-worldline wall contact formula."""
from fractions import Fraction
from itertools import combinations, permutations, product
from math import asin, erf, exp, pi, sqrt

# Exhaust all four-vertex multigraphs with up to three copies per pair,
# with canonical orientations and each possible single-copy reversal.
pairs = list(combinations(range(4), 2))
checks = 0
for multiplicities in product(range(4), repeat=len(pairs)):
    for marked, (i, j) in enumerate(pairs):
        m = multiplicities[marked]
        if not m:
            continue
        blocks = [(i, j)] + [(k,) for k in range(4) if k not in (i, j)]
        prefactor = Fraction(1, 2 ** sum(multiplicities))
        for block_order in permutations(blocks):
            rank = {x: k for k, block in enumerate(block_order) for x in block}
            # Vary the direction of one edge, including overlap with the wall.
            for reversed_pair in (None, *range(len(pairs))):
                if reversed_pair is not None and not multiplicities[reversed_pair]:
                    continue
                orientation = -1 if reversed_pair is not None else 1
                def chamber(sign):
                    ordering = [x for block in block_order
                                for x in (block[::-1] if len(block) == 2 and sign > 0 else block)]
                    coord = {x: k for k, x in enumerate(ordering)}
                    val = orientation * prefactor
                    for (u, v), n in zip(pairs, multiplicities):
                        val *= (1 if coord[u] > coord[v] else -1) ** n
                    return val
                expected = orientation * prefactor * (1 - (-1) ** m)
                for k, ((u, v), n) in enumerate(zip(pairs, multiplicities)):
                    if k != marked:
                        expected *= (1 if rank[u] > rank[v] else -1) ** n
                assert chamber(1) - chamber(-1) == expected
                checks += 1
print("exact oriented chamber jumps:", checks)

def quadrature(a, b, c, n=32768):
    # Normalized x/(2 sqrt(a epsilon)) is the integration variable.
    # Integrate the even integrand over [0, 10] by composite Simpson.
    h = 10.0 / n
    def f(u):
        return exp(-u * u) * erf(sqrt(a / b) * u) * erf(sqrt(a / c) * u)
    return h * (f(0.0) + f(10.0)
                + sum((4 if k % 2 else 2) * f(k * h) for k in range(1, n))) / (6 * sqrt(pi))

tests = [(1, 1, 1), (3, 1, 1), (1, 2, 5), (1, 3, 17), (27, 4, 1), (61, 9, 2)]
nr = 0
max_error = 0.
for triplet in tests:
    total = 0.
    for k in range(3):
        a, b, c = triplet[k:] + triplet[:k]
        target = asin(a / sqrt((a + b) * (a + c))) / (2 * pi)
        actual = quadrature(a, b, c)
        max_error = max(max_error, abs(actual - target))
        assert abs(actual - target) < 1e-12
        total += actual
        nr += 1
    assert abs(total - .25) < 1e-12
assert abs(quadrature(3, 1, 1) - quadrature(1, 1, 1)) > .04
print("independent Gaussian quadratures:", nr, "max abs error:", f"{max_error:.3g}")
print("marked triple mass, equal and (3,1,1) first mark:",
      f"{quadrature(1,1,1):.15f}", f"{quadrature(3,1,1):.15f}")

def wedge(a, b):
    out = {}
    for ma, va in a.items():
        for mb, vb in b.items():
            if ma & mb:
                continue
            swaps = sum((mb & ((1 << k) - 1)).bit_count()
                        for k in range(ma.bit_length()) if (ma >> k) & 1)
            out[ma | mb] = out.get(ma | mb, 0) + (-1)**swaps * va * vb
    return {m: x for m, x in out.items() if x != 0}

def add(a, b, sa=1, sb=1):
    return {m: sa * a.get(m, 0) + sb * b.get(m, 0) for m in a.keys() | b.keys()}

dzx = {1: 1, 2: 1j}
dzy = {8: 1, 16: 1j}
dbx = {1: 1, 2: -1j}
dby = {8: 1, 16: -1j}
dux, duy = {4: 1}, {32: 1}
dc, uc = add(dbx, dby, 1, -1), add(dux, duy, 1, -1)
marked = wedge(dzx, wedge(dzy, wedge(dbx, {4: -1})))
mixed_checks = 0
for x1, x2, ux, y1, y2, uy in product(range(-2, 3), repeat=6):
    zx, zy = complex(x1, x2), complex(y1, y2)
    xb, yb = zx.conjugate(), zy.conjugate()
    pb = add(dby, duy, uy, -2 * yb)
    pc = add(dc, uc, ux - uy, -2 * (xb - yb))
    actual = wedge(marked, wedge(pb, pc)).get(63, 0)
    assert actual == 8 * (uy * xb - ux * yb)
    assert (x1 - 1j * x2) * x1 + (x2 + 1j * x1) * x2 + ux**2 == abs(x1)**2 + abs(x2)**2 + ux**2
    mixed_checks += 1
print("exact mixed triangle form and bridge flux tests:", mixed_checks)

# A Gaussian times the conjugate triangle numerator is a signed-position
# test yielding a positive finite-cutoff scalar check. Use Gaussian
# moments, not direct integration of the position expression.
# For A=4a, the rescaled 2x2 determinant is
# (1+A)(A+U+V)+V(A+U), with U=s^2 and V=t^2 in [0,1].
def gaussian_test(a, nodes=192):
    h = 1 / nodes
    A = 4 * a
    total = 0.
    for i in range(1, nodes + 1):
        u = (i * h)**2
        wi = 1 if i == nodes else (4 if i % 2 else 2)
        for j in range(1, nodes + 1):
            v = (j * h)**2
            wj = 1 if j == nodes else (4 if j % 2 else 2)
            d = (1 + A) * (A + u + v) + v * (A + u)
            total += wi * wj * 4 * u * v / d**2.5
    return total * (h / 3)**2 * 4 * pi**3 * sqrt(a)
decay = [gaussian_test(2.0**(-k)) for k in (8, 12, 16, 20)]
assert all(x > y > 0 for x, y in zip(decay, decay[1:]))
assert decay[-1] < decay[0] / 8
print("positive finite-cutoff mixed Gaussian test:",
      " ".join(f"{x:.10f}" for x in decay))

# Independently expand the restriction of a path wedge to sum=0 at
# every tested dimension, using masks in the independent edge slots.
# The coefficient is the determinant of its edge vectors up to sign.
from random import Random
def determinant(m):
    d = len(m)
    return sum((-1)**sum(t[i] > t[j] for i in range(d) for j in range(i+1, d))
               * prod_row(m, t) for t in permutations(range(d)))
def prod_row(m, t):
    v = 1
    for i in range(len(m)):
        v *= m[i][t[i]]
    return v

def path_top(rows):
    d = len(rows)
    block = (1 << d) - 1
    top = (1 << (d * (d-1))) - 1
    first = {0: 1}
    for i in range(d-1):
        h_i = {(block ^ (1 << k)) << (d*i): (-1)**k * rows[i][k]
               for k in range(d) if rows[i][k]}
        first = wedge(first, h_i)
    last = {}
    for term in range(d):
        if not rows[-1][term]:
            continue
        w = {0: (-1)**term * rows[-1][term]}
        for col in range(d):
            if col != term:
                w = wedge(w, {1 << (i*d+col): -1 for i in range(d-1)})
        last = add(last,w)
    coefficient = 0
    for mask, coeff in last.items():
        other = top ^ mask
        if other in first:
            coefficient += wedge({other: first[other]}, {mask: coeff}).get(top, 0)
    return coefficient

rng = Random(6149)
polygon_checks = polygon_zeros = 0
for d in range(2, 7):
    sign = (-1)**(d*(d-1)//2 + d-1 + sum(d-1-i + (d-2-i)*(d-1)
                                            for i in range(d-1)))
    for k in range(32):
        rows = [[rng.randint(-2, 2) for _ in range(d)] for _ in range(d)]
        if k % 2 == 0:
            rows[-1] = [-sum(row[j] for row in rows[:-1]) for j in range(d)]
            polygon_zeros += 1
        target = sign * determinant(rows)
        assert path_top(rows) == target
        if k % 2 == 0:
            assert not target
        polygon_checks += 1
print("exact all-direction polygon wedge tests:", polygon_checks,
      "forced zero marks:", polygon_zeros)
