"""The two frames, residue cutoff, local exceptional profile and Jacobi inputs."""

from itertools import product

import sympy as sp

assert __debug__
z = sp.Symbol("z", nonzero=True)
g0 = sp.Matrix([[1, z], [0, 1]])
g1 = sp.Matrix([[0, 1], [-1, 1 / z]])
assert g1 == g0 * sp.Matrix([[1, 0], [-1 / z, 1]]) * sp.diag(z, 1 / z)
assert g1 == sp.Matrix([[0, 1], [-1, 0]]) * sp.Matrix([[1, -1 / z], [0, 1]])
print("first frame, second frame and lower triangular transition verified")
# Before taking the residue there are x and 2p-x ends on the two pairs.
# The two operations change each of the degrees by a-b. A contraction
# removes one of each. Arbitrary tails start at the smallest j guaranteeing
# that both degrees exceed ten, without using transpose parity.
threshold = max(10 - (17 - 2 * p) for p in range(14)) + 1
assert threshold == 20
checked = 0
traces = set()
for p in range(14):
    for j in range(threshold):
        w = p - j
        if w >= 7:
            continue
        for x in range(2 * p + 1):
            for b in range(min(x, 2 * p - x) + 1):
                a = 17 - 2 * p + j + b
                if a < 0:
                    continue
                i, k = x + a - b, 2 * p - x + a - b
                assert i + k == 2 * (17 - w)
                checked += 1
                if i <= 10 and k % 4 == 2:
                    assert k >= 14
                    traces.add(k)
print(
    "tail from",
    threshold,
    "finite assignments",
    checked,
    "uncut degrees",
    sorted(traces),
)
# At least one positive current leaves at most eleven skew letters.
# Count active singletons, perpendicular odd words, other open paths.
profiles = set()
for p, x, t in product(range(7, 12), range(6), range(2, 5)):
    if x + t <= p and x + 3 * t + 2 * (p - x - t) <= 11:
        profiles.add((p, x, t))
assert profiles == {(7, 5, 2)}
print("paths, active singletons, perpendicular odd words", sorted(profiles))
incoming = []
for b, c, s, r in product(range(5), range(2), range(7), range(4)):
    if (b + c) % 2 == 0 or 3 * b + 5 * c + 2 * s + 4 * r != 13:
        continue
    assert 2 * (b + c) <= 6
    incoming.append((b, c, s, r))
print("seven-vector triple, quintuple, metric, fourth-trace counts", incoming)
