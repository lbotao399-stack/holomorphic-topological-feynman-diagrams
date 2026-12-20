"""Weight-four two-scalar obstruction evaluated on H,H,1,1 before CE conversion."""

import sys
from collections import defaultdict
from fractions import Fraction as F
from math import comb
from pathlib import Path

root = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(root / "deepen/moyal"))
from theta_moyal import Theta, alternating


# The labels 0 and 1 carry H=diag(1,-1,0,...). Each trace with one H
# vanishes. One trace carrying both supplies 2, every other trace supplies K.
def restrict(cochain):
    answer = defaultdict(F)
    for (trace, rank, mono), c in cochain.items():
        if any((0 in word) and (1 in word) for word in trace):
            answer[rank + len(trace) - 1, mono] += 2 * c
    return {k: c for k, c in answer.items() if c}


graph = defaultdict(F)
for shape in [(1, 3, 3), (2, 2, 3)]:
    tensor = restrict(alternating(Theta(shape).order(2)))
    print(shape, sorted(tensor.items()))
    for k, c in tensor.items():
        graph[k] += c
graph = {k: c for k, c in graph.items() if c}
# {D/2,S_{0,3}}(H,H,1,1) = 2 K^2 [01][23]^3, [23]=[02]+[12].
central = {(2, (1, i, 3 - i)): 2 * comb(3, i) for i in range(4)}
assert graph == {k: -F(c, 20) for k, c in central.items()}, graph
print("theta_2 / {D/2,S03} = -1/20")
for numerator in [-2, 1]:
    z = F(numerator, 2560)
    error = {k: z * c - graph[k] / 64 for k, c in central.items()}
    assert all(c == 0 for c in error.values()) == (numerator == -2)
    # K=2, [01]=1, [02]=0, [12]=-1.
    print(
        "z' in units of e*hbar^2/pi^4 =", z, "test residual =", -4 * error[2, (1, 0, 3)]
    )

for K in range(1, 101):
    shift = (
        4
        * (F(K * K, 6144) + F(2 * K * K + 5, 3840) - F(3 * K * K + 10, 7680))
        / (K * K)
    )
    assert shift == F(3, 2560)
    assert -F(1, 40) * (-F(1, 64)) - shift == -F(1, 1280)
print("unprojected minus projected", shift)
