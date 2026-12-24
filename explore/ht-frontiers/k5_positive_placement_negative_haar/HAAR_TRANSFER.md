# Exact coexistence: open positive placement sector and negative full Haar mass

For the physical source at r=.531572831, independent [directed exact Haar anchors](HAAR_ANCHORS.md) give the negative-to-unsigned mass ratio −S/M>.0274; we use the weaker rational reference lower bound .02045 below. This does not require a claim about every intermediate radius.

Let signed mass S=A−E and total unsigned mass M=A+E, with the same signed families and omitted common positive phase as in the reference. Each true source point moved by at most hyperbolic distance ε alters every positive unsigned integrand row by factors between e^(−14ε) and e^(14ε); this is the [established fixed-orientation comparison](../K5_EXPLICIT_UNEQUAL_RATE_SCALENE_HAAR_CONE.md) of degree-ten Poisson carrier and β side factor, valid over all positive radial and angular coordinates including the tails. Isometry transports the comparison to the rotated source. It follows each perturbed row remains absolutely Haar integrable, |S'−S|≤(e^(14ε)−1)M, and M'≤e^(14ε)M. For u=14ε<1, e^u≤1/(1−u), so −S'/M'≥(−S/M)(1−u)−u as long as the right side is positive.

In particular the fixed-r Haar negative neighborhood extends to ε=1/700, with −S'/M'>41/10^6 uniformly. The positive finite placement tube of [SCALENE TUBE](SCALENE_TUBE.md) is contained far inside: Euclidean perturbations ≤10^−12 for each tip from the rotated right reference, apex fixed, correspond to hyperbolic displacements ≤3·10^−12. Thus for every one of these actual scalene sources the full radial-Haar signed mass is strictly negative, with −S'/M'>.02044, while the explicit true finite boost interval 0<v≤10^−6 has strictly positive normalized signed score. This is not a claim that a pointwise positive placement induces a positive average; rather an open set demonstrates the opposite. The recentered all-three version of the positive tube also transports by isometry and lies inside this comparison.

Exact scalar rational comparison guard:
```python
from fractions import Fraction as Q
m=Q(137,5000)
assert m>Q(409,20000)
assert Q(409,20000)*(1-Q(14,700))-Q(14,700)==Q(41,10**6)
u=14*3*Q(1,10**12)
assert Q(409,20000)*(1-u)-u>Q(511,25000)
print('PASS joint finite-positive / full-Haar-negative scalene comparison')
```
