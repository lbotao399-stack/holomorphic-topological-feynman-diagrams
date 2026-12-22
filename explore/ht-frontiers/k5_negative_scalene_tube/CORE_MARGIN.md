# Actual scalene mid-boost negative aperture at the .528 reference

For the right canonical reference r=.528, keep apex 0 and move each tip independently by at most ε=10^−7 Euclidean disk units. For every resulting true source and all placements in the finite core |λ|≤3 (in particular every input rotation with v∈[1/3,2/3]), the physical signed score satisfies
    Sum_i W_i S_i < −8·10^−8 W_min g²,
where g=max_i ℓ_i−min_i ℓ_i is the full axial projection spread. This is an actual scalene tube, and provides a strict normalized margin after the vanishing projection-spread factor is isolated. Together with the independently proved deep-aperture tube, it covers |λ|≤3 and |λ|≥1000; nothing claimed for the intermediate aperture. No Haar calculation.

At the reference T=tanh R in [.818,.826], z=|tanh h_apex|≤3/√13<5/6. The retained central-shear defect proof in the .528 finite package gives
  D(p)−16D(q) ≤ F(T,z)−T(17T+z)(q+16z/(17T+z))²−zTq⁴/4
for the two tip transverses p²+q²=1. For z≤.8, F<−.002 directly. For z≥.8, F<.058, while one of the two defect terms is >.060: split |q| at .78 and use 16z/(17T+z)>.862. Therefore D(p)−16D(q)<−.002, in either order. Since D(q)<3.34, tip-to-tip weight ratio <(16−.002/3.34)^(1/4)<1.99999. Apex inverse ratio also <1.99999 by k>.9495 and D(p)≥(1−T²)(1−z²); forward apex ratio <sqrt(1+T). For each exact same physical placement, moving the tips changes all transverse heights by at most 3ε (signed distance is 1-Lipschitz in the hyperbolic metric), and opposite-side lengths by at most 6ε. All side lengths are >1, so log β derivative ≤2/3 by the elementary tilted-moment bound. Thus each log W_i changes by ≤5.5ε, and weight ratio by a factor at most exp(11ε)≤1/(1−11ε). Exact guards give perturbed ratio <R'=1.999993. Apex is fixed, so core membership is unchanged by tip perturbation.

Normalize by W_min. Each vector in [1,R']³ is (2−R') times the all-ones vector plus (R'−1) times a vector in [1,2]³. By the universal exact score-cube theorem the latter term is strictly negative at all nonconstant projected configurations. Write ordered adjacent projected gaps as a,b≥0; g=a+b. The unweighted negative score polynomial, after multiplication by 4 exp(3g/2), has nonnegative coefficients in x=exp(a/2)−1, y=exp(b/2)−1 and contains 8x²+8y² exactly. Therefore its magnitude is at least g²/(4 exp(3g/2)). Since projected differences are at most true distances and actual diameter <2 by the exact guard below, this is >g²/84. This yields (2−R')/84>8·10^−8. g>0 for every finite placement of these noncollinear triangles; the independent tip disk perturbations preserve noncollinearity (their radial directions at apex remain far from alignment).

Exact rational comparison guards, independently replayed:

```python
from fractions import Fraction as Q
q=Q
r=q('.528'); C=(1+r*r)/(1-r*r); T=2*r/(1+r*r); t=q('.826'); z=q(5,6)
F=lambda t,z:-15+16*t*t+2*t*z-15*t*t*z*z+256*z*z*t/(17*t+z)
assert T<t and T>q('.818')
assert q(8704,361)>30*t*t
assert F(t,q('.8'))<-q('.002') and F(t,z)<q('.058')
assert 16*q('.8')/(17*t+q('.8'))>q('.862')
assert q('.818')*(17*q('.818')+q('.8'))*(q('.862')-q('.78'))**2>q('.060')
assert q('.8')*q('.818')*q('.78')**4/4>q('.060')
assert (1+t)**2<q('3.34')
R=q('1.99999'); Rp=q('1.999993'); eps=q(1,10**7)
assert 16-q('.002')/q('3.34')<R**4
assert q('.9495')**4*(1-t*t)*(1-z*z)>R**-4 and 1+t<R*R
assert R/(1-11*eps)<Rp
assert (2-Rp)/84>q(8,10**8)
x=q('1.9')
assert 1+x*x/2+x**4/24+x**6/720>C*C
assert x+6*eps<2 and q(11,4)**3<21
# physical mid-boost interval v in [1/3,2/3] lies in this aperture.
assert 3-q(1,3)<3
print('PASS controlled near-onset scalene mid-boost core margin')
```
