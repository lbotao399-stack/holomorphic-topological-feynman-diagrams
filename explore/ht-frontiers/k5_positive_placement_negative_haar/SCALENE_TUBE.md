# Strict positive actual scalene neighborhood of the sharp right witness

At the physical source of [POINTWISE](POINTWISE.md) (right radius .531572831, already rotated by its specified input rotation), keep apex 0 and allow either tip to move independently by up to ε=10^−12 Euclidean disk units. For each perturbed source, using the same transverse axis, every boost 0<v≤10^−6 has strictly positive normalized score >3.3×10^−10. This is a genuine open set of actual shape placements and includes distinct scalene/nonright sources. More intrinsically, allow all three tips to move independently by up to 4×10^−13 around the chosen disk configuration, then recenter the apex and apply the same construction. No integrated-Haar sign claim.

For complex Cayley point w=(1−z)/(1+z) with sign of Im chosen to match previous note, each perturbation changes A=Re w and B=−Im w in magnitude by <10ε: disk |z|<.533 and exact map Lipschitz 2/(1−.533)²<10. Also A≥(1−.533)/(1+.533)>.304. At the reference B_F>.77 (exact guard below), and s_0=B_M/B_F∈(.509,.510) from prior directed checker. Hence the perturbed limiting projected ratio s_0 moves by <20ε from the exact quotient estimate using denominator >.76.

The Poincaré line element is 2|dz|/(1−|z|²), bounded by 3|dz| within this disk. Thus apex-to-tip lengths move by at most 3ε, tip-to-tip by 6ε. Every involved distance remains >1 by lower line element 2|dz| and reference Euclidean separations r and sqrt(2)r. The derivative bound for β is ≤1/[2(1−e^(−2d))]≤2/3 on d≥1 (e²>4). Each apo-normalized tip weight is β(opposite tip distance)/[β(opposite apex distance)·sqrt(A)], so its log moves by <6ε+10ε/(2·.304)<23ε. Reference weights <1.5 give absolute weight differences <35ε, perturbed weights <1.501. On [.50,.53], normalized generic score marks have abs <.7 and derivatives abs <1.1. Thus the perturbed generic score moves by at most [(1+2·1.501)·1.1·20+2·.7·35] ε <138ε.

The prior finite correction argument is uniform in the present perturbed data: Q_i≤((1+.533)/(1−.533))²<11, |B_i|≤2·.533/(1−.533²)<1.5 and s_0 still lies in (.50,.53) with the explicit margin. Relative fourth-root weight changes remain ≤5.5v², so the finite tip weights are below 1.502, and total leading-vs-finite normalized error is bounded by [(1+2·1.501)·1.1·8+2·1.501·5.5·.7+4.004·3.001²]v²<90v². Therefore the claimed lower bound follows from the already pinned 5.6991247×10^−10 generic lower, minus 138ε and 90v².

For the all-three version, recenter by f_a(z)=(z−a)/(1−conj(a)z) where a is the moved apex. This is a disk isometry and |f_a(z)−z|≤|a|(1+|z|²)/(1−|a||z|)<1.285|a|; adding each tip perturbation gives less than (1+1.285)·4×10^−13<10^−12.

Fresh exact rational replay, EXIT0:
```python
from fractions import Fraction as Q
q=Q
r=q(531572831,10**9);u=q(41413,10**6)
a=r*2*u/(1+u*u);b=r*(1-u*u)/(1+u*u)
B=2*b/((1+a)**2+b*b)
assert B>q('.77')
z=q('.533'); e=q(1,10**12); e0=q(4,10**13)
assert r+e<z and (1+r)/(1-r)>0
assert 2/(1-z)**2<10 and (1-z)/(1+z)>q('.304')
assert 2/(1-z*z)<3 and 2*(r-e)>1 and 2*(q('1.4')*r-2*e)>1
assert q('1.4')**2<2
assert 10*(1+q('.51'))/q('.76')<20
assert q('.77')-10*e>q('.76')
assert 6+10/(2*q('.304'))<23
assert q('1.5')*23/(1-23*e)<35 and q('1.5')+35*e<q('1.501')
assert (1+2*q('1.501'))*q('1.1')*20+2*q('.7')*35<138
assert ((1+z)/(1-z))**2<11 and 2*z/(1-z*z)<q('1.5')
assert q('1.501')*(1+q('5.5')*q('.001')**2)<q('1.502')
assert (1+2*q('1.501'))*q('1.1')*8+2*q('1.501')*q('5.5')*q('.7')+q('4.004')*q('3.001')**2<90
assert q(5699,10**13)-138*e-90*q(1,10**6)**2>q(33,10**11)
assert (1+z*z)/(1-e0*z)<q('1.285')
assert q('2.285')*e0<e
print('PASS scalene tube rational guards')
```
