# Structural generic small-boost no-go through r=.52; exact optimizer witness r=.532

For true right-isosceles a=(0,−r,ir), every input orientation has strictly negative generic small-boost quadratic for 0<r≤13/25=.52. Thus for fixed source, sufficiently deep boosts with v/|sin exterior angle| small are negative, uniformly in input rotation. This does not imply all finite placements or the polar null-rotation layer are negative. Separately, at r=133/250=.532, fixed u=413/10000 in the tuned rotation, the generic quadratic and an actual finite placement v=1/1000, z=i are both strictly positive. This leaves a narrow bracket (.52,.532) for **first generic quadratic positivity**, not for global placement positivity. Global all-placement absence remains proved only up through .328, so global first-appearance infimum is in (.328,.532). Both upper bounds are strict by continuity. Haar integral sign independent and unchanged.

## Universal quadratic dispersion criterion

For positive leading marked weights w_i and leading projections b_i, the generic signed quadratic from Lorentz reduction 01-foundation.md is
    Q = sum_i w_i [(2b_i−b_j−b_k)^2−5(b_j−b_k)^2]/8.
Shift b_0 to zero and take b_L,b_F as coordinates. Then 2Q=−A b_L²−B b_F²+C b_L b_F, A=w0+wF−wL, B=w0+wL−wF, C=3w0−wL−wF. Its determinant sign is sign of
    Δ=4AB−C²=3(w0+wL+wF)^2−8(w0²+wL²+wF²).
Hence Q≤0 for all projections iff normalized weights p_i=w_i/sum w have sum p_i²≤3/8. Indeed Δ≥0 forces each p_i≤1/2 by p_i²+(1−p_i)²/2 lower bound on the sum of squares; this supplies A,B≥0. Δ>0 yields definite sign for nonconstant projections. Δ<0 permits a positive algebraic projection direction without implying it is geometrically realized.

## Right geometry gives Δ>0 without any angle mesh

True leg R=log((1+r)/(1−r)), T=tanh R, C0=cosh R, cosh H=C0². Normalize w0=1 by β(H), and set k=β(R)sqrt(C0)/β(H). Under any input rotation φ, x=wL and y=wF satisfy x²=k²(1−T cosφ), y²=k²(1−T sinφ). Put b=1−T/2−sqrt(1−T)≥0. For |c|≤1, sqrt(1−Tc)≥1−Tc/2−b c² by identity 1−y/2−sqrt(1−y)=y²/[2(1+sqrt(1−y))²]. Thus with U=cosφ+sinφ, x+y≥k(2−b−TU/2), and x²+y²=k²(2−TU). Set Z=1+k(2−b−TU/2)>0. Since Δ=3(1+x+y)^2−8(1+x²+y²), completing the square gives
    Δ≥3(Z−8k/3)^2+16[k−1/2−(b+1/3)k²].
Only the one-dimensional radial parameters k and b matter. Since right tips are not collinear with apex, input Cayley b projections cannot all vanish simultaneously: both imaginary parts cannot vanish under one rotation. Thus strict Δ gives strict Q. On compact radius subsets away from 0 the strict sign and the small-boost expansion can also be uniform in input rotation.

## Four exact analytic radial envelopes

k=sqrt(η)·J1(m_R)/J1(m_H), η=e^(R−H) C0=(1+T)/(1+tanh H)≤1. J1 ratio≤1 so k≤1. Globally η>.9: using y=T and tanh H=y sqrt(2−y²), square inequality .1+y>.9y sqrt(2−y²). Difference .81y⁴−.62y²+.20y+.01 is positive. For z=y−.5 its expression .81z⁴+1.62z³+.595z²−.015z+.005625 is positive for z≥0 by the positive quadratic; for z≤0 first three terms ≥−.0125 z² (complete grouped square), still positive. Also η increases in r once x=C0^-2≤16/25: log derivative versus x of (1+sqrt(1−x))/(1+sqrt(1−x²)) is negative, since 2x≤sqrt(1+x) and 1+sqrt(1−x²)≥1+sqrt(1−x). This applies to all intervals starting r≥.48.

For exact J ratio bounds use L(M)=1−M/4−(5/128)M²−(7/512)M³/(1−M) below J1(m_R)/J1(0) when m_R≤M, and U(m)=1−m/4−(5/128)m² above J1(m_H)/J1(0) when m_H≥m, from Catalan moments and alternating binomial tail (prior threshold note). Use the following rational table:
    r_lo r_hi  η_lo  upper e^H  m_H lower  k lower  b upper
    .328 .48   .9      4.91       .041       .89       .142
    .48  .50    .927   5.37       .0346      .94       .153
    .50  .51    .9312  5.63       .0315      .945      .159
    .51  .52    .9333  5.90       .0287      .947      .16482
Check η lower at r_lo via square comparison (first row can use global), e^H upper and hence m_H lower at r_hi, m_R upper at r_lo, and compare η_lo[L(M)/U(m)]²>k_lo². b increases with T, so its upper checked at r_hi. Finally concavity in k of k−1/2−(b_upper+1/3)k² allows checking endpoints k_lo,1; in the last row minimum is 37741093/150000000000>0. Earlier r≤.328 follows all-placement no-positive via 01-foundation.md (or the already derived strict weight region). All comparisons are elementary exact rationals; example code:
```python
from fractions import Fraction as F
C=lambda r:(1+r*r)/(1-r*r)
T=lambda r:2*r/(1+r*r)
rows=[('.328','.48','.9','4.91','.041','.89','.142'),('.48','.50','.927','5.37','.0346','.94','.153'),('.50','.51','.9312','5.63','.0315','.945','.159'),('.51','.52','.9333','5.90','.0287','.947','.16482')]
for a,h,eta,eh,m,k,b in (map(F,row) for row in rows):
 M=((1-a)/(1+a))**2
 L=1-M/4-F(5,128)*M*M-F(7,512)*M**3/(1-M)
 U=1-m/4-F(5,128)*m*m
 z=(1+T(a))/eta-1
 assert z>0 and z*z>1-C(a)**-4
 assert (eh+1/eh)/2>C(h)**2 and 1/eh**2>m
 assert eta*(L/U)**2>k*k
 v=1-T(h)/2-b
 assert v<0 or v*v<1-T(h)
 assert min(x-F(1,2)-(b+F(1,3))*x*x for x in (k,F(1)))>0
```
