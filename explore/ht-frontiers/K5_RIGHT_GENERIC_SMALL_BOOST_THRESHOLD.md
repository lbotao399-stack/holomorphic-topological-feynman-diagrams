# Structural generic small-boost no-go through r=.52; exact optimizer witness r=.532

For true right-isosceles a=(0,−r,ir), every input orientation has strictly negative generic small-boost quadratic for 0<r≤13/25=.52. Thus for fixed source, sufficiently deep boosts with v/|sin exterior angle| small are negative, uniformly in input rotation. This does not imply all finite placements or the polar null-rotation layer are negative. Separately, at r=133/250=.532, fixed u=413/10000 in the tuned rotation, the generic quadratic and an actual finite placement v=1/1000, z=i are both strictly positive. This leaves a narrow bracket (.52,.532) for **first generic quadratic positivity**, not for global placement positivity. Global all-placement absence remains proved only up through .328, so global first-appearance infimum is in (.328,.532). Both upper bounds are strict by continuity. Haar integral sign independent and unchanged.

## Universal quadratic dispersion criterion

For positive leading marked weights w_i and leading projections b_i, the generic signed quadratic from Lorentz reduction [the generic and polar boost reduction](K5_LARGE_RAPIDITY_PLACEMENT_SIGNS.md) is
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
Check η lower at r_lo via square comparison (first row can use global), e^H upper and hence m_H lower at r_hi, m_R upper at r_lo, and compare η_lo[L(M)/U(m)]²>k_lo². b increases with T, so its upper checked at r_hi. Finally concavity in k of k−1/2−(b_upper+1/3)k² allows checking endpoints k_lo,1; in the last row minimum is 37741093/150000000000>0. Earlier r≤.328 follows all-placement no-positive via [the finite-placement threshold certificate](K5_RIGHT_POSITIVE_PLACEMENT_THRESHOLD_BRACKET.md) (or the already derived strict weight region). All comparisons are elementary exact rationals; example code:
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

## Exact r=.532 optimizer witness

A lightweight local numerical search suggested u near .041325 at r=.532, then one rational u=.0413 was independently certified. The same actual source with unrotated finite orientation is negative by the universal right tie proof. Generic quadratic normalized positive guard >1/5000 (directed lower ≈.0002562300), and finite v=.001 score guard >1/5000 (directed lower ≈.0002493089), both in units of W_apex times squared far projection scale. Scores use exact atan h tail and cosh Taylor: for |X|,|Y|≤g<.002, the normalized error on S/g² relative to quadratic is <g², as the fourth-order remainder of cosh at |x|≤.003 is bounded by x⁴/20, product remainder separately adding <.4g⁴. Marker J transforms are directed by Catalan series partial sum K12, remaining error ≤m^13/(1−m); the coefficient magnitudes and Catalan moments are ≤1. Root enclosures are 112-bit directed with rational arithmetic. Standalone SHA-256 f27bd6aa5f000157e0eac52c47bef3367cda0055c5573a7e8aaf372471928b2a; copy raw Python fence including final newline.
```python
from fractions import Fraction as F
from math import isqrt,comb
D=1<<112
def root(x):
 a=isqrt(x.numerator*D*D//x.denominator)
 return F(a,D),F(a+1,D)
def at(x):return x+x**3/3,x+x**3/3+x**5/(5*(1-x*x))
def j(m):
 S=F(1); c=F(1)
 for k in range(1,13):
  c*=F(2*k-3,2*k)
  Mk=F(comb(2*k+2,k+1),(k+2)*4**k)
  S+=c*Mk*m**k
 return S-m**13/(1-m),S
r=F(133,250);u=F(413,10000);v=F(1,1000)
c=(1-u*u)/(1+u*u);ss=2*u/(1+u*u);K0=(1+v*v)**2
def data(a,b):
 d=(1+a)**2+b*b;A=(1-r*r)/d;B=2*b/d;Q=((1-a)**2+b*b)/d
 K=(1+v*v*Q)**2-(2*v*B)**2;x=2*v*B/(1+v*v*Q)
 kl,kh=root(K/K0);dl=root(kl/A)[0];dh=root(kh/A)[1]
 return x,dl,dh,B,A
xL,dlL,dhL,BL,AL=data(-r*c,r*ss)
xF,dlF,dhF,BF,AF=data(r*ss,r*c)
loL,hiL=at(xL);glo,ghi=at(xF)
a=loL/ghi;b=hiL/glo
assert b<F(53,100) and a>F(50,100) and ghi<F(2,1000)
# normalized quadratic lower; the small-tilt Taylor remainder has magnitude < g^2
q0=(-1+3*a-a*a)/2-ghi*ghi
qf=(1-b-b*b)/2-ghi*ghi
ql=(a*a-a-1)/2-ghi*ghi
assert qf>0 and ql<0
eR=(1+r)/(1-r); C=(1+r*r)/(1-r*r);H=C*C
elo=H-root(H*H-1)[1];ehi=H-root(H*H-1)[0]
assert 0<elo<ehi
betaHi=root(eR*ehi)[1]*j(eR**-2)[1]/j(ehi**2)[0]
pair=dlF*qf+dhL*ql
assert pair<0
guard=q0+betaHi*pair
print('s bounds',float(a),float(b),'tip beta upper',float(betaHi))
print('normalized guard',float(guard))
print('MARGIN >', F(1,5000), guard>F(1,5000))
assert guard>F(1,5000)
s=BL/BF
p0=(-1+3*s-s*s)/2;pf=(1-s-s*s)/2;pl=(s*s-s-1)/2
pPair=root(1/AF)[0]*pf+root(1/AL)[1]*pl
assert pf>0 and pl<0 and pPair<0
pGuard=p0+betaHi*pPair
print('generic normalized quadratic guard',float(pGuard))
assert pGuard>F(1,5000)
```

For strict generic Q at the smaller r≤.328 radii, the prior analytic W_max/W_min bound is strictly less than 2 uniformly over placements for each fixed r, and passes to leading weights. A triple with this weight ratio has Δ>0: scale its minimum to 1, choose any R0<2 with all weights in [1,R0], and minimize Δ on the cube by its separate concavity. Vertex types (1,1,1),(R0,1,1),(R0,R0,1),(R0,R0,R0) have respective Δ values 3, −5R0²+12R0−4, −4R0²+12R0−5, 3R0², each strictly positive for 1≤R0<2. This avoids inferring strict quadratic coefficients merely from negative finite-placement signs.
