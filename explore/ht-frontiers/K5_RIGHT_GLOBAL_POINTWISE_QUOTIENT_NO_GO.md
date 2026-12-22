# Stronger all-placement right-source threshold and finite shear core exclusion

For every true right-isosceles source a=(0,−r,ir) with 0<r≤209/500=.418, the entire finite placement integrand is strictly negative. This improves all-placement onset lower bound from .328; combined with the [independent strictly positive finite r=.532 witness](K5_RIGHT_GENERIC_SMALL_BOOST_THRESHOLD.md), first appearance is bracketed in (.418,.532), strictly by continuity. No uniqueness/monotonicity claim and no inference from Haar integration. Separately, at every r≤.52 the pointwise sign is strictly negative on the entire finite polar shear core |λ|≤3 (improves old |λ|≤1/4); for .418<r≤.52 only |λ|>3 and separated projections remain in the intermediate annulus (huge upper far-shear cutoff unchanged). Analytical inequalities only, no angular nodes or atlas replay.

## Pairwise marked weights in exact finite quotient

Use the [exact finite placement quotient](K5_FINITE_POLAR_QUOTIENT_AND_TIES.md). After an axial shift take apex l0=0 and true transverse height h0. Let z=|tanh h0|, R=leg, C=cosh R, T=tanh R, H=hypotenuse (cosh H=C²), k=β(R)sqrt(C)/β(H)≤1. The two right legs have unit tangent direction transverse components p,q with p²+q²=1. Signs may both be reversed to absorb sign of h0. Then each true relative marked tip weight satisfies
    W_tip/W_apex = k D(p)^(1/4),   D(p)=(1−T²)(1−z²)+(z+T p)².
Indeed Z_tip=C sinh h0+sinh R cosh h0 p, marked geometric factor (1+Z²)^(1/4), and w_H opposite side at apex. The finite quotient uses z=|λ|/sqrt(4+λ²) by Z_apex=−λ/2. As usual weight ratio ≤2 forces negative score by the [universal weighted score lemma](K5_RIGHT_POSITIVE_PLACEMENT_THRESHOLD_BRACKET.md) (projection gap nonzero because right triangle is not collinear).

## Global tip-to-tip factor <2 when T<3/sqrt(17)

For p²+q²=1, define L=p−16q. The desired quartic inequality is actually quadratic in z:
    D(p)−16D(q)=−15+16T²−17T²q² + 2zTL−15T²z².
For L≤0 its maximum on z∈[0,1] is at zero and negative. For L≥15T its maximum is at z=1, where (1+Tp)^2 <16(1+Tq)^2 follows from T(p−4q)≤T sqrt17<3 and positive factors. For 0<L<15T its maximum is −15+16T²−17T²q²+L²/15. If |q|≥1/2, this is bounded by −15+(107/4)T², using L²/15≤15T²; if |q|≤1/2, use L≤1+16/2=9 to get upper −15+16T²+81/15. Both strictly negative when T²<9/17. By swapping p,q, both possible tip weight ratios <2.

## Global apex-to-tip bounds and exact .418 threshold

For fixed z, upper D(p)≤(1+Tz)² by |z+Tp|≤z+T; thus W_tip/W_apex ≤sqrt(1+T)<sqrt2. For lower D, split z≤T (drop square and use (1−T²)(1−z²)≥(1−T²)²≥(1−T)²) or z≥T (min at p=−1 gives (1−Tz)²≥(1−T)²). Hence global min W_tip/W_apex≥k sqrt(1−T). It exceeds 1/2 through r=.418 by four exact radial rows. Below .328 we may use independent earlier pointwise proof.

Use C(r)=(1+r²)/(1−r²), T(r)=2r/(1+r²), k=sqrt(η) J1(m_R)/J1(m_H) with η=(1+T)/(1+tanh H), m_d=exp(−2d). η>.9 globally; on these intervals starting a≥.4 it is increasing since x=C^-2≤16/25, and log derivative of (1+sqrt(1−x))/(1+sqrt(1−x²)) in x is negative by 2x≤sqrt(1+x). A bound below η(a) therefore lower-bounds η throughout. The two J ratios use Catalan moment estimates
    L(M)=1−M/4−5M²/128−7M³/[512(1−M)], U(m)=1−m/4−5m²/128,
giving J1(m_R)/J1(m_H)≥L(M)/U(m) for M≥m_R,m≤m_H. Compute M at r=a and m from upper e^H at r=h (last endpoint). The following table certifies k>k_lower and k_lower²(1−T(h))>1/4, while T(h)^2<9/17:
    r_lo   r_hi   η_lower   e^H upper   m_H lower   k_lower
    .328   .400    .9          3.54       .079        .90
    .400   .414    .912        3.74       .071        .925
    .414   .417    .9148       3.774      .0702       .930
    .417   .418    .91529      3.789      .06965      .9312
All inequalities strict at r=.418, persist slightly past by continuity. These certify every pair weight ratio <2 for all placements, not just the generic small-boost quadratic.

## Stronger finite central-shear condition through r=.52

Here T≤41/50 and for |λ|≤3, z≤3/sqrt13<5/6. For the tip pair use p≤sqrt(1−q²)≤1−q²/2 and complete square in q:
    D(p)−16D(q)
      ≤ −15+16T²+2zT−15T² z² + 256 z² T/(17T+z) = F(T,z).
This increases in T and z on 1/2≤T≤.82, 0≤z≤5/6. In T derivative is (32−30z²)T+2z+256 z³/(17T+z)²>0. In z derivative is at least 2T+z[8704/(17+z/T)²−30T²]>0 because z/T≤2 and 8704/361>30(.82)². Endpoint value F(41/50,5/6)=−95321/8310000<0. Below r=.328 use known all-placement theorem. On .328≤r≤.52, [earlier generic envelopes](K5_RIGHT_GENERIC_SMALL_BOOST_THRESHOLD.md) supply k>.89. For apex inverse ratio, (W_tip/W_apex)^4≥k⁴(1−T²)(1−z²)≥(.89)^4(1−(.82)^2)(1−(5/6)^2)=62804983241/10^12>1/16. Forward ratio <sqrt2 as before. Thus global weight ratio <2 throughout this enlarged finite central shear slab.

## Compact rational checker

```python
from fractions import Fraction as F
C=lambda r:(1+r*r)/(1-r*r)
T=lambda r:2*r/(1+r*r)
rows=[('.328','.4','.9','3.54','.079','.90'),('.4','.414','.912','3.74','.071','.925'),('.414','.417','.9148','3.774','.0702','.930'),('.417','.418','.91529','3.789','.06965','.9312')]
for a,h,eta,eh,m,k in (map(F,row) for row in rows):
 M=((1-a)/(1+a))**2
 L=1-M/4-F(5,128)*M**2-F(7,512)*M**3/(1-M)
 U=1-m/4-F(5,128)*m*m
 v=(1+T(a))/eta-1
 assert v>0 and v*v>1-C(a)**-4
 assert (eh+1/eh)/2>C(h)**2 and 1/(eh*eh)>m
 assert eta*(L/U)**2>k*k and k*k*(1-T(h))>F(1,4)
 assert 17*T(h)**2<9
assert -15+F(107,4)*F(9,17)<0
assert -15+16*F(9,17)+F(81,15)<0
T,z=F(41,50),F(5,6)
assert -15+16*T*T+2*z*T-15*T*T*z*z+256*z*z*T/(17*T+z)==-F(95321,8310000)
assert F(89,100)**4*(1-T*T)*(1-z*z)==F(62804983241,10**12)>F(1,16)
```
