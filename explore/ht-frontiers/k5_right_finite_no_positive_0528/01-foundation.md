# Universal finite placement lemmas and streamlined radial transfer

This is the foundation supplement for a self-contained finite .528 proof. Its purpose is to replace external universal score and very-small-radius dependencies and streamline the intervening-radius connection. Independent from all Haar and positive-witness computations.

## Definitions and exact finite geometry

A right source consists of the apex 0 and tips r one right angle apart in the disk. Set R=2 atanh r, T=tanh R, C=cosh R, cosh H=C². The marker function is β(d)=e^(d/2)J1(e^(−2d))/π, J1(m)=∫₀¹ x²√((1−x²)(1−mx²)) dx. The placement sign is the sign of ΣW_i S_i, where projected axial positions are ℓ_i and signed transverse distances h_i. The physical weights are W_i=β(d_jk)√cosh h_i, and S_i=cosh X_i cosh Y_i−cosh(3Y_i/2), X_i=ℓ_i−(ℓ_j+ℓ_k)/2, Y_i=ℓ_j−ℓ_k. The omitted carrier is strictly positive. A common axial boost changes all ℓ by a common shift but leaves h fixed. Set ℓ_apex=0 and reflect transverse side if necessary; z=tanh h_apex≥0, d=√(1−z²). On the hyperboloid the apex has coordinates (cosh h,0,sinh h). A unit tangent of transverse component p and axial component q produces tip (C cosh h+sinh R·p sinh h, sinh R·q, C sinh h+sinh R·p cosh h). The two tangents are orthogonal. Thus tip geometric weights normalized by the apex are k D(p)^(1/4), D(p)=(1−T²)(1−z²)+(z+Tp)², k=β(R)√C/β(H). In the apex-extreme, toward-median chamber, order the toward and away tip transverses as −u,p (u,p≥0,p²+u²=1) and choose common axial sign so both axial components are positive. Their actual slopes are a_F=T d u/(1+Tzp), a_M=T d p/(1−Tzu). This also supplies a physical inverse reconstruction from the slope coordinates. In the core use |λ|≤3 simply as shorthand for z≤3/√13; no claim depends on an upper shear boundary.

## Universal weight lemmas, with actual certificates

Order ℓ_0≤ℓ_1≤ℓ_2 and set A=exp((ℓ_1−ℓ_0)/2),B=exp((ℓ_2−ℓ_1)/2). With t=(1,A,AB), 4S_i is r+r^−1+q+q^−1−2(z+z^−1), with r=t_i²t_j/t_k³,q=t_i²t_k/t_j³,z=t_j³/t_k³. Multiply negative weighted score by A³B³ and expand in x=A−1,y=B−1. The exact checker verifies nonnegative coefficients and strict positive axis terms for all weight cube vertices W∈{1,2}³ except (2,1,2), where subtracting the manifestly nonnegative 4(x−y)²+5(x²−y²)² leaves nonnegative coefficients and strict positive axis terms. By convexity this proves strict negativity whenever the ratio between all positive weights is ≤2, for any nonconstant projections. The same checker proves the cone W_median≥W_far≥0 and W_apex≤W_median+W_far after normalizing the median to 1: vertices (0,1,0),(1,1,0),(0,1,1),(2,1,1) in ordered coordinates. The cone is symmetric under exchanging the two extremes and also implies negativity when the median has largest weight. These cover all universal score invocations.

## Ties

If two positions coincide and the third differs by g, its score is cosh g−1 and both tied scores are −cosh(g/2)(cosh g−1). All three cannot tie for a noncollinear right source (the perpendicular geodesic contains at most the two tied points). If apex and tip tie, the other tip has transverse coordinate Z=C sinh h when apex height is h, so its weight relative to apex is ≤k≤1. Indeed k=√η·J_R/J_H, η=(1+T)/(1+tanh H)≤1; J_R≤J_H. If both tips tie, let h be their transverse midpoint height, D=cosh(H/2), C_A=C/D. The apex weight is ≤β(H)√(C_A cosh h), and the sum of the tips is ≥2β(R)√cosh h cosh(H/4) by concavity of sqrt(cosh a±t sinh a) sum (a=H/2, |t|≤1). Their squared ratio is ≤[(1+m)/(1−m)]D/(1+D), m=e^(−2R), using e^H≤4D² and J_R≥√(1−m)J1(0). For R≥log 2, 2mD<1−m: it holds at log 2 since D=√(41/32)<3/2, and mD decreases since D'/D<1. For R≤log 2 use e^((H−R)/2)<59/50, J_H/J_R≤J1(0)/J1(1)=15π/32<3/2, and √C_A<9/8. Then their product <2, which bounds the apex weight by less than the tip sum. Thus every tie is strictly negative at finite placement.

## Elementary tiny-radius and beta guards

Differentiating β gives .5≤(logβ)'≤.5+m/[2(1−m)]=(1+coth d)/4: under tilted x²√(1−x²)√(1−m x²), the mean of x² is at most unweighted 1/2 by covariance with a decreasing tilt. The change of log √cosh height between any two vertices is ≤H/2. Therefore W_max/W_min≤exp((3H−R)/4)(1+C²)^(1/8), using sinh H/sinh R=√(1+C²). This increases in R (H′=2C/√(C²+1)>1); at r=.325 it is strictly <2 using e^H<2.685 and the check below. For .325≤r≤.328 use alternate ratio exp(H−R/2)J_H/J_R and exact envelopes e^(H−R/2)<1.93, m_H>.135, m_R<.26. With L(M)=1−M/4−5M²/128−7M³/[512(1−M)], U(m)=1−m/4−5m²/128, the Catalan moments of x² with the unweighted x²√(1−x²) density give J1(M)/J1(0)≥L(M), J1(m)/J1(0)≤U(m) (square root binomial tail coefficients decrease). Thus ratio <1.93 U(.135)/L(.26)<2. For .328 to .418 use the existing four explicit global-tip-ratio rows. The .418–.52 chamber uses k<.969, obtained from η≤η(.52)<.969² (η increases in this range as C^−2≤16/25; compare logs of (1+√(1−x))/(1+√(1−x²)) using 2x≤√(1+x)). The exact lower k rows for this chamber are the existing rational envelopes independently listed in the generic radial guard note. The .52–.528 chamber uses the dedicated exact generic-.531 beta intervals.

## Widened radial transfer (optional shortcut; does not use upper-shear cutoff or near-tie proximity)

The earlier fixed-slope derivative proof is valid on any connected strict residual chamber segment from r=.418 to .528. Keep σ,b fixed and use x=p/u, S=√(1+x²), t=Tz, A and B from the slope formula, L=SA. Then T²=t²+b²L². With t>.59, σ<.65, x<.374, refine x≤σ(1−t/S) to x<.283,S<1.042. Write E=−t_x/t>0. Exact inverse and nonfolding give T_x<0 and |T_x|≤t²E/T≤TE because L_x>0. Also xE≤S/t−1+2x/(1+x)<1.208. For the geometric loss D=a_m(M−ρF), M,F are fixed scores at fixed slopes, F>0 in residual s interval (.39,.595) by its quadratic, positive quartic and small remainder. Since ρ_x/ρ=−1/(2x) and (log a_m)_x=(α+1/x)/2>1/(2x), (log D)_x>1/(2x). Therefore ∂_T log Kcrit>1/(2TxE)>.5 still holds at T≤.826. The physical beta derivative yields (log k)_T≤[.5+(1−T)/(4T)+T/2−1/√(2−T²)]/(1−T²)<.456 on [.71,.826], by the two interval guard below. Thus ∂_T log(Kcrit/k)>.044. Starting from any strict positivity, this ratio stays above its starting value as r increases. The branch cannot escape before r=.528: x decreases; if x approached 0 then T→√(1+b²)>1, impossible, and b>0 ensures finite z<1. Continuity therefore gives strict positivity at any finite first limit, where the exact exclusions force the chamber still valid and nonfolding allows continuation. Thus positivity would transfer to r=.528, contradicted by the exact endpoint analysis.

## Standalone exact guards for this foundation

```python
from itertools import product
from math import comb
T=((0,0),(1,0),(1,1))
def s(i):
 j,k=(z for z in range(3) if z!=i)
 A,B,C=T[i],T[j],T[k]
 p=tuple(2*x+y-3*z for x,y,z in zip(A,B,C))
 q=tuple(2*x-3*y+z for x,y,z in zip(A,B,C))
 r=tuple(3*(y-z) for y,z in zip(B,C))
 return [(p,1),(tuple(-x for x in p),1),(q,1),(tuple(-x for x in q),1),(r,-2),(tuple(-x for x in r),-2)]
def neg(W):
 D={}
 for i,w in enumerate(W):
  for (a,b),u in s(i):
   a+=3;b+=3
   for j,k in product(range(a+1),range(b+1)):
    D[j,k]=D.get((j,k),0)-w*u*comb(a,j)*comb(b,k)
 return {k:v for k,v in D.items() if v}
vertices=list(product((1,2),repeat=3))+[(0,1,0),(1,1,0),(0,1,1),(2,1,1)]
for W in vertices:
 D=neg(W); E=dict(D)
 if W==(2,1,2):
  for k,v in {(2,0):4,(0,2):4,(1,1):-8,(4,0):5,(0,4):5,(2,2):-10}.items(): E[k]=E.get(k,0)-v
 assert min(E.values())>=0
 assert any(a>0 and b==0 and v>0 for (a,b),v in E.items())
 assert any(a==0 and b>0 and v>0 for (a,b),v in E.items())
from fractions import Fraction as F
Q=F
C=lambda r:(1+r*r)/(1-r*r)
Tanh=lambda r:2*r/(1+r*r)
er=lambda r:(1+r)/(1-r)
r=Q('.325'); eh=Q('2.685')
assert (eh+1/eh)/2>C(r)**2
assert eh**6/er(r)**2*(1+C(r)**2)<2**8
r=Q('.328');eh=Q('2.713')
assert (eh+1/eh)/2>C(r)**2 and eh**2/er(r)<Q('1.93')**2 and 1/eh**2>Q('.135')
assert 1/er(Q('.325'))**2<Q('.26')
L=lambda M:1-M/4-Q(5,128)*M*M-Q(7,512)*M**3/(1-M)
U=lambda m:1-m/4-Q(5,128)*m*m
assert Q('1.93')*U(Q('.135'))/L(Q('.26'))<2
r=Q('.52'); eta=Q('.969')**2; z=(1+Tanh(r))/eta-1
assert z>0 and z*z<1-C(r)**-4
assert C(Q('.418'))**-2<Q(16,25)
assert Tanh(Q('.528'))<Q('.826') and Q('.826')*Q('1.208')<1
assert Tanh(Q('.418'))>Q('.71')
for a,b,c in [('.71','.77','.817'),('.77','.826','.843')]:
 a,b,c=map(Q,(a,b,c))
 assert c*c*(2-a*a)<1
 assert (Q(1,2)+(1-a)/(4*a)+b/2-c)/(1-b*b)<Q('.456')
er0=Q(2); eH=er0*Q(59,50)**2
assert (eH+1/eH)/2>Q(25,16)
assert Q(41,32)<Q(3,2)**2
assert Q(59,50)*Q(3,2)*Q(9,8)<2
assert 15*Q(22,7)/32<Q(3,2)
print("PASS universal score vertices, analytic small radius, widened radial map")
```
