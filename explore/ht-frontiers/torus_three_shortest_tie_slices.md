# Three explicit shortest-shell tie slices: cancelled first prefactor, no physical action gap

These shapes are bona fide **ties**, not limits of the unique-shortest theorem. Every slice below has two distinct reciprocal pairs sharing its shortest length. On each slice, their first summed possible coefficient has one exact zero; the summed *next* coefficient there is nonzero, so the first physical action is still the shortest Fourier action for every point of the open slice. This does not address arbitrary shortest tie bases or all-order cancellations on other slices.

Notation: Q=[[1,c],[c,b]], Δ²=b−c², T=Δ/√b for the horizontal length 1/T. For each slice the actual-minus-real-average correction has factored form
`
C= (π√T/4) ρ^(5/2)exp[−2π/(Tρ)]
    [S₂(sum)+ρ T S₃(sum)/(2π)+O_C¹(ρ²)].
`
There is no vertical pair on the open slices. The factored results follow by fixed-pair summation of the exact two Watson jets, m2 pole included. On compact subintervals the longer pairs have a strict gap by lattice reduction, and no moving shape causes a source's integer projected phase to drift.

## 1. Equal-source-norm tie c=−1/2, 1/3<b<1

The shortest pairs are ±(1,0) and ±(−1,1). They are a unimodular basis with reciprocal Gram τ=1/(2b)−1 strictly in (−1/2,1/2), which proves exactly this shortest list. They are respectively zero-b and zero-a label cases, not symmetry-equivalent for the ordered sources. In reciprocal length-one frames, the transverse parameters needed by both exact generic zero-label jets are α=(b−1/2)/sqrt(b−1/4), β=b/sqrt(b−1/4). Substituting and summing gives
`
S₂=−4(84b²−76b+13)/(27b(4b−1)),
S₃=−(6704b³−6076b²+1952b−195)/(54b(4b−1)²).
`
The sole S₂ zero in the interval is b0=(19+2sqrt(22))/42. There S₃=−736/9+448sqrt(22)/27<0 (sqrt(22)<69/14 already suffices). Thus the shortest action persists even there, with algebraic power ρ^(7/2) instead of ρ^(5/2). The real correction changes sign in a unique nearby curve confined to the tie slice,
`bcrit=b0−ρT_0 S₃(b0)/(2π S₂′(b0))+O(ρ²)<b0,`
because S₂′ and S₃ are both negative. Here source norms are equal for all b, so the two positive-ray lateral values coincide; the comparison is to the positive-ray Borel–Laplace value, not to an assumed convergent original Taylor series at the crossing (that interior shape is nonentire). The closed endpoints are previously treated exceptional hexagonal shapes up to scale; no uniform two-shell formula through them is asserted.

## 2. Unequal-norm tie b=(4c−1)/3, 5/14<c<1/2

The shortest pairs are ±(1,0) and ±(2,1). Along this line both norms have numerator b, and in this unimodular basis τ=2−c/b lies strictly between −1/2,+1/2 on the displayed open interval. The nonaxis has distinct labels (3,1). Exact sums are
`
S₂=−(12016c³−19648c²+9712c−1495)/[18(c−1)(3c−1)(4c−1)],
S₃=−(1631376c⁵−4685568c⁴+5397568c³−2892033c²+725124c−69061)/
       [432(c−1)²(3c−1)²(4c−1)].
`
Let L be the numerator cubic in S₂ without its displayed minus sign. There is exactly one root c0 on this tie slice (exact Sturm count), in (4365/10000,4366/10000) by opposing rational endpoint signs. Reduce the **signed** numerator of S₃ modulo L: the result is
`−2(45781793655920c²−32989282291244c+5906356391217)/423564751.`
The bracket is positive and increasing on the root enclosure by exact endpoint evaluation and its linear derivative. Since the S₃ denominator is positive, S₃(c0)<0. Thus the root is only a prefactor cancellation, not an action gap; S₂′(c0)<0, and the real-lateral-average zero curves below it linearly in ρ along the tie slice as in case 1.

## 3. Unequal-norm tie b=(6c−1)/8, 7/26<c<5/14

The shortest pairs are ±(1,0) and ±(3,1), with τ=3−c/b∈(−1/2,1/2). The nonaxis labels are (4,1). Here
`
S₂=−4(119712c³−123804c²+41164c−4415)/[81(2c−1)(4c−1)(6c−1)],
S₃=−(43206912c⁵−76509216c⁴+53821512c³−18440460c²+3076510c−200603)/
       [486(2c−1)²(4c−1)²(6c−1)].
`
The cubic has exactly one root c0 in the open tie interval by Sturm, with rational bracket (3220/10000,3221/10000). Reduce the signed numerator of S₃ modulo that cubic to get
`−2(343687475256108c²−172548452113652c+21878548705723)/1939096223.`
Again its bracket is positive/increasing on the enclosure; S₃(c0)<0, S₂′(c0)<0, and the same no-gap and oriented real-lateral-average crossing conclusions follow. In both unequal-norm cases q(a)−q(b_source)=1+2c>0, so the exact nonzero imaginary lateral jump remains at the real equality curve. This is not an equality to either lateral value, and the two smaller physical-or-lateral scales are not identified.

## Exact replay structure and portable checks

The horizontal and zero-a-label S₃ formulas are from independently replayed complete Watson jets including the m2 correction. Their combination for case 1 requires only substitution of α,β above and the rational root relation. In cases 2 and 3 the calculation below uses the explicit distinct-label complex phase derivative formula at integer labels, with the complete cubic-residue third coefficient and separate simple-pole m2 correction. At the tie the length-one coordinate rescaling is identical for both retained pairs, so the third coefficients can be added directly; comparing unrescaled coefficients of different norms would not be valid. No repeated-label Laurent 4π rescaling is used for the nonaxis vectors.

### Positive-shear m=2 tie
```python
import sympy as s
from math import factorial as F,comb
n=s.Integer(3);m=s.Integer(1); K=s.symbols('K',real=True,nonzero=True); AA,BB,dx,dy=s.symbols('AA BB dx dy',real=True)
x,y=s.symbols('x y'); i=s.I; t=s.symbols('t:3',real=True)
from functools import lru_cache
@lru_cache(None)
def Dder(labels,j,k):
 a,b=[l for l in range(3) if l!=j]
 return (-1)**k[j]*sum(s.Rational(comb(k[j],u)*F(k[a]+u)*F(k[b]+k[j]-u),1)/(labels[j]-labels[a])**(k[a]+u+1)/(labels[j]-labels[b])**(k[b]+k[j]-u+1) for u in range(k[j]+1))
def moment(p,labels):
 total=[]
 for j in range(3):
  ll=[]
  for d,coeff in s.Poly(s.expand(p.subs(t[j],t[j]+1)),*t).terms():
   degree=sum(d)+2
   c=s.re(coeff*i**(-degree))
   if c:ll.append(2*c/K**degree*Dder(tuple(labels),j,d))
  total.append(s.factor(s.together(sum(ll))))
 return s.factor(s.together(sum(total)))
eval0=lambda p:s.factor(p.subs({x:-i,y:0}))
a=s.Matrix([n,AA]);b=s.Matrix([m,BB]);d=s.Matrix([dx,dy])
outs=[]
for vs,I,labels in [([a,b,-b],b,[n,m,-m]),([b,a,-a],a,[m,n,-n])]:
 q=x*x+y*y; H=-2*(d[0]*x+d[1]*y)*(I[0]*x+I[1]*y)/(q*(q+4))
 U=15*H/8+3*i*s.diff(H,x)/2+s.diff(H,y,2)/2
 D=5*H/4+i*s.diff(H,x)/2
 c=sum((z*w for z,w in zip(t,vs)),s.zeros(2,1));V=sum(z*w.dot(w) for z,w in zip(t,vs))-c.dot(c)
 derv=lambda p,k:sum(comb(k,j)*c[0]**j*c[1]**(k-j)*eval0(s.diff(p,x,j,y,k-j)) for j in range(k+1))
 e=K*K*V/2
 P3=-K**3*derv(H,3)/6+K**3*V*derv(D,1)+K*K*derv(U,2)/2-e*(K*K*derv(H,2)/2-K*K*V*eval0(D)-K*derv(U,1))+e*e*(eval0(U)-K*derv(H,1))/2+(K**4*V*V/8-e**3/6)*eval0(H)
 out=moment(P3,labels); print('group',out,flush=True);outs.append(out)

q=x*x+y*y; HH=-8*(d[0]*x+d[1]*y)*((n+m)*x+(AA+BB)*y)/((q+9)*(q+4)**3)
Smp=8*eval0(-HH/8-i*s.diff(HH,x)/2+s.diff(HH,y,2)/2)
G=s.factor(s.together(sum(outs)+Smp));print('m=2 nonaxis general S3=',G,flush=True)
cc=s.symbols('cc');bb=(4*cc-1)/3; ds=s.factor(bb-cc*cc); dm=s.sqrt(ds);ll=bb/ds
tia={AA:(2*ds-(1-2*cc)*(1+cc))/dm,BB:(2*ds-(1-2*cc)*cc)/dm,dx:(2-(1-2*cc)*(1+cc)/ds)/ll,dy:-3/(dm*ll)}
GO=s.factor(G.subs(tia,simultaneous=True));print('m=2 nonaxis tie S3=',GO,flush=True)
T=s.sqrt(ds/bb);al=(bb+cc)/s.sqrt(bb);r=s.sqrt(bb)
N=-780*T**4*al-527*T**4*r-495*T**2*al**2*r+774*T**2*al*r**2-279*T**2*r**3-360*al**4*r+864*al**3*r**2-432*al**2*r**3-288*al*r**4+216*r**5
GS=s.factor(GO+N/(108*T**4*r));print('sum S3=',GS,flush=True)
P=12016*cc**3-19648*cc**2+9712*cc-1495
Nr,Dr=s.fraction(GS); print('remainder',s.factor(s.rem(Nr,P,cc)),flush=True)
print('numeric',s.N(GS.subs(cc,s.Float('.436585475838753'))),flush=True)

```

### Positive-shear m=3 tie
```python
import sympy as s
from math import factorial as F,comb
n=s.Integer(4);m=s.Integer(1); K=s.symbols('K',real=True,nonzero=True); AA,BB,dx,dy=s.symbols('AA BB dx dy',real=True)
x,y=s.symbols('x y'); i=s.I; t=s.symbols('t:3',real=True)
from functools import lru_cache
@lru_cache(None)
def Dder(labels,j,k):
 a,b=[l for l in range(3) if l!=j]
 return (-1)**k[j]*sum(s.Rational(comb(k[j],u)*F(k[a]+u)*F(k[b]+k[j]-u),1)/(labels[j]-labels[a])**(k[a]+u+1)/(labels[j]-labels[b])**(k[b]+k[j]-u+1) for u in range(k[j]+1))
def moment(p,labels):
 total=[]
 for j in range(3):
  ll=[]
  for d,coeff in s.Poly(s.expand(p.subs(t[j],t[j]+1)),*t).terms():
   degree=sum(d)+2
   c=s.re(coeff*i**(-degree))
   if c:ll.append(2*c/K**degree*Dder(tuple(labels),j,d))
  total.append(s.factor(s.together(sum(ll))))
 return s.factor(s.together(sum(total)))
eval0=lambda p:s.factor(p.subs({x:-i,y:0}))
a=s.Matrix([n,AA]);b=s.Matrix([m,BB]);d=s.Matrix([dx,dy])
outs=[]
for vs,I,labels in [([a,b,-b],b,[n,m,-m]),([b,a,-a],a,[m,n,-n])]:
 q=x*x+y*y; H=-2*(d[0]*x+d[1]*y)*(I[0]*x+I[1]*y)/(q*(q+4))
 U=15*H/8+3*i*s.diff(H,x)/2+s.diff(H,y,2)/2
 D=5*H/4+i*s.diff(H,x)/2
 c=sum((z*w for z,w in zip(t,vs)),s.zeros(2,1));V=sum(z*w.dot(w) for z,w in zip(t,vs))-c.dot(c)
 derv=lambda p,k:sum(comb(k,j)*c[0]**j*c[1]**(k-j)*eval0(s.diff(p,x,j,y,k-j)) for j in range(k+1))
 e=K*K*V/2
 P3=-K**3*derv(H,3)/6+K**3*V*derv(D,1)+K*K*derv(U,2)/2-e*(K*K*derv(H,2)/2-K*K*V*eval0(D)-K*derv(U,1))+e*e*(eval0(U)-K*derv(H,1))/2+(K**4*V*V/8-e**3/6)*eval0(H)
 out=moment(P3,labels); print('group',out,flush=True);outs.append(out)

q=x*x+y*y; HH=-8*(d[0]*x+d[1]*y)*((n+m)*x+(AA+BB)*y)/((q+9)*(q+4)**3)
Smp=8*eval0(-HH/8-i*s.diff(HH,x)/2+s.diff(HH,y,2)/2)
G=s.factor(s.together(sum(outs)+Smp));print('m=3 nonaxis general S3=',G,flush=True)
cc=s.symbols('cc');bb=(6*cc-1)/8; ds=s.factor(bb-cc*cc); dm=s.sqrt(ds);ll=bb/ds
tia={AA:(3*ds-(1-3*cc)*(1+cc))/dm,BB:(3*ds-(1-3*cc)*cc)/dm,dx:(3-(1-3*cc)*(1+cc)/ds)/ll,dy:-4/(dm*ll)}
GO=s.factor(G.subs(tia,simultaneous=True));print('m=3 nonaxis tie S3=',GO,flush=True)
T=s.sqrt(ds/bb);al=(bb+cc)/s.sqrt(bb);r=s.sqrt(bb)
N=-780*T**4*al-527*T**4*r-495*T**2*al**2*r+774*T**2*al*r**2-279*T**2*r**3-360*al**4*r+864*al**3*r**2-432*al**2*r**3-288*al*r**4+216*r**5
GS=s.factor(GO+N/(108*T**4*r));print('sum S3=',GS,flush=True)
P=119712*cc**3-123804*cc**2+41164*cc-4415
Nr,Dr=s.fraction(GS); print('remainder',s.factor(s.rem(Nr,P,cc)),flush=True)
print('numeric',s.N(GS.subs(cc,s.Float('.322036545773048'))),flush=True)

```

Independent cold replay reproduced both complete positive-shear third coefficients and exact polynomial remainders. Separate exact Sturm, root bracket, derivative-direction, and radical sign checks passed on all three slices.
