# Every positive-shear horizontal two-pair seam retains its shortest physical action

For each integer m≥1, parametrize Q=[[1,c],[c,b]] by
`b=1/(m²+1−2mτ), c=(m−τ)b,quad −1/2<τ<1/2.`
The two shortest reciprocal pairs are h=(1,0) and k=(m,1), by their unimodular normalized dual Gram [[1,τ],[τ,1]]. Let λ be their common length. The complete physical-minus-real-lateral-average correction has the uniform fixed-seam compact expansion
`
C = (π/(4 sqrt λ)) ρ^(5/2)e^(−2πλ/ρ)
    [S₂(m,τ)+ρ S₃(m,τ)/(2πλ)+O_C¹(ρ²)].
`
The earlier exact cubic S₂ has exactly one simple zero τ_m∈(0,1/2). The exact summed third relative coefficient is **strictly negative everywhere on the open seam, for every m≥1**. Thus at τ_m the first action is not lost; only its leading power changes to ρ^(7/2). No true larger action occurs on any of these positive-shear two-pair seams. This is a specific family of ties, not a theorem for arbitrary unimodular shortest-pair bases.

## Exact S₃ formula and positivity certificate

Set t=τ. The complete sum including both m2 simple-pole corrections is
`S₃=−N(m,t)/[108m⁴(1−t²)²]`, where
```
N = 360m⁸ + (576−1440t)m⁷
  + (780t⁵−1560t³+1665t²−948t+495)m⁶
  + (2340t⁵−5130t³+1512t²+1350t+216)m⁵
  + (780t⁵+4t⁴−1920t³+442t²+564t+274)m⁴
  + (−450t³+360t²−990t+216)m³
  + (−360t³+1665t²−1368t+495)m²
  + (1152t²−1440t+576)m −576t+360 .
```
Put m=1+x and t=y−1/2. For each x^j coefficient, write the degree-5 Bernstein coefficients in y∈[0,1]; their minima, for j=0,…,8, are exactly
`
14301/8, 68427/8, 161739/8, 58041/2, 224919/8, 155493/8, 74709/8, 2736, 360.
`
All are strictly positive. Since the Bernstein basis sums to one and x≥0, N>0 even on the closed τ interval. (The endpoint qualification concerns additional modes, not the sign of these two retained pairs.) The simpler identity at m=1 is S₃=−(975t³+1951t²+572t+892)/[27(t+1)²], and the same general polynomial exactly reproduces the separately checked m=2,3 seam results. Also S₃=−(10/3)m⁴/(1−t²)²+O(m³) uniformly on this algebraic t interval; this is a coefficient estimate only, not uniform small-ρ domination towards degenerate Grams.

## Derivation and moving zero

The nonaxis pair has distinct integer labels (m+1,1). With z²=1−t², its reciprocal-length-one frame components are a=(m+1,[(m+1)t−1]/z), b_source=(1,t/z), d'=((m+1)t−1,−(m+1)z). These follow by projecting h onto (t,−z) and using the covector conditions d'·a=0,d'·b_source=−1. The horizontal frame uses a=(1,(m+1−t)/z), b_source=(0,1/z), with the corresponding physical d'. The independent replay evaluates the general exact order-three Watson polynomial using the genuine integer-label distinct-node divided-difference formula for the nonaxis pair, with no phase rescaling at coincident nodes. The simple-pole m2 multiplier is included explicitly. Inserting the independently corrected horizontal coefficient in the same common length-one normalization gives N above. These are full retained-pair coefficients, not an extrapolation from m=1,2,3 or numerical sign samples.

The simple S₂ root and strict negativity of S₃ imply one local real equality crossing along each fixed seam:
`τcrit=τ_m−ρ S₃(m,τ_m)/(2π λ_m S₂′(m,τ_m))+O(ρ²)<τ_m.`
The exact shortest-shell action persists at the limiting tuned shape despite the lower prefactor zero. At the actual moving real-lateral-average zero the real remainder vanishes, but both unilateral lateral values still differ by the exact nonzero imaginary jump because q(a)−q(b_source)=1+2c>0. Neither this moving equality nor the negative third prefactor amounts to an action gap of the fixed-shape amplitude. At either τ endpoint a third shortest pair enters and the open two-pair formula is not a total shell claim. Uniformity is for compact subintervals of a fixed seam (or finite collections of m), not as m→∞ or towards those triple boundaries.

## Full symbolic coefficient replay

```python
import sympy as s
from math import factorial as F,comb
M=s.symbols('M',positive=True);n=M+1;m=s.Integer(1); K=s.symbols('K',real=True,nonzero=True); AA,BB,dx,dy=s.symbols('AA BB dx dy',real=True)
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
 out=moment(P3,labels); outs.append(out)

q=x*x+y*y; HH=-8*(d[0]*x+d[1]*y)*((n+m)*x+(AA+BB)*y)/((q+9)*(q+4)**3)
Smp=8*eval0(-HH/8-i*s.diff(HH,x)/2+s.diff(HH,y,2)/2)
G=s.factor(s.together(sum(outs)+Smp));

t,z=s.symbols('t z',real=True,nonzero=True); AA0=(t*(M+1)-1)/z;BB0=t/z;dx0=t*(M+1)-1;dy0=-(M+1)*z;
GO=s.factor(s.together(G.subs({AA:AA0,BB:BB0,dx:dx0,dy:dy0},simultaneous=True)).subs(z*z,1-t*t));print('nonaxis tie S3=',GO,flush=True)
T=s.Integer(1);al=(M+1-t)/z;r=1/z
N=-780*T**4*al-527*T**4*r-495*T**2*al**2*r+774*T**2*al*r**2-279*T**2*r**3-360*al**4*r+864*al**3*r**2-432*al**2*r**3-288*al*r**4+216*r**5
GS=s.factor(s.together(GO+N/(108*T**4*r)).subs(z*z,1-t*t));print('sum S3=',GS,flush=True)

```

## Short exact polynomial and Bernstein replay

```python
import sympy as s
M,t,u,v=s.symbols('M t u v');q=1-t*t;a=M+1-t
N0=780*M**6*t**5-1560*M**6*t**3+780*M**6*t+2340*M**5*t**5-780*M**5*t**4-4680*M**5*t**3+1560*M**5*t**2+2340*M**5*t-780*M**5+1560*M**4*t**5-1168*M**4*t**4-3120*M**4*t**3+2561*M**4*t**2+1560*M**4*t-1033*M**4-450*M**3*t**3+360*M**3*t**2-990*M**3*t+216*M**3-360*M**2*t**3+1665*M**2*t**2-1368*M**2*t+495*M**2+1152*M*t**2-1440*M*t+576*M-576*t+360
Nh=(780*a+527)*q*q+(495*a*a-774*a+279)*q+360*a**4-864*a**3+432*a*a+288*a-216
N=s.expand(N0+M**4*Nh)
print('N=',s.collect(N,M))
print('G1 numerator',s.factor(N.subs(M,1)))

assert s.expand(N.subs(M,2)-4*(34320*t**5+16*t**4-74940*t**3+43465*t*t-52404*t+53521))==0
assert s.expand(N.subs(M,3)-36*(33345*t**5+9*t**4-70965*t**3+45699*t*t-97516*t+113044))==0
assert s.expand(N.subs(M,1)-4*(t-1)**2*(975*t**3+1951*t*t+572*t+892))==0
NM=s.Poly(s.expand(N.subs(M,1+u)),u)
mn=[]
for j in range(9):
 vec=s.Poly(NM.nth(j).subs(t,v-s.Rational(1,2)),v)
 bs=[s.factor(sum(vec.nth(i)*s.binomial(k,i)/s.binomial(5,i) for i in range(k+1))) for k in range(6)]
 mn.append(min(bs))
assert mn==[s.Rational(14301,8),s.Rational(68427,8),s.Rational(161739,8),s.Rational(58041,2),s.Rational(224919,8),s.Rational(155493,8),s.Rational(74709,8),2736,360]
assert min(mn)>0
print(mn)

```

Independent full symbolic evaluation reproduced the complete coefficient, and independent rational Bernstein and specialization checks passed.
