# Local normal form and orientation at the certified real endpoint fold
Fixed physical b=6/5. Let (t_e,ξ_e) be the certified double point, .8151297<t_e<.8151298 and ξ_e in (−7.15,−6.90); denote a=H_t(t_e,ξ_e)>0, c=H_{ξξ}(t_e,ξ_e)>0. Exact old tube derivative witness [the exact stationary strip](FOUR_TERMINAL_GLOBAL_FIRST_REAL_FOLD.md). H real analytic, by pinned angular integral on q<1, so IFT gives unique analytic stationary phase χ(t) with Hξ(t,χ(t))=0; m(t)=H(t,χ(t)) satisfies m(t_e)=0 and m'(t_e)=a>0. Taylor in y at stationary phase is exact:
    H(t,χ(t)+y)=m(t)+y² A(t,y),
    A(t,y)=∫₀¹(1−s)Hξξ(t,χ(t)+s y)ds,
    A(t_e,0)=c/2>0.
u=y sqrt(A) is an analytic local coordinate with positive ∂_y u at center. Thus normal form m(t)+u²=0. For t<t_e sufficiently close, exactly two real local simple roots; for t=t_e the local phase root is double; for t>t_e sufficiently close there are none locally. Fixed b and local phase essential. This does not say all real roots disappear globally or at other ratios. The known actual negative phase ξ=-7 and positive ξ=12 at b=6/5,t=.815 already force a real phase root before t_e, hence “first multiple real phase root”, never “first real root”.
Let h=t_e−t and λ=sqrt(2a/c)>0. Real branches:
    ξ±(t)=ξ_e±λ sqrt(h)+β h+O(h^(3/2)),
    β=H_{tξ}/c−H_{ξξξ}a/(3c²), derivatives at center.
Derivation: set r=sqrt(h), u=±r sqrt(−m(t_e−r²)/r²). This is analytic in ±r, so branch gap has only odd powers: ξ+−ξ−=2λ sqrt(h)+O(h^(3/2)). Substituting relation into H Taylor at order r³ gives β. Branches terminate at fold as t increases; complex conjugate continuation above, if used, follows analytically from r=i sqrt(t−t_e), but no global complex claim.
For parameterized b near endpoint, write fold t_e(b) as old transverse local branch; same normal form with h=t_e(b)−t. Local disappearance at fixed b=6/5 does not rule out pairs at inward b whose fold time is larger.

## Tight directed coefficient replay PASS (derivative-only, no center solve)
At b=6/5, uniform t∈[.8151297,.8151298], ξ∈[−7.15,−6.90]:
  H_t ∈ [25304547156,26176964071]×10^-12.
  Hξξ ∈ [13577139,18326470]×10^-12.
  Normal-form coefficient λ∈[52.550260,62.096983] in original t and ξ coordinates.
Use pinned U and exact angular moments. Recenter q about .823 and ξ about −7; retain q shift degree10 and exp(ξ+7) degree16, angular m<=320, exp(−7) degree52. Integrate each coefficient against the exact arcsine x and uniform s weights. Compose the affine fixed-z physical q into k before Bernstein bounds; differentiate only the resulting retained polynomial (one k, two ξ), with independent derivative-specific analytical tails. The one-sided error cap 4e−12 is for the derivative fields before the positive k-to-t scaling (conservative). Exact tail details: discarded angular absolute with one q derivative bounded by Σ_{m>M}(2m+1)(m+1)qmax^(m−1), successive ratio <.84. Shift remainder for derivative is radQ^D Σ_{m>D} α_m m binom(m−1,D)qmax^(m−1−D), with non-derivative bounded by radQ/(D+1) times the same. Alternating exp(−7 sx) remainder≤7^(N+1)/(N+1)!. Uniform remainder through two derivatives in v=ξ+7 bounded by radV^(L−1)/(L−1)!/(1−radV/L). Product prefactor 2^14 UN dominates all binomial derivative sums: with |ξ|<8, ξ^j derivatives at orders 0,1,2 bounded 512,192,48; exp(v sx) derivatives ≤2 before truncation and ≤3 for retained; center exp≤1 exact and ≤2 retained; ∂k U norm≤5 UN, ∂k q <2. For exp-tail steps, angular and single derivative bounds each no greater than (1−qmax)^−4, including tiny recenter error; angular steps retain exact exponential. This verifies the conservative common error bound in replay.
The old Hξ face margins imply distance from χ(t_e) to either phase boundary at least (965968×10^-12)/(18326470×10^-12). Strict convexity then gives H(t_e, either phase face)>18860×10^-12. Motion allowed through full t bracket at either face ≤2618×10^-12, so both H phase faces remain >16e−9. Therefore for every t∈[.8151297,t_e) exactly two simple roots inside the full old phase tube, one each side of χ(t); at t_e exactly one double there; for every t∈(t_e,.8151298] none there. The stationary-center displacement is bounded on both sides by 52.550260 sqrt(t_e−t) ≤ |ξ±−χ(t)| ≤ 62.096983 sqrt(t_e−t). These are not global root counts, and no new center fold solve was performed.
```python
from fractions import Fraction as F
from itertools import product
from math import comb,factorial,lcm
from functools import lru_cache
from pathlib import Path
from hashlib import sha256
import sys,json
r=Path(sys.argv[1]).read_bytes()
assert sha256(r).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
U=json.loads(r)
UN=sum(F(abs(n),d) for terms in U for _,n,d in terms);assert UN==65084
N,M,D,L=52,320,10,16
q0=F(823,1000);qmax=F(33,40);radV=F(3,20)
z=F(5,6);t0,t1=map(F,['.8151297','.8151298']);k0,k1=t0/(1+t0),t1/(1+t1)
v0,v1=map(F,['-.15','.10'])
qa,qb=(1+z)*k0,(1+z)*k1;assert F(4,5)<qa<=qb<qmax and q0<qmax
radQ=max(abs(qa-q0),abs(qb-q0))
Nf=factorial(N)
W=[comb(2*i,i) for i in range(M+N+L+20)]
pow4=[4**i for i in range(len(W))]
mu=[F(a,b) for a,b in zip(W,pow4)]
alpha=[(2*m+1)*mu[m] for m in range(M+1)]
@lru_cache(None)
def rawmoment(d,i):
 ell=lcm(*(d+n+1 for n in range(N+1)))
 weights=[(-7)**n*(Nf//factorial(n))*(ell//(d+n+1))*pow4[N-n] for n in range(N+1)]
 return [alpha[m]*F(sum(w*W[i+m+n] for n,w in enumerate(weights)),Nf*ell*pow4[N+i+m]) for m in range(M+1)]
@lru_cache(None)
def centered(d,i):
 C=rawmoment(d,i)
 return [sum(C[m]*comb(m,e)*q0**(m-e) for m in range(e,M+1)) for e in range(D+1)]
@lru_cache(None)
def Kraw(d,i):
 B=centered(d,i)
 return [sum(B[e]*comb(e,k)*(1+z)**k*(-q0)**(e-k) for e in range(k,D+1)) for k in range(D+1)]
P={}
for j,u in enumerate(U):
 terms={}
 for (ix,iz,ik),n,d in u:terms[ix,ik]=terms.get((ix,ik),0)+F(n,d)*z**iz
 for (ix,ik),val in terms.items():
  if not val:continue
  for ell in range(L+1):
   Wk=Kraw(j+ell,ix+ell)
   for a in range(j+1):
    c=val*F(comb(j,a)*(-7)**(j-a),factorial(ell))
    for k,w in enumerate(Wk):
     ij=ik+k,ell+a;P[ij]=P.get(ij,0)+c*w
def bern(J):
 deg=(max(i for i,j in J),max(j for i,j in J))
 for axis,dd in enumerate(deg):
  a,b=((k0,k1),(v0,v1))[axis]
  C=[[sum(F(comb(g,c)*comb(h,c),comb(dd,c))*a**(g-c)*(b-a)**c for c in range(min(g,h)+1)) for g in range(dd+1)] for h in range(dd+1)]
  J={ix:sum(J.get(ix[:axis]+(n,)+ix[axis+1:],0)*C[ix[axis]][n] for n in range(dd+1)) for ix in product(*(range(d+1) for d in deg))}
 return min(J.values()),max(J.values())
qR=sum(alpha[m]*m*comb(m-1,D)*qmax**(m-1-D) for m in range(D+1,M+1))*radQ**D
qTail=F((2*M+3)*(M+2))*qmax**M/(1-F(84,100))
assert F((2*M+5)*(M+3),(2*M+3)*(M+2))*qmax<F(84,100)
eR=F(7**(N+1),factorial(N+1))
vR=radV**(L-1)/factorial(L-1)/(1-radV/L)
err=2**14*UN*(qR+qTail+(eR+vR)/(1-qmax)**4)
print('absolute derivative error ceiling 1e12',(10**12*err).__ceil__(),flush=True)
a,b=bern({(i-1,j):i*w for (i,j),w in P.items() if i})
a-=err;b+=err;Alo=a/(1+t1)**2;Ahi=b/(1+t0)**2
u,v=bern({(i,j-2):j*(j-1)*w for (i,j),w in P.items() if j>=2})
Blo=u-err;Bhi=v+err
assert Alo>0 and Blo>0
print('H_t directed 1e12',(10**12*Alo).__floor__(),(10**12*Ahi).__ceil__(),flush=True)
print('H_xixi directed 1e12',(10**12*Blo).__floor__(),(10**12*Bhi).__ceil__(),flush=True)
from math import isqrt
Q=10**6
for x,up in [(2*Alo/Bhi,False),(2*Ahi/Blo,True)]:
 n=isqrt(x.numerator*Q**2//x.denominator)
 print('splitting coefficient','upper' if up else 'lower',n+(1 if up else 0),'/1e6',flush=True)

```
```text
absolute derivative error ceiling 1e12 4
H_t directed 1e12 25304547156 26176964071
H_xixi directed 1e12 13577139 18326470
splitting coefficient lower 52550260 /1e6
splitting coefficient upper 62096983 /1e6

```

## Exact narrow enclosure of the first fold phase
At b=6/5 and every t in [.8151297,.8151298], exact directed Hξ at phase −7.00526735 is ≤−422·10^−15 and at −7.00524526 is ≥455·10^−15. Since Hξξ is strictly positive on the existing wider phase tube, its unique stationary phase χ(t) lies strictly between these new faces. In particular ξ_e is in that open interval, width 2.209·10^−5 (previously .25). Original normalizer and coordinates. No recomputation of the center witness, density atlas or source signs.

Proof replay is the previous pinned U compiler and conservative common derivative error verbatim, followed by coefficient differentiation and exact one-dimensional Bernstein enclosures in k on each phase face. Bisection only selects rational faces; the final strict signs at exact rational decimals are asserted independently, so no interpolation or numerical candidate is used as a proof. Requires Python3 and scaled_u.json with exact SHA pinned in script. Independent exact replay passed.
```python
from fractions import Fraction as F
from itertools import product
from math import comb,factorial,lcm
from functools import lru_cache
from pathlib import Path
from hashlib import sha256
import sys,json
r=Path(sys.argv[1]).read_bytes()
assert sha256(r).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
U=json.loads(r)
UN=sum(F(abs(n),d) for terms in U for _,n,d in terms);assert UN==65084
N,M,D,L=52,320,10,16
q0=F(823,1000);qmax=F(33,40);radV=F(3,20)
z=F(5,6);t0,t1=map(F,['.8151297','.8151298']);k0,k1=t0/(1+t0),t1/(1+t1)
v0,v1=map(F,['-.15','.10'])
qa,qb=(1+z)*k0,(1+z)*k1;assert F(4,5)<qa<=qb<qmax and q0<qmax
radQ=max(abs(qa-q0),abs(qb-q0))
Nf=factorial(N)
W=[comb(2*i,i) for i in range(M+N+L+20)]
pow4=[4**i for i in range(len(W))]
mu=[F(a,b) for a,b in zip(W,pow4)]
alpha=[(2*m+1)*mu[m] for m in range(M+1)]
@lru_cache(None)
def rawmoment(d,i):
 ell=lcm(*(d+n+1 for n in range(N+1)))
 weights=[(-7)**n*(Nf//factorial(n))*(ell//(d+n+1))*pow4[N-n] for n in range(N+1)]
 return [alpha[m]*F(sum(w*W[i+m+n] for n,w in enumerate(weights)),Nf*ell*pow4[N+i+m]) for m in range(M+1)]
@lru_cache(None)
def centered(d,i):
 C=rawmoment(d,i)
 return [sum(C[m]*comb(m,e)*q0**(m-e) for m in range(e,M+1)) for e in range(D+1)]
@lru_cache(None)
def Kraw(d,i):
 B=centered(d,i)
 return [sum(B[e]*comb(e,k)*(1+z)**k*(-q0)**(e-k) for e in range(k,D+1)) for k in range(D+1)]
P={}
for j,u in enumerate(U):
 terms={}
 for (ix,iz,ik),n,d in u:terms[ix,ik]=terms.get((ix,ik),0)+F(n,d)*z**iz
 for (ix,ik),val in terms.items():
  if not val:continue
  for ell in range(L+1):
   Wk=Kraw(j+ell,ix+ell)
   for a in range(j+1):
    c=val*F(comb(j,a)*(-7)**(j-a),factorial(ell))
    for k,w in enumerate(Wk):
     ij=ik+k,ell+a;P[ij]=P.get(ij,0)+c*w
def bern(J):
 deg=(max(i for i,j in J),max(j for i,j in J))
 for axis,dd in enumerate(deg):
  a,b=((k0,k1),(v0,v1))[axis]
  C=[[sum(F(comb(g,c)*comb(h,c),comb(dd,c))*a**(g-c)*(b-a)**c for c in range(min(g,h)+1)) for g in range(dd+1)] for h in range(dd+1)]
  J={ix:sum(J.get(ix[:axis]+(n,)+ix[axis+1:],0)*C[ix[axis]][n] for n in range(dd+1)) for ix in product(*(range(d+1) for d in deg))}
 return min(J.values()),max(J.values())
qR=sum(alpha[m]*m*comb(m-1,D)*qmax**(m-1-D) for m in range(D+1,M+1))*radQ**D
qTail=F((2*M+3)*(M+2))*qmax**M/(1-F(84,100))
assert F((2*M+5)*(M+3),(2*M+3)*(M+2))*qmax<F(84,100)
eR=F(7**(N+1),factorial(N+1))
vR=radV**(L-1)/factorial(L-1)/(1-radV/L)
err=2**14*UN*(qR+qTail+(eR+vR)/(1-qmax)**4)

# Monotonic H_xi in phase is already independently certified on the full tube.
J={(i,j-1):j*w for (i,j),w in P.items() if j}
def atv(v):
 return {i:sum(w*v**j for (kk,j),w in J.items() if i==kk) for i in range(max(i for i,j in J)+1)}
def kbern(poly):
 d=max(poly)
 return [sum(poly[g]*sum(F(comb(g,c)*comb(h,c),comb(d,c))*k0**(g-c)*(k1-k0)**c for c in range(min(g,h)+1)) for g in poly) for h in range(d+1)]
def at(v):
 C=kbern(atv(v))
 return min(C)-err,max(C)+err
# Conservative bisection twice: lower accepted negative and upper accepted positive.
e=[]
for high in (False,True):
 l,r=v0,v1
 for _ in range(23):
  m=(l+r)/2
  a,b=at(m)
  if high:
   if a>0:r=m
   else:l=m
  else:
   if b<0:l=m
   else:r=m
 e.append(r if high else l)
g=10**8
lo=F((g*(e[0]-7)).__floor__(),g);hi=F((g*(e[1]-7)).__ceil__(),g)
a,b=at(lo+7);c,d=at(hi+7)
print('H_xi uniform phase bracket',lo,hi,float(lo),float(hi),flush=True)
print('directed signed faces ×1e15',(10**15*b).__ceil__(),(10**15*c).__floor__(),flush=True)
assert b<0<c
```
Output: H_xi uniform phase bracket -140105347/20000000 -350262263/50000000; directed signed faces ×1e15 -422 455.
