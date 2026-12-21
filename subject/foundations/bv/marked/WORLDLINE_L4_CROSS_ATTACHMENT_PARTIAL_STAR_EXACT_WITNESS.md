# Exact first nonzero contact of the cross-attachment four-loop graph

Canonical simple graph: 01 02 03 04 12 13 24 35 45. Put x=2,w=3,y=1,b=4,a=5, fix vertex 0, use blocks (x,w,y,b,a) and oriented increments [x,w,y,y−x,y−w,b,b−x,a−w,b−a]. This edge order is an even permutation of the canonical order; H=1 edge reversal has no effect. The cutoff-independent unweighted exterior Ward sum, without graph or Lie weights, has the exact witness

    Λ[(z_a−(z_w+z_b)/2) z_x² z_w]
     = i π^(19/2) (194/315 − 17π²/360).

This is strictly positive imaginary (π²<10). It proves this graph has a nonzero exterior tensor, but does not evaluate its remaining nine possible tensor directions.

## Partial star with an angular third factor

The outer two-edge arm contracts to iπ² (u_b−u_w)/|b−w| by the general short-arm theorem. At the two remaining interior sites, y has an ordinary three-edge star and b has a two-edge star times precisely that angular scalar; both have the same terminals 0,x,w. Put A=|x|, B=|w|, C=|x−w|, P=A+B+C, Z=z_x, W=z_w, U=u_x,V=u_w. Define D=∂_Z∂_V−∂_W∂_U. In both stars the initial 0-terminal derivative is converted to the negative sum of the x,w terminal derivatives. For the b star this is legitimate even in the weighted scalar, since u_b−u_w is translation invariant; for derivatives in terminals 0,x, u_w is fixed prior to that conversion.

Strip −Γ(3/2) per edge and use O_i=2∂_(z_i)du_i−(1/2)∂_(u_i)dbar z_i at terminal i, where the differential slots are actually internal-minus-terminal. The pure internal (dbar z_b,du_b) coefficient of the first two terminal operators is ∂_(z_0)∂_(u_x)−∂_(u_0)∂_(z_x), i.e. D. Applying the vector Coulomb star to (u_b−u_w) gives stripped scalar −4π M with

    M=D[((U−2V) log P − (B U+A V)/P)/3].

There is no derivative of the third Coulomb factor in the original b integral: the original derivatives are in 0,x only. Conversion after integration differentiates the explicit translated coefficients, not just side lengths.

On the x-cutoff face the x anti/top slots are filled by the direct x edge and the cutoff derivative. At y the first two slots fill its internal anti/top block as for b, and the third slot necessarily comes from the external w differential with a minus sign. Consequently y has residual w form −(−4π)[2 F_W du_w−F_V dbar z_w/2] where F=D log P. Wedge with the direct w primitive, placed before the y star in the edge order. Its stripped coefficient (before the explicit y external-slot minus and the two −4π normalizations) is

    (bar W F_V/2 − V F_W)/B³.

There are no competing anti-top allocations on this face. After angular averaging write the resulting reduced shape integral as

    I = ∫_{|B−C|<1<B+C} (C/B²)
           E_dir[ Z² W M (bar W F_V/2 − V F_W)] dB dC,

at A=1. The B factor in the spherical side measure 2π B C dB dC must be kept. The compact Ward signs, real/complex volume conversions, radial cutoff derivative, two Coulomb constants, angular measure and iπ² arm factor are the same as in the independently audited twin-star seven-sector packet. Its prefactor is −16iπ^(19/2), including the factor 2 from antisymmetric twin-star pairing. Here that factor 2 is absent and exactly one star, rather than two, takes an external differential with a minus sign. All movements of internal anti-top blocks are even. Thus this prefactor is +8iπ^(19/2).

## Cutoff comparison and exact arithmetic

At distinct terminals the direct b extraction is absolutely integrable: the angular factor is bounded, and the convolution of the two inverse-square radial majorants is O(A^-1), independently of w. The y star is absolutely bounded by the integral of the three inverse-square factors; for one closest terminal pair at distance e and the other distances comparable to L≥e it is O(e^-1 L^-2), by splitting near the pair, near the distant terminal, and at infinity. The same bounds are uniform for the original finite-width primitive majorants. On the x face the extra W factor kills the near-w=0 power and the w≈x singularity is only C^-1; at large w the factor W times the w direct primitive and y-star decay gives integrable radial O(B^-1) per dyadic shell. Restoring the x scale gives exact critical scaling. On the w-cutoff face with x compact and |w|=R large, the b and y products together are O(A^-2 R^-2); x direct edge adds A^-2, the test adds A²R, and direct w edge, cutoff derivative, and shell volume together add O(1). The resulting bound O(A^-2/R) is uniformly integrable in x and vanishes. The internal b/y cutoffs can be removed first with terminals compact: a derivative of a shell cutoff supplies R^-1, b and y tails supply R^-4 and R^-6 respectively, and shell volumes supply R³. Bounds in the remaining small-terminal charts are precisely the already-integrable A^-2/C^-1 or B^-2 estimates above after restoring the test factors. The short arm is removed by the canonical symbol theorem. This compares the finite radial-face computation to the common compact Ward contact, without using a conditionally assigned unweighted real star.

The attached exact replay computes the sphere moments and elementary shape integral. On u=B+C, v=B−C use symmetric rational partial fractions in v and t=(u−1)/(u+1). The integral equals 97/1260−17π²/2880. Endpoint cancellations are handled by combining the rational antiderivative with Q log t after integrating higher poles by parts; there is no separate assignment to divergent rational pieces. All graph/phase factors precede the rational quadrature.
## Exact symbolic replay

```python
import sympy as S
from sympy.polys.fields import field
from sympy.polys.rings import ring
from sympy import QQ
K,A,B,C,L=field('A,B,C,L',QQ)
R,U,V,Z,W,Zb,Wb=ring('U,V,Z,W,Zb,Wb',K)
P=A+B+C
vs=[Z,W,U,V]
rates=[[Zb/(2*A),0,(Zb-Wb)/(2*C)],[0,Wb/(2*B),(Wb-Zb)/(2*C)],[U/A,0,(U-V)/C],[0,V/B,(V-U)/C]]
def df(f,x):return R.from_dict({k:v.diff(x) for k,v in f.items()})
def d(f,k):
 a,b,c=rates[k]
 return f.diff(vs[k])+a*df(f,A)+b*df(f,B)+c*df(f,C)+(a+b+c)/P*df(f,L)
def DD(f):return d(d(f,0),3)-d(d(f,1),2)

F=DD(R(L))
Jtop=(U-2*V)*L/3-(B*U+A*V)/(3*P)
M=DD(Jtop)
rows=[(j,Z**(3-j)*W**j*M*(Wb*d(F,3)/2-V*d(F,1))/B**2,None) for j in [1]]
As,Bs,Cs,Ls=S.symbols('A B C L')
nx,ny,nz,H,Uper,D=S.symbols('nx ny nz H Uper D')
Hval=(1+Bs*Bs-Cs*Cs)/2
def avg(p):
 x,y,p1,p2,q1,q2=p
 if p1+p2!=q1+q2:return 0
 U0=nz;V0=H*nz+Uper*nx
 pairs=[[1-U0*U0,H-U0*V0+S.I*Uper*ny],[H-U0*V0-S.I*Uper*ny,Bs*Bs-V0*V0]]
 v=U0**x*V0**y
 left=[p1,p2];right=[q1,q2]
 for i in range(2):
  for j in range(2):
   k=min(left[i],right[j]);left[i]-=k;right[j]-=k
   v*=pairs[i][j]**k
 out=0
 for n,f in S.Poly(S.expand(v),nx,ny,nz).terms():
  if any(i%2 for i in n):continue
  mm=S.prod(S.factorial2(i-1) for i in n)/S.factorial2(sum(n)+1)
  out+=f*mm
 return S.expand(out).subs(Uper**2,Bs*Bs-H**2).subs(H,Hval)

from functools import lru_cache
avg=lru_cache(None)(avg)
for label,TT,expected in rows:
 ans=0
 for p,f in TT.items():
  vv=avg(p)
  if vv!=0:ans+=S.cancel(vv*f.as_expr().subs(As,1))
 ans=S.factor(ans)
 u,v,t=S.symbols('u v t', positive=True)
 g=S.cancel((Cs*ans).subs({Bs:(u+v)/2,Cs:(u-v)/2})/2)
 even=S.cancel((g+g.subs(v,-v))/2)
 cd=S.cancel((u-v)**8*even);cs=[0]*8
 for j in range(8):
  cs[7-j]=S.factor((-1)**j*cd.subs(v,u)/S.factorial(j))
  cd=S.cancel(S.diff(cd,v))
 rem=S.cancel(even-sum(c*((u+v)**(-j)+(u-v)**(-j)) for j,c in enumerate(cs,1)))
 rp=S.Poly(rem,v); rr=sum(2*q/(m[0]+1) for m,q in rp.terms() if m[0]%2==0)
 F0=rr+sum(c*2*((u-1)**(1-j)-(u+1)**(1-j))/(j-1) for j,c in enumerate(cs,1) if j>=2)
 F1=2*cs[0]
 r0=S.apart(S.cancel(F0.subs(u,(1+t)/(1-t))*2/(1-t)**2),t)
 r1=S.apart(S.cancel(-F1.subs(u,(1+t)/(1-t))*2/(1-t)**2),t)
 simples={j:S.residue(r1,t,j) for j in [-1,0,1]}
 assert simples[0]==0
 f=S.cancel(r1-sum(s/(t-j) for j,s in simples.items()))
 Q=S.integrate(f,t,risch=True);Q=S.cancel(Q-Q.subs(t,0))
 assert S.cancel(S.diff(Q,t)-f)==0
 rat=S.integrate(S.cancel(r0-Q/t),t,risch=True)
 assert S.cancel(S.diff(rat,t)-r0+Q/t)==0
 low=S.limit(Q*S.log(t)+rat,t,0,dir='+')
 high=S.limit(Q*S.log(t)+rat,t,1,dir='-')
 Jval=S.simplify(high-low-simples[-1]*S.pi**2/12+simples[1]*S.pi**2/6)
 assert S.expand(Jval-(S.Rational(97,1260)-17*S.pi**2/2880))==0
 print(label, S.expand(8*Jval),flush=True)
```
