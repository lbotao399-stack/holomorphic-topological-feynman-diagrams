# Complete seven-component tensor of the three-terminal four-loop graph

For the fixed H=T=1 graph with core hubs 0,y, tips x,w, cross-tip path through b and short path 0→a→b, keep blocks (y,x,w,b,a) and edges [y,x,y−x,w,y−w,b−x,w−b,a,b−a]. Write q=z_w−z_x, h=(z_x+z_w−z_y)/2, A_a=z_a−z_b/2. The complete exterior contact in units of iπ^(19/2) is
     
    witness               coefficient
    A_a q z_y²            32/35 − 17π²/180
    A_a q z_y z_b         −116/105 + 143π²/1260
    A_a q z_b²            4/21 − 3π²/140
    A_a q z_y h           −208/315 + 167π²/2520
    A_a q z_b h           32/105 − 19π²/504
    A_a q h²              13/45 − 187π²/5040
    A_a q³                −68/35 + 26π²/105 .
     
These are values on independent centered monomials, not derivative coefficients with hidden factorials. The a midpoint swap and cubic-arm identity reduce to one centered A_a times an arbitrary cubic; tip exchange selects odd q. The resulting sector is exactly the seven monomials displayed. No additional zero sector follows from those symmetries; all seven coefficients here are nonzero by irrationality of π². The reduction is for the exterior Leibniz sum, not a graph with external weights.

## Higher star moments, exact PDE construction

For three terminals r_i with opposite sides d_i, put P=Σd_i, t_i=d_i/P, and z_i their holomorphic components. Let C_n=E(Σ λ_i z_i)^n for λ distributed Dirichlet(1/2,1/2,1/2). For n=0,1,2,3 the renormalized x-star with test z_x^n equals
     
    J_n=−4π[C_n log P−R_n],
     
up to an ambiguity whose mixed three terminal derivatives with a top derivative vanish. For n=0,1, R₀=0, R₁=Σt_i z_i/3, recovering the [earlier scalar/vector formulas](WORLDLINE_L4_HUB_THIRD_TIP_LOG_PERIMETER_EXACT_WITNESS.md). For degree two:
     
    [z_i²]R₂ = t_i(t_i+3)/15,
    [z_i z_j]R₂ = 2(t_i t_j+t_i+t_j)/15   (i<j).
     
For degree three:
     
    [z_i³]R₃ = t_i(2t_i²+6t_i+15)/105,
    [z_i² z_j]R₃ = (2t_i² t_j+t_i²+3t_i t_j+3t_i+3t_j)/35   (i≠j),
    [z₁ z₂ z₃]R₃ = (−5+6 σ₂+12 σ₃)/105,
     
where σ₂=Σ_(i<j)t_i t_j and σ₃=t₁t₂t₃. The last coefficient is retained for the full PDE identity, even though after choosing the first terminal as origin its unshifted monomial vanishes. Exact PDE/coefficients are independently replayed in the moment-check script; they are not extrapolated from sample integration.

To justify the renormalization, the angular average at infinity of z_x^n times the product of Coulomb factors has no power divergence: all multipole terms of degree below n have insufficient phase charge. The logarithmic coefficient is 4π C_n. It can be extracted using e^(−ε|x|²) cutoff: Feynman parameters give conditional Gaussian holomorphic moment of its mean only, because complex same-helicity covariance is zero, and at the divergent scale the λ weight is Dirichlet(1/2,1/2,1/2). The scale coefficient is 2π C_n times log(1/ε), equivalent to 4π C_n log R in a spherical cutoff. The two finite parts differ only by a constant multiple of C_n, a pure holomorphic polynomial. In each terminal r_i, the renormalized J_n solves the distributional equation Δ_(r_i)J_n=−4π z_i^n/Π_(j≠i)|r_i−r_j|. Indeed apply the Coulomb fundamental solution under cutoff and note C_n is harmonic in each terminal. For distinct other terminals the right side is locally integrable; the proposed formulas have bounded slopes at a pair collision and give no added delta. Their PDE follows directly by differentiating side lengths, using Δf(A,B)=f_AA+f_BB+2cosθ f_AB+2f_A/A+2f_B/B and the product gradients of the holomorphic coefficients. The exact check is polynomial/rational identity, not just sampled.

With other terminals fixed, growth is O((1+|r_i|)^n log(2+|r_i|)) by common scaling and uniform local integrability when two normalized terminals approach each other. Harmonic differences are then polynomial of degree at most n in each separate terminal. They are jointly polynomial by local separate polynomiality and continuation on the configuration of distinct terminals; common scaling fixes total degree n, since both candidates have the same logarithmic anomaly. Common holomorphic rotation fixes phase n, hence the ambiguity is pure holomorphic, with no top-component dependence. All retained star operators have a top derivative and kill it. A center shift in the ball regularization can change only that harmless homogeneous polynomial moment ambiguity; alternatively the Gaussian renormalization and covariance identity justify using these moments consistently. This is why the star formula fixes the physical derivative despite the original scalar divergence.

## Differential and wedge replay

Set the first terminal at zero, retained ones y,b, abbreviate D_mix=∂_(u_b)∂_(z_y)−∂_(z_b)∂_(u_y) and j_n=J_n/(−4π). The b residual form of the n-weighted star, after extracting its internal top slots and the common constants, is
     
    R_n = 2∂_(z_b) G_n du_b −(1/2)∂_(u_b)G_n dbar z_b,
    G_n = D_mix j_n + n ∂_(u_y) j_(n−1) .
     
The second term is essential: the derivative in the first terminal acts on the translated holomorphic insertion, lowering it by one. The sign is inherited from the same star ordering as the exact qy² witness. Define K_ij=(G_i)_(z_b)(G_j)_(u_b)−(G_i)_(u_b)(G_j)_(z_b). After removing the common factor of 2 already included in the qy² normalization, the seven b-form numerators, before the external u_b factor, are respectively
     
    Z²K₀₁, ZW K₀₁, W²K₀₁,
    Z(K₀₂−ZK₀₁)/2, W(K₀₂−ZK₀₁)/2,
    (K₀₃+K₁₂−2ZK₀₂+Z²K₀₁)/4, K₀₃−3K₁₂,
     
where Z=z_y,W=z_b. They follow simply by expanding (w−x) times each centered quadratic and taking antisymmetric wedge products of the n-weighted stars. For cutoff and phase conditions see the following analytic comparison; in particular the weight-three star does not require assigning a conditionally convergent raw scalar moment.

## Uniform Ward cutoff comparison for all seven witnesses

At distinct y,b with b bounded, the completed star coefficients as given by the residual determinants are absolutely integrable in each internal tip even with z_x³: one determinant has a fixed external vector, giving only two large x powers in the numerator of three r^-3 radials, so the weighted tail has shell O(R^-1). For a derivative on the compact tip cutoff, the raw extra polynomial costs at most R^0 before its R^-1 derivative. Removing the two tip cutoffs at finite external cuts is therefore justified. Uniformity through y,b collision charts follows by rescaling with the external separations: attached phase-neutral angular multipliers obey the established conormal bounds, and local Coulomb determinants are locally integrable through the two-cluster strata. The only possibly borderline outer comparison is the face of the large b cutoff compared with a compact hub cutoff. Here are explicit bounds and its cancellation.

On the scaled b face take |b|≍1, |y|=a≪1. Let R_n^y and R_n^b stand for the two residual one-form components of a star. Uniformly for matched finite-width limits, with the indicated centered cutoff ordering, the near-collision estimates are
     
    R_n^y: O(a^-1), O(1+|log a|), O(1), O(1)   for n=0,1,2,3,
    R_n^b: O(1), O(1), O(a(1+|log a|)), O(a)   for n=0,1,2,3.
     
Indeed near x=0,y the y residual numerator has |x||x−y|, against the two cubed radial denominators, and |z_x|^n supplies the listed powers by splitting at max(|x|,|x−y|)≈a. The b residual determinant contributes a·min(|x|,|x−y|). For n=0 subtract the constant external b form before estimating: the remaining two-edge determinant integral is odd under the midpoint reflection and exactly zero for matched widths, hence the subtraction gives one power of the small internal distance and improves the raw a^-1 to O(1). For n≥1 the stated bounds follow directly. Near x=b or farther away all these estimates are at least as good by determinant vanishings and large-radius powers. The a-arm contraction is already uniformly bounded.

For a term with product of internal star powers n,m and any fixed b-polynomial, the b derivative face has one y and one b residual. If n+m≥2 their product is at worst logarithmic in a, so the direct y edge a^-2 is integrable with shrinking y volume. If n+m=1 and the test has at least one explicit z_y factor, that factor cures the possible a^-1 residual. The sole remaining borderline term is q z_b². Its potential a^-1 part comes from R₀^y R₁^b, and cancels exactly in the radial y integral. To see it uniformly, keep the constant b factor in the near-x,y part. In R₀^y, the two-edge moment of x and x−y has scalar covariance part plus a tensor parallel to y⊗y by axial symmetry. The latter wedges to zero against the direct y form itself. The isotropic part of R₀^y is proportional to bar z_b dbar z_y; wedging with that direct y form supplies bar z_y. In R₁^b its leading constant external b coefficient is the ordinary two-edge directional moment proportional to u_y/A (or its smooth width-profile version), hence phase-neutral in y. The leading product therefore has nonzero y-phase and vanishes in a radial y cutoff even at matched finite widths. The subtraction errors are (O(1+|log a|)) in the relevant product, since replacing the smooth separated b factor by its value at x=0 gains one power of the small x shell; in R₁^b the same replacement gives O(a log a). The alternate product R₁^y R₀^b is only logarithmic. This makes every b-cutoff face vanish in the large cutoff limit. Overall critical scaling makes these small-a estimates directly applicable on the b shell. The common compact Ward contact therefore equals the radial hub evaluation used here, rather than a differently ordered divergent shape limit.

For the final hub face, the large-b region of the grouped one-dimensional side integrals is convergent by the exact rational/log cancellations below. The side coordinate u=|b|+|b−y| differs from 2|b| by at most |y|, so replacing a radial b truncation by a u truncation alters an outer shell of bounded width; the largest raw borderline growth there is logarithmic, and the difference tends to zero. This justifies the particular endpoint sequence in the elementary integral. At finite y and b separation all star substitutions are ordinary convergent integrals; at coincidence the same bounds and midpoint phases control limiting caps.

## Exact replay and endpoints

Use the same side variables and normalization as the exact qy² packet: set |y|=1, angular-average the above b numerator multiplied by u_b, multiply by |b−y| from side measure and angular 1/|b|, and integrate over the triangle side strip. Put u=|b|+|b−y|, v=|b|−|b−y|, reflect-average in v, and take t=(u−1)/(u+1). Each resulting integrand has form R₀(t)+R₁(t)log t with rational functions at poles t=±1. Decompose the v rational function into matching poles at ±u and an even polynomial part (the latter is present for some new witnesses). Integrate the v pairs exactly. Then integrate the higher poles of R₁ by parts, with rational antiderivative Q normalized to Q(0)=0. Integrate R₀−Q/t rationally; keep common endpoint bounds with Q log t. The remaining log integrals are ∫log t=−1, ∫log t/(1+t)=−π²/12, ∫log t/(t−1)=π²/6. This leaves no apparent higher weight.

The exact SymPy replay ht-contact-L4-three-terminal-higher-star-full-seven-replay-2026-12-21.py constructs the 0..3 star residuals, performs the spherical monomial averages and rational integrations on all seven tests, includes the even polynomial part, and checks the seven endpoint values. The separate higher-star moment PDE replay verifies the scalar formulas before using them. The original full prefactor is −16iπ^(19/2) multiplying the resulting side integrals, with the factor two from the antisymmetric star pairing already factored into that prefactor. In particular the formulas above for R_i∧R_j were divided by two when expanding qh, qh² and q³ into individual star products, to avoid double counting. All face signs and normalization are the same as the previously independently checked qy² coefficient. No arbitrary weighted marks or entry-10 identification is implied.
## Two exact symbolic replays

Run each block separately with Python and SymPy.

### Higher star moments

```python
import sympy as S
from sympy import QQ
from sympy.polys.fields import field
from sympy.polys.rings import ring
from itertools import combinations
K,A,B,C=field('A,B,C',QQ); P=A+B+C
R,x,y,w=ring('x,y,w',K); z=[x,y,w];r=[C/P,B/P,A/P]
cos=(A*A+B*B-C*C)/(2*A*B)
def df(f,s):return R.from_dict({m:v.diff(s) for m,v in f.items()})
def lap(f):
 da=df(f,A);db=df(f,B)
 return df(da,A)+df(db,B)+2*cos*df(da,B)+2*da/A+2*db/B+2*(x-y)/A*da.diff(x)+2*(x-w)/B*db.diff(x)
def cm(n):
 out=R.zero
 for a in range(n+1):
  for b in range(n+1-a):
   k=(a,b,n-a-b)
   c=S.factorial(n)/S.prod(S.factorial(i) for i in k)*S.prod(S.rf(S.Rational(1,2),i) for i in k)/S.rf(S.Rational(3,2),n)
   out+=QQ.convert(c)*x**k[0]*y**k[1]*w**k[2]
 return out
rr2=sum(r[i]*(r[i]+3)*z[i]**2/15 for i in range(3))+sum(2*(r[i]*r[j]+r[i]+r[j])*z[i]*z[j]/15 for i,j in combinations(range(3),2))
sig2=sum(r[i]*r[j] for i,j in combinations(range(3),2));sig3=r[0]*r[1]*r[2]
rr3=sum(r[i]*(2*r[i]**2+6*r[i]+15)*z[i]**3/105 for i in range(3))+sum((2*r[i]**2*r[j]+r[i]**2+3*r[i]*r[j]+3*r[i]+3*r[j])*z[i]**2*z[j]/35 for i in range(3) for j in range(3) if i!=j)+(-5+6*sig2+12*sig3)*x*y*w/105
for n,F in enumerate([R.zero,sum(a*b for a,b in zip(r,z))/3,rr2,rr3]):
 Cn=cm(n)
 target=(Cn-x**n)/(A*B)+2*Cn.diff(x)*((x-y)/A+(x-w)/B)/P
 assert lap(F)==target,n
print("rational PDE identities for all higher moment coefficients n=0,1,2,3 verified")
```

### All seven tensor values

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

ra,rb,rc=C/P,B/P,A/P
Cmom=[R(1),(Z+W)/3,(Z*Z+W*W)/5+2*Z*W/15,
      (Z**3+W**3)/7+3*(Z**2*W+Z*W**2)/35]
Rmom=[R(0),(rb*Z+rc*W)/3,
      (rb*(rb+3)*Z**2+rc*(rc+3)*W**2+2*(rb*rc+rb+rc)*Z*W)/15,
      (rb*(2*rb*rb+6*rb+15)*Z**3+rc*(2*rc*rc+6*rc+15)*W**3
      +3*(2*rb*rb*rc+rb*rb+3*rb*rc+3*rb+3*rc)*Z**2*W
      +3*(2*rc*rc*rb+rc*rc+3*rb*rc+3*rb+3*rc)*W**2*Z)/105]
J=[c*L-r for c,r in zip(Cmom,Rmom)]
GG=[DD(J[n])+(n*d(J[n-1],2) if n else 0) for n in range(4)]
def KK(i,j):return d(GG[i],1)*d(GG[j],3)-d(GG[i],3)*d(GG[j],1)
K01=KK(0,1);K02=KK(0,2);K03=KK(0,3);K12=KK(1,2)
rows=[('q y²',V*Z*Z*K01,-S.Rational(2,35)+17*S.pi**2/2880),
      ('q y b',V*Z*W*K01,S.Rational(29,420)-143*S.pi**2/20160),
      ('q b²',V*W*W*K01,-S.Rational(1,84)+3*S.pi**2/2240),
      ('q y h',V*Z*(K02-Z*K01)/2,S.Rational(13,315)-167*S.pi**2/40320),
      ('q b h',V*W*(K02-Z*K01)/2,-S.Rational(2,105)+19*S.pi**2/8064),
      ('q h²',V*(K03+K12-2*Z*K02+Z**2*K01)/4,-S.Rational(13,720)+187*S.pi**2/80640),
      ('q³',V*(K03-3*K12),S.Rational(17,140)-13*S.pi**2/840)]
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
 assert S.expand(Jval-expected)==0
 print(label, S.expand(-16*Jval),flush=True)
```
