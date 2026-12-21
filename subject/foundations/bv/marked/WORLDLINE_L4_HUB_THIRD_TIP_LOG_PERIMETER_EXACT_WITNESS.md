# Exact genuinely three-terminal four-loop contact from log-perimeter star moments

For the H=T=1 graph with core hubs 0,y, tips x,w, cross-tip path via b, and short hub-to-third-tip path 0→a→b, use blocks (y,x,w,b,a) and edges [y,x,y−x,w,y−w,b−x,w−b,a,b−a], with the established real/holomorphic orientations. Put A_a=z_a−z_b/2 and q=w−x. The previously unresolved witness A_a z_q z_y² has the exact value
     
    **Λ(A_a z_q z_y²)= i π^(19/2)(32/35−17π²/180),**
     
strictly negative imaginary. This is an exact positive/negative assessment of the full physical exterior integral, not a conditional rate sector. It solves one component of this seven-dimensional possible tensor sector, not all other components. The new method integrates both three-terminal stars in position space and bypasses the high-dimensional rate simplex.

## Exact scalar and first-moment Coulomb stars

For three terminals a,y,b, let distances A=|a−y|, B=|a−b|, C=|y−b|, P=A+B+C. Define the renormalized unweighted Coulomb star I by subtracting 4π log R from the integral of Π_t |x−t|^-1 over a ball of radius R, and the vector first moment J_vec by subtracting (4π/3)(a+y+b)log R from its x-weighted version. The kernel's leading angular expansion gives these subtractions and absolute convergence of the rest after one further order at infinity (the leading vector angular term has zero sphere average). The formulas, up to constant/affine terms annihilated by the mixed derivatives below, are
     
    I = −4π log P,
    J_vec = −(4π/3)(a+y+b) log P + [4π/(3P)](C a + B y + A b).
     
Here is an analytic characterization sufficient to fix them. Distributional Laplacian in a gives Δ_a I=−4π/(AB), Δ_a J_vec=−4π a/(AB), by the fundamental solution and since subtractions have zero Laplacian. The candidate I satisfies this since |∇_a P|²=((A+B)²−C²)/(AB), Δ_a P=2/A+2/B. For the vector candidate, Δ_a of the weighted centroid (C a+B y+A b)/P is (y+b−2a)/(AB)+2∇_a log P. This follows by the scalar distance differentiation identity Δ_a f(A,B)=f_AA+f_BB+2g f_AB+2f_A/A+2f_B/B with g=(A²+B²−C²)/(2AB), plus the derivative of the explicit a coefficient; the exact checker verifies it as a rational identity. These formulas extend distributionally through pair collisions for any fixed distinct other terminals: the candidates are continuous with bounded local radial slopes (no delta source), and the integral potentials have the locally integrable fundamental-source equation. By permutation symmetry the same statements hold in each terminal.

For fixed distinct y,b and |a|→∞ the growth is O(log(2+|a|)) for I and O((1+|a|)log(2+|a|)) for J_vec. One way to check is scaling all terminals to bounded diameter, where at most the fixed pair can approach one another, and a pair singularity of order two is uniformly integrable in R³; the scaling anomaly is exactly the stated log subtraction. The harmonic differences are consequently constant in each terminal for I and affine separately for J_vec by the gradient/Hessian growth estimate for harmonic functions. A separately affine jointly defined function on the distinct-terminal domain is a multiaffine polynomial (locally by product boxes, then globally by connected analytic continuation). Exact common scaling of the differences forbids degrees above one for J_vec. Thus the only ambiguity is annihilated by mixed terminal derivatives. Translation of the cutoff center adds at most an affine vector term to J_vec (its only surviving boundary contribution is from the leading n/r² shell); the log term has zero translation remainder. This will not affect the mixed derivative formula below.

## Integration of the twin stars and angular normalization

The added a arm contracts to iπ² u_b/|b|. In the remaining graph, x and w are twin 3-edge stars incident on 0,y,b. Group the six star edges by star; the required permutation from the fixed list is even, and reversing H1 edges gives no sign. Relative to a fixed terminal, the radial primitive is −Γ(3/2) times the operator-valued one-form [2∂_z du−(1/2)∂_u dbar z] acting on its Coulomb factor, with differential difference between x and the terminal. Mixed derivatives once at each terminal are legitimate in the renormalized formulas: near distinct terminals one differentiated factor has inverse-square locally integrable singularity and the others are smooth; at infinity the triple derivative with at most one position factor is absolutely convergent. All explicit divergent subtractions are killed by the mixed derivatives.

During the hub-y Ward integral the direct y edge and d'χ_y fill the y anti/top block. Hence in each star only its residual b one-form contributes after extracting that star's internal anti/top block. Stripping each (−Γ)^3, the retained b one-form is 2∂_(z_b)F du_b−(1/2)∂_(u_b)F dbar z_b for the unweighted star, and the same operator on G for the z_x-weighted star. In those symbols I have also removed the common −4π per integrated star. In independent terminal coordinates a=0, y,b, set U=u_y,V=u_b, Z=z_y,W=z_b and use barred conjugate symbols:
     
    D_mix = ∂_(z_y)∂_(u_b)−∂_(z_b)∂_(u_y),
    F = D_mix log P = −(bar Z V−bar W U)/(2 A B C P),
    G = ∂_(u_y)log P + D_mix[((Z+W)log P−(B Z+A W)/P)/3].
     
The ∂_(u_y)log P in G is required: when ∂_(z_a) hits the holomorphic translation a of the weighted star it differentiates a_z I. The other derivative terms are just the relative-coordinate D_mix. The witness z_w−z_x makes the two residual stars combine as twice the oriented wedge of the unweighted and weighted one-forms. Its scalar b anti-top coefficient is F_W G_V−F_V G_W. The remaining angular spectator/test is V Z²/B.

The compact cutoff comparison holds without conditional raw star tails for this witness. For fixed y with |y|=1 and B≫1, the absolute unweighted star is O(B^-2) by separating the two near hubs from the far terminal; one linear x weight gives O(B^-2(1+log B)). Their product is integrable in b. Near b=0 or y each star is O(1/dist) from the convolution of two inverse-square factors, so their product is integrable in three dimensions. The star integrals at distinct terminals are ordinary absolute integrals. At variable compact y, simultaneous scaling of these three internal vectors costs |y|^-2 after the one z_q insertion; the direct hub primitive and z_y² test cancel their powers, leaving |y|^-2 integrable in y. Internal cutoff derivatives then vanish uniformly with their usual inverse radius. For the initial a cut at finite others, the only raw core proper logarithmic triangles are killed by the test's hub factor y²; the full core collision shell also has positive degree after the degree-three core test. This is the same canonical compact Ward limit, not a formal absolute assignment to an unrenormalized Coulomb scalar.

## Rational side integral and exact sign

At |y|=A=1, angular averaging of V Z²(F_W G_V−F_V G_W) uses only the two-dimensional span of y,b. The exact checker below forms its 25 exterior monomials from the differential formulas, pairs holomorphic and anti-holomorphic components using z_y bar z_b= y·b−UV ± i n·(y×b), and integrates the even moments of the unit top vector n. The parity-odd cross terms average zero. Let that angular average be W(B,C). The side measure for b at fixed y is 2π B C dB dC, while the outer angular factor divides by B. Thus put
     
    I_shape = ∫_{|B−C|<1<B+C} C W(B,C) dB dC.
     
For reproducibility the checker verifies the full coefficient identity and the following much shorter reduced rational integrand. Set u=B+C, v=B−C, and reflect-average in v. The resulting integrand, including Jacobian 1/2, is Σ_(j=1)^4 c_j(u)[(u+v)^−j+(u−v)^−j], where
     
    c₄=(u−1)^4(u+1)(13u+3)/(1680u²),
    c₃=−(u−1)^3(59u³+42u²+49u+18)/(3360u³),
    c₂=(u−1)²(61u⁵+108u⁴+90u³+100u²+121u+48)/(6720u⁴(u+1)),
    c₁=(u−1)(5u⁷−36u⁶−11u⁵−56u⁴+31u³−52u²−121u−48)/(6720u⁵(u+1)²).
     
Integrate v∈[−1,1] and set t=(u−1)/(u+1). The result is ∫₀¹ [R₀(t)+R₁(t)log t]dt. The same exact checker prints/verifies the partial fractions. One clean endpoint evaluation is to integrate the higher poles in R₁ by parts using
     
    Q(t)=41/[840(t+1)]+17/[240(t+1)²]−167/[1260(t+1)³]+2/[35(t+1)^4]
         −1/[30(t−1)]−1/[336(t−1)²]−47/630 .
     
Then R₁−Q'=1/35+1/[560(t+1)]+61/[1680(t−1)]. Also
     
    R₀−Q/t=−1/63−17/[720(t+1)²]+131/[630(t+1)³]
                   −6/[35(t+1)^4]−1/[336(t−1)²].
     
The endpoint Q log t vanishes at zero and has upper expansion −1/[336(t−1)]−107/3360; the divergent part cancels exactly against the last rational primitive. Integrating the remaining rational and three elementary log terms gives
     
    I_shape = −2/35 +17π²/2880 >0 .
     
For the strict inequality it suffices to use the classical elementary bound π>3.12. Finally the total orientation/magnitude prefactor is −16iπ^(19/2): the compact Ward sign and seven primitive signs cancel, four real block conversions give +16, radial ∫χ' gives −1, the two residual orders give factor 2 from z_w−z_x, the divided-out scalar stars each restore −4π, hub angular measure is 4π, side measure is 2π, radial derivative adds 1/2, and the outer short arm adds iπ². Together with Γ(3/2)^7 this is exactly the claimed normalization. Thus Λ=−16iπ^(19/2) I_shape, with a rigorously nonzero negative imaginary sign. No weighted mark sum or full seven-sector evaluation is inferred.

The exact audit below verifies the vector Laplacian identity, angular reduction, side partial fractions, integration by parts and endpoint limits. The result comes from position-space star integration, not a sign guessed from the previous conditional sector.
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
F=-(Zb*V-Wb*U)/(2*A*B*C*P)
J=((Z+W)*L-(B*Z+A*W)/P)/3
G=d(R(L),2)+DD(J)

T=Z*Z*V*(d(F,1)*d(G,3)-d(F,3)*d(G,1))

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
ans=0
for p,f in T.items():
 v=avg(p)
 if v!=0:ans+=S.cancel(v*f.as_expr().subs(As,1))
ans=S.factor(ans)


u,v=S.symbols('u v', positive=True)
integrand=S.cancel((Cs*ans).subs({Bs:(u+v)/2,Cs:(u-v)/2})/2)
even=S.cancel((integrand+integrand.subs(v,-v))/2)

pa=S.apart(even,v)


t,L=symt=S.symbols('t L', real=True)
cs=[(u-1)*(5*u**7-36*u**6-11*u**5-56*u**4+31*u**3-52*u**2-121*u-48)/(6720*u**5*(u+1)**2),
(u-1)**2*(61*u**5+108*u**4+90*u**3+100*u**2+121*u+48)/(6720*u**4*(u+1)),
-(u-1)**3*(59*u**3+42*u**2+49*u+18)/(3360*u**3),
(u-1)**4*(u+1)*(13*u+3)/(1680*u**2)]
assert S.cancel(even-sum(c*((u+v)**(-j)+(u-v)**(-j)) for j,c in enumerate(cs,1)))==0
F0=sum(c*2*((u-1)**(1-j)-(u+1)**(1-j))/(j-1) for j,c in enumerate(cs,1) if j>=2)
F1=2*cs[0]
r0=S.cancel(F0.subs(u,(1+t)/(1-t))*2/(1-t)**2)
r1=S.cancel(-F1.subs(u,(1+t)/(1-t))*2/(1-t)**2)

R0=-S.Rational(1,63)-223/(5040*(t+1))-2/(105*(t+1)**2)+17/(60*(t+1)**3)-8/(35*(t+1)**4)-17/(560*(t-1))-1/(168*(t-1)**2)
R1=S.Rational(1,35)+1/(560*(t+1))-41/(840*(t+1)**2)-17/(120*(t+1)**3)+167/(420*(t+1)**4)-8/(35*(t+1)**5)+61/(1680*(t-1))+1/(30*(t-1)**2)+1/(168*(t-1)**3)
assert S.cancel(r0-R0)==0 and S.cancel(r1-R1)==0
q=41/(840*(t+1))+17/(240*(t+1)**2)-167/(1260*(t+1)**3)+2/(35*(t+1)**4)-1/(30*(t-1))-1/(336*(t-1)**2)-S.Rational(47,630)
rational_primitive=-t/63+17/(720*(t+1))-131/(1260*(t+1)**2)+2/(35*(t+1)**3)+1/(336*(t-1))
assert S.cancel(R0-q/t-S.diff(rational_primitive,t))==0
assert S.cancel(R1-S.diff(q,t)-S.Rational(1,35)-1/(560*(t+1))-61/(1680*(t-1)))==0
lo=S.limit(q*S.log(t)+rational_primitive,t,0,dir='+')
hi=S.limit(q*S.log(t)+rational_primitive,t,1,dir='-')
assert S.simplify(hi-lo-S.Rational(1,35)+17*S.pi**2/2880)==17*S.pi**2/2880-S.Rational(2,35)
a1,b1,c1=S.symbols('a1 b1 c1', positive=True);P1=a1+b1+c1
dot=(a1*a1+b1*b1-c1*c1)/(2*a1*b1)
lap=lambda f:S.diff(f,a1,2)+S.diff(f,b1,2)+2*dot*S.diff(f,a1,b1)+2*S.diff(f,a1)/a1+2*S.diff(f,b1)/b1
assert S.cancel(lap(S.log(P1))-1/(a1*b1))==0
coeff=[c1/P1,b1/P1,a1/P1]
grad=[-c1*(1/a1+1/b1)/P1**2,c1/(a1*P1**2),c1/(b1*P1**2)]
rhs=[-2/(a1*b1)+2*(1/a1+1/b1)/P1,1/(a1*b1)-2/(a1*P1),1/(a1*b1)-2/(b1*P1)]
assert all(S.cancel(lap(e)+2*g-h)==0 for e,g,h in zip(coeff,grad,rhs))
print("star PDE, angular coefficients, v partial fractions, 1D primitives, endpoints, exact period all verified")
```
