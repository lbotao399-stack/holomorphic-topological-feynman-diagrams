# Nonzero fixed-source exponential continuation in the displacement variable

This proves a genuine irregularity of the actual amplitude in the displacement variable for an explicit open source chamber. Fix distinct positive ordered collinear base pins a<b<c, fourth holomorphic pin 0, and displace only the fourth real-topological coordinate. Take all three actual branch-source exponential coefficients negative real, β_i=−b_i with b_i>0, and let B_s=Σ b_i. The two repeated fourth-terminal arms and the c-terminal arm have terminal coordinates a_i∈{0,0,c}. The exact source factor is G(κ)=∏_i ∫_0^1 exp[−b_i((1−v)κ+v a_i)]dv. All sources are fixed, finite and nonzero throughout (no Taylor truncation). Restore the canonical fixed −3π conjugate(x−y)/64 factor and explicit source product from the earlier proof if desired; they are nonzero constants here.

Let F(z)=−H_G(−z) with z=−δ², and write the divided jump on its first support interval a²<h<b² as
ρ(h)=C_G+4h C_G′+(4/3)h² C_G″−(2/3)h C̃_G′.
The actual upper-minus-lower difference of the two local determinations of F is −2πi times ρ there. The result below is an asymptotic of the **continued difference**, not a claim that either individual determination has that exact prefactor or that the original principal germ grows. Since the difference grows exponentially, at least one continued determination must exceed regular-singular growth; this suffices to show that no scalar annihilator of the physical germ is regular singular at infinity. This is an exponential branch coefficient, not a computed Stokes matrix.

## Analytic continuation of the first clipped domain

Set ε=h−a², E_2=b²−a², E_3=c²−a² and use the fixed onset triangle X,Y≥0, Z=1−X−Y≥0 with base barycentrics Q=εX/E_2, S=εY/E_3, P=1−εT, where T=X/E_2+Y/E_3 and U=X/(a+b)+Y/(a+c). In the open physical first support interval sufficiently near ε=0, write D'=1−2aU−εU²; then L0=εZ, L=εD', κ=(a+εU)Z/D'. Exactly
C_G= ε/(E_2^(3/2)E_3^(1/2)) ∫ √(X/Y) √P Z^(3/2) (D')^(−5/2) G(κ) dX dY,
C̃_G′= 1/(2 E_2^(3/2)E_3^(1/2)) ∫ √(X/Y) √P Z^(−1/2) (D')^(−3/2) [G(κ)+2κG′(κ)] dX dY.
The latter is the already differentiated compact density; its rational relative poles have cancelled. These equalities define analytic germs at ε=0 on the fixed domain (where the bracket D'=1−2aU has a uniform strict positive lower bound). They continue along the entire negative ε ray: P>0, D'>0, κ is real there and the original powers can be continuously retained, with √ε·ε^(3/2)=ε² already cancelled in the second formula. The integrable weights √(X/Y) Z^(±1/2) or Z^(3/2) dominate on every compact negative ε interval. Thus this is a genuine continuation of the physical lowest-support jump, not an unrelated saddle contour.

## Positive real Laplace saddle on the continued branch

Take h=−R², R→+∞, so ε=−(R²+a²). On this ray C_G is strictly negative. Put
X=(a+b)uθ/R, Y=(a+c)u(1−θ)/R,
Vθ=(a+b)θ+(a+c)(1−θ), Tθ=θ/(b−a)+(1−θ)/(c−a).
Then U=u/R, T=uTθ/R, Z=1−uVθ/R, and the (X,Y) Jacobian is (a+b)(a+c)u/R². At fixed bounded u,
κ=−R u/(1+u²) + (a+u²Vθ)/(1+u²)−2a u²/(1+u²)² + O(R^−1),
uniformly in θ∈[0,1]. At u=1 the constant term is Vθ/2. The real phase f(u)=u/(1+u²) has unique maximum 1/2 at u=1 with f''(1)=−1/2. Its role is global, not a conjectured local stationary point: from the exact κ rational expression and Z≤1, −κ/R≤f(u)+O(R^−1) uniformly for every nonnegative u in the triangle. The denominator error is relatively O(R^−1) since u/(1+u²) is bounded, and outside each fixed u-neighbourhood of 1, f(u)≤1/2−η. The algebraic prefactors are at most polynomial in R times the integrable triangle endpoint weights.

For κ≤0, G(κ)≤exp(−B_s κ); for κ∼−R/2 the exact split quotient gives uniformly G(κ)∼[8/(R³∏b_i)] exp(−B_s κ). The omitted exponentials exp(−b_i a_i) are negligible here. In a fixed neighbourhood of u=1 we have √P∼R^(1/2)√(u Tθ), D'→1+u² and Z→1 uniformly. Scaling u−1 by √R gives the ordinary Gaussian integral 2√(π/B_s), since f(1+v/√R)=1/2−v²/(4R)+O(R^−3/2). Gaussian domination follows from the strict local quadratic maximum, uniformly in θ, and the only residual angular factor √(θ/(1−θ)) is integrable. Outside the neighbourhood the exponential gap makes the neglected integral exponentially smaller. Therefore
C_G(−R²) ∼ −A_β R^(−3) exp(B_s R/2),
A_β = 2√(2π/B_s) / [(∏b_i)(b−a)^(3/2)(c−a)^(1/2)]
      × ∫_0^1 √(θ/(1−θ)) √Tθ exp(−B_s Vθ/2)dθ.
In particular A_β>0. This normalization follows from ε times the two-dimensional Jacobian, the √P R^(1/2), the u-saddle R^(−1/2), the three split endpoint denominators R^(−3), and D'^(−5/2)→2^(−5/2). It can also be checked independently by the numerical scaled integrals below.

## The actual jump does not cancel the exponential

To justify differentiating rather than formally differentiating the asymptotic, use the positive probability measure given by the integrand of −C_G and divide its derivatives by C_G. This measure concentrates at u=1 by the exponential gap just proved. Write A for its algebraic prefactor, including ε, but not G. Uniformly on the triangle, (log|A|)'=O(R^−2), (log|A|)''=O(R^−4), whenever the ratio is evaluated in the open domain. These estimates follow directly from 1/ε, T/P and U²/D', each O(R^−2). The exact phase derivatives at fixed X,Y are
κ_h=ZU(1−aU)/(D')², κ_hh=2U²κ_h/D'.
They satisfy |κ_h|=O(R^−1), |κ_hh|=O(R^−3) globally, and R κ_h→1/4 in probability at the saddle. The logarithmic source derivatives G′/G and G″/G are bounded everywhere because they are expectations and second moments of the bounded variable −Σ b_i(1−v_i), and tend to −B_s and B_s² uniformly on κ≤−c_0R for any c_0>0. Consequently C_G′/C_G=O(R^−1) and R² C_G″/C_G→B_s²/16 by dominated expectation; the algebraic derivatives and κ_hh terms disappear from this last limit.

For C̃_G′ divide its integrand by the C_G integrand on a fixed saddle neighbourhood. The quotient is [D'/(2ε Z²)] [1+2κG′/G]=O(R^−1) there. Outside that neighbourhood its absolute integral is exponentially smaller than −C_G: use the same phase gap with the integrable Z^−1/2 factor, bounded D' inverse, and |1+2κG′/G|=O(1+R). Hence C̃_G′/C_G=O(R^−1). Combining the four terms in ρ gives the exact leading nonzero exponential coefficient
ρ(−R²) ∼ −(B_s²/12) A_β R^(−1) exp(B_s R/2).
The 4hC′ and −2h C̃′/3 terms are lower by a factor O(R^−1) relative to the leading h² C″ term. This explicitly rules out cancellation among the displacement angular terms.

The normalized cut was the difference of two analytic continuations of the same physical uncut germ. The fixed-triangle continuation described above is an allowed continuation of that difference to z=−R². A Fuchsian scalar equation, or any equation regular singular at infinity even after a finite algebraic cover, only admits power-logarithmic growth in a fixed sector, also for differences of its branches. This nonzero exponential difference therefore forces actual displacement-parameter irregularity at infinity for the fixed negative-source chamber. It remains compatible with the earlier convergent power-log expansion of the principal physical germ. In z the exhibited action is B_s√(−z)/2; in δ it is B_sδ/2 on the indicated ray. No complete formal irregular type, minimal scalar order, or Stokes matrix is asserted.

## Independent numerical smoke test

For (a,b,c)=(1,2,3), β_i=−1, the analytic limiting targets are A_β=0.024910777024638044 and (B_s²/12)A_β=0.01868308276847853. The continued integrals at R=20,40,80,160,320 give the scaled pairs (−R³e^(−B_s R/2)C_G, −R e^(−B_s R/2)ρ):
(0.03367730,0.02080344), (0.02882839,0.01976540), (0.02676675,0.01922605), (0.02581473,0.01895467), (0.02535694,0.01881886).
The exact sign and prefactor are proved above; the quadrature tests the analytic continuation, derivative terms and scale independently. Reproduction:

```python
from math import *
import numpy as np
from scipy.integrate import quad, quad_vec
from scipy.special import roots_jacobi
a,b,c=1.,2.,3.; B=3.; term=(3.,0.,0.)
E=(b*b-a*a)**1.5*(c*c-a*a)**.5
K=2*sqrt(2*pi/B)
A=K*quad(lambda th:sqrt(th/(1-th))*sqrt(th+(1-th)/2)*exp(-B*((a+b)*th+(a+c)*(1-th))/2),0,1,epsabs=1e-11)[0]/sqrt(2)
print('target A and jump',A,B*B*A/12)
q,w=roots_jacobi(32,-.5,.5); q=(q+1)/2;w=w/2
def run(R):
 eps=-R*R-a*a;h=-R*R
 total=np.zeros(2)
 for th,wt in zip(q,w):
  Z0=(a+b)*th+(a+c)*(1-th); T0=th/(b-a)+(1-th)/(c-a)
  def fun(u):
   U=u/R; T=u*T0/R;Z=1-u*Z0/R;D=1-2*a*U-eps*U*U;P=1-eps*T
   if Z<=0:return np.zeros(2)
   kap=(a+eps*U)*Z/D
   g1=g2=0.; L=-B*(kap+R/2)
   for term1 in term:
    x=term1-kap
    if abs(x)<1e-4:
     L+=log1p(-x/2+x*x/6-x*x*x/24)
     g1+=-.5-x/12+x*x*x/720
     g2+=1/12-x*x/240
    else:
     L+=log(-expm1(-x)/x)
     r=exp(-x)
     g1+=-1-r/(1-r)+1/x
     g2+=1/(x*x)-r/(1-r)**2
   A0=eps*(a+b)*(a+c)*u/(R*R)*sqrt((a+b)/(a+c))*sqrt(P)*Z**1.5/(E*D**2.5)
   out=R**3*A0*exp(L)
   a1=1/eps-T/(2*P)+2.5*U*U/D
   a2=-1/eps**2-T*T/(2*P*P)+2.5*U**4/D**2
   k1=Z*U*(1-a*U)/D**2;k2=2*U*U*k1/D
   c1=a1+g1*k1
   c2=a2+a1*a1+2*a1*g1*k1+(g2+g1*g1)*k1*k1+g1*k2
   Tk=D*(1+2*kap*g1)/(2*eps*Z**2)
   rr=(1+4*h*c1+4*h*h*c2/3-2*h*Tk/3)/R**2
   return out*np.array([1.,rr])
  end=R/Z0
  opts=[0.,.5,1.,1.5,3.,end]
  total+=wt*sum((quad_vec(fun,i,j,epsabs=1e-10)[0] for i,j in zip(opts,opts[1:])),np.zeros(2))
 return -total
for R in [20.,40.,80.,160.,320.]:print(R,run(R))
```

### Mixed-sign extension
The identical proof applies to every triple of real nonzero sources with at least one negative source. Define B_s=Σ_{β_i<0}|β_i|>0. As κ→−∞, a negative source selects the v=0 endpoint and contributes exp(−|β_i| κ)/[|β_i|(a_i−κ)], whereas a positive source selects v=1 and contributes exp(β_i a_i)/[β_i(a_i−κ)]. The source product remains positive on the real continued domain. In A_β replace ∏b_i by ∏|β_i| and multiply by exp(Σ_{β_i>0}β_i a_i); all three split denominators still have order R^−1, and G′/G→−B_s, G″/G→B_s². Uniform global upper bound G≤constant·exp(B_s max(0,−κ)) and the same exponential gap suffice in the off-saddle estimates. The displayed continued exponential jump and actual displacement irregularity therefore hold throughout this larger real chamber. No assertion is made here when all sources are positive or for generic complex sources.