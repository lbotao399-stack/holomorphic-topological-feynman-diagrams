# All-positive fixed sources: a growing actual cut branch after one loop at infinity

This resolves the complementary source chamber for the same positive ordered collinear base a<b<c and a topological displacement only of the fourth holomorphic terminal 0. Fix all three real actual source coefficients β_i>0, with B_s=Σβ_i and branch endpoints a_i=c,0,0. The previously tested single continuation straight down the negative h ray is tame for these sources; this note identifies its **next continuation after one large counterclockwise loop in the spectral plane**. The continued quantity is the difference of two analytic continuations of the physical definite amplitude, not an assignment of the exponential coefficient to either branch individually. Its nonzero exponential growth proves that no annihilator of the physical displacement germ can be regular singular at infinity. It does not determine the full Stokes matrix or minimal order.

Use the first clipped support interval and its analytic onset representation from [the continued first-cut calculation](MIXED_FOUR_TERMINAL_FIXED_SOURCE_IRREGULAR_BRANCH.md). Let ε=h−a², and in the fixed onset triangle write X=(a+b)Uθ, Y=(a+c)U(1−θ), Z=1−U V_θ with V_θ=(a+b)θ+(a+c)(1−θ), T_θ=θ/(b−a)+(1−θ)/(c−a). Put D'=1−2aU−εU², P=1−ε U T_θ and κ=(a+εU)Z/D'. For real θ∈[0,1], the two continued density integrals are
C_G= ε c_*∫_0^1 W(θ)dθ ∫ U √P Z^(3/2)(D')^(−5/2)G(κ)dU,
C̃_G′=(c_*/2)∫_0^1 W(θ)dθ ∫ U √P Z^(−1/2)(D')^(−3/2)[G(κ)+2κG′(κ)]dU,
where W(θ)=√[θ/(1−θ)] and c_*=1/[(b−a)^(3/2)(c−a)^(1/2)]. In the initially tested branch h=−R², these U paths are [0,1/V_θ], with positive roots P,D',Z. The square root at endpoint Z=0 is integrable; the entire G does not contribute any extra U singularities.

## Explicit contour continuation, including the inner square root

Choose a fixed small r0>0 with r0<1/max V_θ; choose R>0 sufficiently large. Let h(φ)=−R²e^(2iφ), 0≤φ≤π, so √h is lifted as w=iR e^(iφ), and ε=−R²e^(2iφ)−a². Move the initial portion of the U path from zero to r0 along the ray of angle −φ, then follow the radius-r0 circular arc from angle −φ back to angle 0, then the original positive interval [r0,1/V_θ]. On the dragged radial portion use V=e^(iφ)U and make a small detour below the positive V-axis. The detour can be fixed uniformly in θ,φ at radii comparable to R^−2:

* The roots of D' in this V-coordinate are 1/(a e^(−iφ)±iR), uniformly near ∓i/R and away from the positive V ray and the inner detour. Both roots have modulus <r0, so the circular arc never crosses them.
* The root of P in V is −e^(iφ)/[T_θ(R² e^(2iφ)+a²)]. Its imaginary part is exactly (R²−a²)sinφ/[T_θ |R²e^(2iφ)+a²|²]≥0. Its modulus is between two strictly positive constants times R^−2, uniformly in θ. Choose positive V values L=l/R² and H=k/R² bracketing the entire range of possible moduli, and route the contour down from L, horizontally below the real line to H, and back up at H; its depth can be any fixed positive constant times R^−2. No root crosses the detour or its vertical sides. At φ=0 this detour is homotopic to the original radial because the P root is negative. The root of P stays inside radius r0 throughout.
* Z has its single zero at the fixed terminal U=1/V_θ, outside the dragged radial and arc. The positive terminal segment retains its integrable endpoint singularity. There are no other singularities of the forms on this U chart.

This constructs a continuous contour family over the whole explicit h loop; local analytic continuation is justified by contour deformation avoiding singularities, uniform θ bounds, and the unchanged integrable endpoint on the terminal segment. No box-source split path is moved: it has been integrated to the entire G. For fixed V>H on the radial segment, P=1+[R²e^(iφ)+a²e^(−iφ)] V T_θ has positive imaginary part for 0<φ<π, starts positive, ends negative. Hence its final lifted square root is +i√|P|; this sign is independent of θ. Along the same radial segment Re D'≥1−2aV+(R²−a²)V²>0 during transport, and Re Z>0. Consequently their final powers are the positive real ones, while U dU=V dV at φ=π. This determines the complete saddle phase. Phases on the returning arc and terminal segment need not match principal square roots, but they cannot contribute exponential growth.

## Nonzero positive-source saddle on the new radial segment

At φ=π, h again equals −R², and the radial segment after the tiny detour is now U=−u/R with u>0 increasing up to R r0. There Z=1+uV_θ/R, D'=1+2au/R+(1+a²/R²)u² and, uniformly on bounded u,
κ=R u/(1+u²) + (a+u²V_θ)/(1+u²)−2a u²/(1+u²)^2 + O(R^−1).
At the unique real saddle u=1 the order-one term is V_θ/2. Uniformly along the negative radial, κ/R≤u/(1+u²)+O(R^−1); indeed the Z correction multiplies u/(1+u²) by (1+uV_θ/R), changing it by at most O(R^−1). Thus away from u=1 the phase has a strict exponential gap. On the tiny detour U=O(R^−2) the phase is bounded. On the arc and terminal segment |U|≥r0, D'∼R²U² and κ is uniformly bounded; those contributions and any finite number of h derivatives grow at most polynomially, including the integrable endpoint at Z=0. This identifies a single dominant saddle on the actual transported contour.

For positive sources, G(κ)∼8 exp(B_s κ)/(R³∏β_i) uniformly near the saddle. The three finite terminal exponentials are negligible compared to exp(β_i κ) there. With u=1+v/√R the phase has Gaussian factor exp(−B_s v²/4), and the same uniform domination/endpoint power argument as for the negative-source chamber applies. The exact result is
C_G^loop(−R²) ∼ −i A_β^+ R^−3 exp(B_s R/2),
A_β^+ = 2√(2π/B_s) / [(∏β_i)(b−a)^(3/2)(c−a)^(1/2)]
       ×∫_0^1 √[θ/(1−θ)] √T_θ exp(+B_s V_θ/2)dθ >0.
The sign −i comes from ε<0 and √P=+i√|P|, while U dU contributes positive orientation on the rotated real piece. All other terms are exponentially smaller (or algebraic); no complex-phase cancellation can remove this sole oriented saddle.

At the final h value, locally take the transported U paths fixed when differentiating, since they avoid singularities. This computes the derivatives of the analytic continued density. The saddle terms are controlled by κ_h=ZU(1−aU)/(D')² and κ_hh=2U²κ_h/D'; now Rκ_h→−1/4, so its square has unchanged limit. Along the radial segment sufficiently beyond the tiny P-root region, the logarithmic derivatives of the algebraic prefactor are O(R^−2), O(R^−4); the removed inner part and the fixed arc contribute only polynomial terms under these derivatives, with the detour staying a polynomial distance from the root. As κ→+∞ on the saddle, G′/G→B_s and G″/G→B_s². Precisely as before, C_G′/C_G=O(R^−1) and R² C_G″/C_G→B_s²/16. The ratio between the C̃_G′ and C_G integrands in the saddle is D'[1+2κG′/G]/(2ε Z²)=O(R^−1); the rest is exponentially smaller. Consequently the complete ordinary jump on this branch has exact leading term
ρ^loop(−R²) ∼ −i (B_s²/12) A_β^+ R^−1 exp(B_s R/2).
The tiny detour and arc are not being dropped from the actual chain, merely exponentially negligible in the claimed asymptotic.

The initial lowest-cut germ is the divided difference of two continuations of the physical uncut function; analytic continuation of the difference along the explicitly constructed loop is still a difference of two continued physical branches. Their difference therefore has the nonzero growth above. Even on finite algebraic covers, a regular-singular solution space has at most power-logarithmic sectorial growth; this branch difference rules out such an annihilator at infinity. This proof does not assert that the original principal physical germ grows, and does not assign the exact prefactor to either uncut determination separately.

## Independent saddle-ray quadrature

At a,b,c=1,2,3 and β_i=+1, the analytic targets for the positive magnitudes of the scaled coefficients are A_β^+=410.81990722569515 and (B_s²/12)A_β^+=308.1149304192714. Direct quadrature of the dominant negative radial segment (explicitly truncating the algebraically small inner detour and arc) gives scaled magnitudes
R=20: (515.26005,321.60929), 40: (459.67045,315.53896), 80: (434.19006,311.95910), 160: (422.25277,310.06392), 320: (416.47466,309.09540).
The code differentiates the actual continued integrands, not their predicted asymptotic. The analytically controlled omitted pieces are necessary for the branch identification but negligible after exponential scaling; this numerical check tests the radial prefactor and jump combination, not the contour-topology proof.

```python
from math import *
import numpy as np
from scipy.integrate import quad, quad_vec
from scipy.special import roots_jacobi
a,b,c=1.,2.,3.; B=3.; terms=(3.,0.,0.)
E=(b*b-a*a)**1.5*(c*c-a*a)**.5
A=2*sqrt(2*pi/B)*quad(lambda th:sqrt(th/(1-th))*sqrt(th+(1-th)/2)*exp(B*((a+b)*th+(a+c)*(1-th))/2),0,1,epsabs=1e-9)[0]/sqrt(2)
print('predicted magnitudes',A,B*B*A/12)
q,w=roots_jacobi(32,-.5,.5); q=(q+1)/2;w=w/2
def run(R):
 eps=-R*R-a*a;h=-R*R
 total=np.zeros(2)
 for th,wt in zip(q,w):
  Z0=(a+b)*th+(a+c)*(1-th); T0=th/(b-a)+(1-th)/(c-a)
  def fun(u):
   U=-u/R; T=-u*T0/R;Z=1+u*Z0/R;D=1-2*a*U-eps*U*U;P=1-eps*T
   kap=(a+eps*U)*Z/D
   g1=g2=0.; L=B*(kap-R/2)
   for ti in terms:
    x=kap-ti
    if abs(x)<1e-4:
     L+=log1p(-x/2+x*x/6-x*x*x/24)
     g1+=.5+x/12-x*x*x/720
     g2+=1/12-x*x/240
    else:
     L+=log(-expm1(-x)/x)
     r=exp(-x)
     g1+=1+r/(1-r)-1/x
     g2+=1/(x*x)-r/(1-r)**2
   A0=eps*(a+b)*(a+c)*u/(R*R)*sqrt((a+b)/(a+c))*sqrt(-P)*Z**1.5/(E*D**2.5)
   out=R**3*A0*exp(L)
   a1=1/eps-T/(2*P)+2.5*U*U/D
   a2=-1/eps**2-T*T/(2*P*P)+2.5*U**4/D**2
   k1=Z*U*(1-a*U)/D**2;k2=2*U*U*k1/D
   c1=a1+g1*k1
   c2=a2+a1*a1+2*a1*g1*k1+(g2+g1*g1)*k1*k1+g1*k2
   Tk=D*(1+2*kap*g1)/(2*eps*Z**2)
   rr=(1+4*h*c1+4*h*h*c2/3-2*h*Tk/3)/R**2
   return out*np.array([1.,rr])
  lo=4/R;hi=.10*R
  opts=sorted(set([lo,hi]+[x for x in [.5,1.,1.5,3.] if lo<x<hi]))
  total+=wt*sum((quad_vec(fun,i,j,epsabs=1e-9)[0] for i,j in zip(opts,opts[1:])),np.zeros(2))
 return -total
for R in [20.,40.,80.,160.,320.]:print(R,run(R))
```
