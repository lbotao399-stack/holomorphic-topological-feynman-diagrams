# Strict shear monotonicity of beta-free angular profile on one central slab

In the remaining finite right-source chamber r∈[.418,.52], the beta-free angular threshold Kcrit(r,σ,b) is **strictly decreasing in b at fixed r,σ whenever .48≤σ≤.52 and 0<b≤1/4**. Here σ=a_M/a_F is projected slope ratio, b=a_F=tanh g, M is toward median, F away far tip, and g=l_F>0. This excludes any interior angular first-onset critical zero in that slab. No monotonic assertion outside it, no actual onset determination, no Haar replay. Proof is a single analytic derivative budget with exact Bernstein bounds, no angular nodes.

## Normalized score and angle derivatives

Set y=b², g=atanh b, G=g², s=atanh(σ b)/atanh b. Let f(y)=atanh(sqrt y)/sqrt y=Σ_{n≥0} y^n/(2n+1). Thus G=y f(y)², s=σ f(σ² y)/f(y). For 0<y≤1/16 exact elementary bounds yield
    .469<s≤.52,  −.145<s_y<−.109,  G≤.066, 1≤G_y<1.10.
Indeed f≤1+y/[3(1−y)]<1.023, f′≥1/3 and f′≤1/3+(2/5)y+y²/[2(1−y)]. Dividing the last upper by 1+y/3 gives f′/f<.354 from increasing upper ratio on [0,1/16]. Also σ² f′(σ²y)/f(σ²y)>.48²/(3·1.006)>.0763 and <.2704[1/3+.0169/(2(1−.0169))]<.0925. With f′/f>1/(3·1.023), differentiating log s gives the stated upper and lower bounds. G_y=f²+2y f f′ similarly.

Let N=S_apex/G, F=S_far/G, M=−S_median/G. The generic g² coefficient q(s) for N,F,−M is respectively (−1+3s−s²)/2, (1−s−s²)/2, (s²−s−1)/2. The g⁴ coefficient polynomials p0,pF,pM are
    p0=(−5+33s−54s²+33s³−5s⁴)/48,
    pF=(2−4s+15s²−13s³−5s⁴)/48,
    pM=(−5−13s+15s²−4s³+2s⁴)/48.
Write normalized signed score as q+G p+E(s,G). On .469≤s≤.52, exact Bernstein bounds give 0<p0<.04, 0<pF<.039, −.17<pM<−.168 and |p_i′|<.1. The full cosine expansion has three cosh arguments linear in s times g, individual slopes ≤3/2 and absolute coefficients ≤3/2. For n≥3 the absolute normalized coefficient on G^(n−1) is ≤(3/2)^(2n)/(2n)!, and its s derivative ≤2(2n)(3/2)^(2n)/(2n)!. Summing geometric tails on G≤.066 gives |E|≤.016 G², |∂_G E|≤.032 G, |∂_s E|≤.20 G²; hence |dE/dy|<.0025.

Putting together signs and these bounds,
    N_y ≤−.98·.109+.04·1.10+.066·.1·.145+.0025 <0,
    F_y ≤1.02·.145+.039·1.10+.066·.1·.145+.0025 <.195,
    M_y ≥−.031·.145+.168−.066·.1·.145−.0025 >.160.
Also .624<M<.637, 0<F<.159 from q and p enclosures. N>0 follows prior residual chamber proof (also immediate here). All these normalized differentiations are at fixed σ.

## Geometric weights and denominator derivative

Use x=p/u, T=tanh R, t=Tz, D=√(1+x²), A=σ(1+x)/(σ+x²), B=x(1+x)/(σ+x²) in beta-free profile note [the beta-free profile construction](K5_RIGHT_BETA_FREE_ANGULAR_THRESHOLD_PROFILE.md). Then t=(σ−x)D/(σ+x²), x<.223 on slab: initial D<1.069 and t>.59 imply x≤.52(1−.59/1.069)<.234, refine D<1.028 to get x<.223, hence D<1.025. Angle-normalized tip bases a_M=√B(1−σ² y)^(1/4), a_F=√A(1−y)^(1/4). Their ratio a_F/a_M≤√(σ/x)≤√[(1+.82·.223)/.18]<2.57.

Define α=A_x/A with 0<α≤1 and E_x^t=−t_x/t>0. Then B_x/B=α+1/x. In exact geometry y=J(x)(1−z²), J=T²/[A²(1+x²)] is decreasing, and y_x>0 by nonfolding lemma. Thus y_x≤2J z² E_x^t. Since E_x^t=1/(σ−x)−x/(1+x²)+2x/(σ+x²), and x/(σ−x)≤D/t−1, one gets xE_x^t≤D/t−1+.188 (2x²/(σ+x²)<.188). Hence J z² xE_x^t ≤D t−.812 t² ≤D²/(4·.812). The geometric logarithmic derivative μ=(log√B)_y≥1/(4 J z² xE_x^t)≥.812/D²>.77. Also (log√A)_y≤[x/(1+x)]μ<.183μ. Including the b factors yields
    (log a_M)_y ≥ μ−.069,    (log a_F)_y≤.183 μ.
Here σ²/[4(1−σ² y)]<.069 is the only adverse tilt correction for median base.

The positive beta-free denominator D_loss=a_M M−a_F F (with both scores normalized by G) has derivative
    D_loss′/a_M ≥ .160−2.57·.195−.069·.637 + .77(.624−.183·2.57·.159)>0.
The coefficient multiplying μ is positive, so replacing μ by .77 is valid. Also denominator itself positive (already shown globally in residual chamber, or .624−2.57·.159>0 directly). Therefore Kcrit=N/D_loss has Kcrit_y<0, hence Kcrit_b<0 for b>0. This rules out stationary onset within the slab, including finite points arbitrarily close to b=0. It says nothing about other σ or b>.25.

## Exact rational ingredients check

```python
from fractions import Fraction as F
from math import comb
l,h=F(469,1000),F(52,100)
def bern(c):
 n=len(c)-1
 P=[sum(c[k]*comb(k,i)*l**(k-i)*(h-l)**i for k in range(i,n+1)) for i in range(n+1)]
 return [sum(P[i]*F(comb(j,i),comb(n,i)) for i in range(j+1)) for j in range(n+1)]
for a,L,U in [([-5,33,-54,33,-5],F(0),F(4,100)),([2,-4,15,-13,-5],F(0),F(39,1000)),([-5,-13,15,-4,2],-F(17,100),-F(168,1000))]:
 p=[F(x,48) for x in a]
 assert all(L<x<U for x in bern(p))
 assert all(abs(x)<F(1,10) for x in bern([j*p[j] for j in range(1,5)]))
assert F(160,1000)-F(257,100)*F(195,1000)-F(69,1000)*F(637,1000)+F(77,100)*(F(624,1000)-F(183,1000)*F(257,100)*F(159,1000))>0

print('PASS exact central-slab derivative ingredients')
```