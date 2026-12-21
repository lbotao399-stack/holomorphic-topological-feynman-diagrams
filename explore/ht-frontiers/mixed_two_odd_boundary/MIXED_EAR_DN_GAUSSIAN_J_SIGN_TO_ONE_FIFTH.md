# Negative physical Gaussian J through passive b=1/5

For the same fixed reflected a=−1 Gaussian and complete compensated DN observable, j(b)<−7 B_1(b)/80 for 0<b≤1/5. The new slice [1/20,1/5] contributes at most −7/160000 in the normalized J units. This is not a total compact or full J result, or a finite-width slope claim.

## Exact signed primitive comparison

Use the notation and exact derivative formula of MIXED_EAR_DN_GAUSSIAN_J_PRIMITIVE_SIGN_EXTENSION.md. At each λ,θ the primitive integrand in −dot Pflat+Pflat/2 is −g_++2E(dot g_-−g_-). For μ_-≥0, its two terms are nonpositive by the earlier proof. For μ_-<0 put m=−μ_-∈(0,1], G=|g_-|, and H=exp(−Qm²)/√(L+d). Oddness and monotonicity of the physical primitive give g_+≥G, since μ_+=1. Discard the nonpositive cubic term from dot g_-. Then
\[
-g_++2E(\dot g_--g_-)\le E[(1-Q)G-2\theta H].
\]
But G/H≤m exp(Qm²), and (1−Q)exp(Qm²)≤1 by 1−Q≤exp(−Q). The right side is at most E(m−2θ)H=−EH. Thus −dot Pflat+Pflat/2≤0, for all passive b>0. No angular cancellation between different variances is used.

For the value Pflat itself, retain only μ_-<0. Then Pflat≤(2b/3)∫_(1/2)^1 F³(2θ−1)/√d dθ=2b(1/2+17π/128)<2b. In the integral substitute θ=(1+sin t)/2 so the weight with dθ becomes sin t dt, F=1+sin(t)/2, and t ranges from 0 to π/2.

## Small exact Dflat directed certificate

The lower box formula is unchanged from MIXED_EAR_DN_GAUSSIAN_J_SIGN_TO_ONE_TWENTIETH.md, except replace R=t/20 by R=t/5, clip the phase lower at zero, and use the following 11 radial endpoints and 32 angular bins. All sqrt and exponential bounds remain elementary. Independent BigInt evaluation passed D>2/5 (approximate display .40503844228545766). Portable full replay:

```python
from fractions import Fraction as F
D = s = F(0)
for it in [1,2,3,4,6,8,12,16,24,32,48]:
    t = F(it,32)
    R = t/5
    angular = F(0)
    for j in range(32):
        u,v = F(j,32),F(j+1,32)
        d0 = min(u*(1-u),v*(1-v))
        m2 = max((1-2*u)**2,(1-2*v)**2)
        q = R/(R+d0)
        A = ((F(1,2)+v)**5-(F(1,2)+u)**5)/5
        angular += A*((1-q)+max(0,1-4*R)*(1-q*m2))/2
    D += angular*(2-4*R)*((1+s)**(-4)-(1+t)**(-4))/4
    s = t
assert D > F(2,5)
assert F(1,5) < F(9,20)**2
assert -D/2 + F(9,80) < -F(7,80)

```

Since U=Dflat−Pflat>2/5−2b≥0, apply 0≤∂w B_1≤B_1/2. The previously verified signed angular derivative dot Dflat≤√b/4 and new primitive sign give dot U−U/2<−7/80. No log counterterm occurs for b<1. On the new slice B_1≥exp(−4b)√b/20≥1/300, using exp(−4b)>1/3 and √b>1/5; multiply by the interval length 3/20 to get the stated partial integral upper.