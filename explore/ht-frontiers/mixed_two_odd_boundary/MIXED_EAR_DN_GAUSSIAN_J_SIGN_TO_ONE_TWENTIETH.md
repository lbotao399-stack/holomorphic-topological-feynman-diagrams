# Physical Gaussian compact J is negative through passive b=1/20

At the same fixed reflected a=−1 and in the normalized equality finite part, j(b)<−(9/200) B_1(b) on 0<b≤1/20. In particular the new slice [1/40,1/20] contributes at most −27/6400000. This is not about the total J or the finite-width derivative.

Use L=bλ. Retain only λ in the three bins [0,1/8], [1/8,1/4], [1/4,1/2] of the positive bare Dflat, using the physical fair average of both Gaussian rays. For λ-bin [s,t] use R=t/20 so L≤R; in each angular bin [u,v], define d0=min(u(1−u),v(1−v)), M=max((1−2u)^2,(1−2v)^2), q=R/(R+d0). The exact Gaussian lower uses (L+d)^−1/2≥2−4R (tangent at d+L=1/4), plus Gaussian e^−Q≥1−q, minus Gaussian e^−Qμ²≥1−qM, and minus phase e^−4L≥1−4R. The angle weight integrates exactly as ((1/2+v)^5−(1/2+u)^5)/5. No representative angle is sampled.

The following Python standard-library replay sums 3×16 rational boxes. An independent BigInt fraction evaluation gave 6392454420356067251369835524201482180364821 / 14797661244352692664220095159042375680000000 for Dflat's lower (>43/100).

```python
from fractions import Fraction as F
D = F(0)
s = F(0)
for t in [F(1,8), F(1,4), F(1,2)]:
    R = t/20
    angular = F(0)
    for j in range(16):
        u, v = F(j,16), F(j+1,16)
        d0 = min(u*(1-u), v*(1-v))
        M = max((1-2*u)**2, (1-2*v)**2)
        q = R/(R+d0)
        A = ((F(1,2)+v)**5-(F(1,2)+u)**5)/5
        angular += A*((1-q)+(1-4*R)*(1-q*M))/2
    D += angular*(2-4*R)*((1+s)**(-4)-(1+t)**(-4))/4
    s = t
assert D == F(6392454420356067251369835524201482180364821,
              14797661244352692664220095159042375680000000)
assert D > F(43,100)
assert -D/2 + F(9,160) + F(9,80) < -F(9,200)
```

Combine |Pflat|<4b, giving U>0, and the previously verified signed derivatives dot Dflat≤√b/4 and −dot Pflat+Pflat/2≤9b/4. Thus dot U−U/2≤−Dflat/2+√b/4+9b/4<−9/200, using √b≤9/40. Apply the exact correlated 0≤∂w B_1≤B_1/2 and absence of the counterterm below b=1. On the new slice B_1≥exp(−4b)√b/20≥3/800 because exp(−4b)≥1/2 and √b≥3/20. Integration over length 1/40 proves the stated partial bound.