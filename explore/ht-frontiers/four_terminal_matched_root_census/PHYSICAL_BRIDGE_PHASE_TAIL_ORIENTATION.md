# Exact tail orientation at accepted canonical bridge interface folds
Independent cold symbolic factorization EXIT0 from immutable physical angular source. For any real physical 0<δ<1, η>0, q<1 (the bridge parameterization), the angular leading-phase polynomial satisfies
U_3(1,z,k)=−δ^6 η(1+δη)^2(δη−2η−1)^2/2<0,
where z=1−δ, k=(1−ηδ)/2. This is an exact polynomial identity, not a numerical seed trend.

Writing ξ=S→+∞ in the original angular H, region x,s≥1/2 permits x=1−u/S, s=1−v/S. The body is proportional to S^(-3/2) u^(-1/2) after measure extraction, and exponential e^(S−u−v+uv/S). Since u,v≤S/2, its renormalized absolute exponential is at most e^(-(u+v)/2). Smooth bounded denominators for fixed q<1 and polynomial factors permit dominated convergence; remainder regions x<1/2 or s<1/2 carry exponential suppression. Only j=3 survives normalization, and the u,v moments give √π and 1. Thus
lim_(S→∞) e^(-S) S^(-3/2) H(S)=U_3(1,z,k)/[√π (1−q)^(3/2)]<0.
This remains uniform on compact bridge parameter boxes bounded away from δ=0 or q=1, but no quantitative finite-phase threshold is deduced here.

On the negative-real side, the pinned exact angular asymptotic constant is
lim_(S→∞) S H(−S)=−(1−k)^2(1+z)·(2/π)K(q)·δ² C_hat(δ,η).
All 175 proposed canonical node boxes had strict actual Θ>0 by independent AGM normalization; this means δ>δ_c, and on the verified threshold domain C_hat decreases with δ and C_hat(δ_c,η)=0. Therefore the left tail is positive, and this statement needs no angular root existence until a particular node is accepted.

At any angular-accepted strict minimum double zero in these node boxes, H is positive immediately on either side of that zero and negative on the far right, so at least one additional sign-changing real root occurs to its right. Exact tail signs alone do not count all roots, do not force that extra root simple, and do not identify the two still-separated global branches. If continuity is established in a moving tube whose actual Θ>0 is independently guarded, the same statement holds there.

## Exact coefficient replay
```python
from pathlib import Path
import hashlib,json,sys
import sympy as s
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
U=json.loads(raw)
d,e=s.symbols('d e')
term=sum(s.Rational(n,q)*(1-d)**z*((1-e*d)/2)**k for ((i,z,k),n,q) in U[3])
expect=-d**6*e*(1+d*e)**2*(d*e-2*e-1)**2/2
assert s.Poly(term-expect,d,e).is_zero
print('PASS exact angular endpoint leading coefficient')
```
