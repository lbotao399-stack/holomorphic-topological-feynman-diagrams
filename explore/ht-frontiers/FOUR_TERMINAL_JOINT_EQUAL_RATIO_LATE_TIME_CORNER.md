# Joint b→1+, t→1− corner: nonuniform crossover of positive scaled real-phase profile
The [equal-ratio root census](FOUR_TERMINAL_EQUAL_RATIO_ALL_COMPACT_TIMES.md) assumes time stays in a compact subset of the physical interval. The following result treats a different, joint limit. Set δ=1−1/b, k=t/(1+t), η=(1−2k)/δ, ρ=δξ. For η in any compact subset of [0,∞), ρ in any compact subset of (0,∞), as δ→0+ the actual normalized amplitude satisfies uniformly
δ^−3 G(ρ/δ)=J(ρ,η)+O(δ),
J(ρ,η)=(πρ)^−1∫₀∞ exp(−ρu) [P_0+ρP_1+ρ²P_2+ρ³P_3]/[√u (u+a)^(3/2)] du, a=η+1/2.
The same uniform error holds for a fixed finite number of ρ derivatives. At η=0 this is a one-sided limit (the physical parameters have η>0). Polynomials P_j are explicit in the replay below. This time-dependent corner has a different sign profile and invalidates naive uniform continuation of the fixed-compact-time cubic.

## Proof of limit and normalization
Use the pinned integral for G=e^(−ξ)H with arcsine probability in x and uniform s. Substitute x=1−δu, xs=1−δv. On the wedge 0≤u≤v≤1/δ the rescaled measure is du dv/[π√u(1−δu)^(3/2)((1−qx)/δ)^(3/2)] since the angular denominator cancels the Jacobian's δ^(3/2). Here q=(2−δ)(1−ηδ)/2, and (1−qx)/δ=u+a+O(δ(1+u)) uniformly on compact η; in particular it is uniformly comparable to u+a. The power is (ξs)^j=δ^−jρ^j(1−δv)^j/(1−δu)^j. The pinned jets have exact first nonzero order j+3 in δ upon substituting x,z,k, with coefficient P_j; hence net δ³. On x≥1/2 polynomial jet remainders, the angular factors, and s^j differ from their limiting terms by at most δ times a polynomial in u,v against the dominated Gaussian-like wedge kernel u^−1/2 exp(−ρ_min v) (the denominator u+a≥1/2). Factors from any prescribed finite number of ρ derivatives are also polynomial. Under x<1/2 the original integral is only polynomial in 1/δ times exp(−ρ_min/(2δ)), since qx≤1/2; extending the limiting wedge similarly costs an exponentially small tail. Finally ∫_u^∞e^(−ρv)dv=e^(−ρu)/ρ, giving the stated 1/(πρ) factor.

## Exact sign crossover
Let I=πρJ. As ρ↓0, P_0 has linear-u coefficient B=(2η+1)(1−6η)/2, and u/[√u(u+a)^(3/2)] has tail 1/u+O(u^−2). Thus I=B log(1/ρ)+O(1). At η=1/6 where B=0, compute the finite limit: P_0's constant times ∫₀∞u^−1/2(u+a)^−3/2=2/a contributes −6η(2η+1), ρP_1's leading u² coefficient contributes 12η+2, ρ²P_2's leading u³ coefficient contributes −2, and ρ³P_3 vanishes. The lower monomials with positive powers of ρ vanish by the tail estimates. Total 6η(1−2η)=2/3 there. This follows also from ρ∫ e^(−ρu)u²/[√u(u+a)^(3/2)]→1 and ρ²∫ e^(−ρu)u³/[√u(u+a)^(3/2)]→1 by rescaling and domination.

For ρ→∞ with η>0, P_3(0)=−η(2η+1)²/2<0 dominates by Watson rescaling and J is eventually negative. At η=0, P_3=0 and P_2=−u(2u+1)^2/2 dominates the other terms at large ρ, again giving negative J (of order ρ^−1/2). Thus the small-ρ sign is positive for 0≤η≤1/6, negative for η>1/6, whereas the large-ρ sign is always negative. These end signs concern the limit J for fixed η, not joint uniformity in ρ and δ.

At ρ=1 put w=e^−u/[√u(u+a)^(3/2)], m_j=∫u^j w, and R=∫u/(u+a)w. Integration of (u²w)' and (u³w)' gives m2=(3a/2)R and m3=m2+(3a/2)m1−(3a²/2)R; all boundary terms vanish. The exact polynomial sum at ρ=1 (checked below) gives
πJ(1,η)=(3a/2)(6η−1)R +(2η+1)(6η−1/2)m1 +2η(2η+1)^2 m0.
This is strictly positive for all η≥1/6, and strictly negative at η=0. Consequently η>1/6 yields at least two distinct positive-scale sign crossings in J (negative, positive, negative), and η≤1/6 gives at least one; corresponding sampled sign crossings persist in the physical G along fixed η>0 or paths tending to the same η by local uniform convergence. This is an existence/sign theorem, not an exhaustive zero count or proof of simplicity.

## Exact pinned jet script
Regenerate `scaled_u.json` with the exact procedure in the [0.76 certificate](FOUR_TERMINAL_DISCRIMINANT_SEVENTY_SIX.md) and pass its path to this replay. The four pinned jets and the unit-phase polynomial were checked exactly.
```python
import sympy as s,json,hashlib,sys
from pathlib import Path
x,z,k,d,u,E=s.symbols('x z k d u E')
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
target=[
 -(2*E+1)*(6*E**2+6*E*u+3*E-u)/2,
 (28*E**3+48*E**2*u+28*E**2+24*E*u**2+28*E*u+7*E+4*u**2+2*u)/2,
 -(2*E+2*u+1)*(-2*E**2+4*E*u-E+2*u**2+u)/2,
 -E*(2*E+2*u+1)**2/2
]
for j,L in enumerate(json.loads(raw)):
 A=sum(s.Rational(n,den)*x**i*z**v*k**l for ((i,v,l),n,den) in L)
 P=s.Poly(A.subs({x:1-u*d,z:1-d,k:(1-E*d)/2}),d)
 assert min(i[0] for i in P.monoms())==j+3
 assert s.factor(P.nth(j+3)-target[j])==0
assert s.factor(sum(target)-(-2*u**3+4*E*u**2+(2*E+1)*(6*E+1)*u+2*E*(2*E+1)**2))==0
print('PASS four corner jets and unit-phase combination')
```
