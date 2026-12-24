# Finite real phase in the matched physical crossover δ/r_ε→L
This is an exact matched analytic limit with pinned algebraic replay, not a density atlas or all-phase census. Let ε=η−1/6→0+, r_ε the born small positive zero of limiting J, and assume δ/r_ε→L∈(0,∞). For original physical G=e^−ξH, uniformly in ξ on every compact real interval (including one ξ derivative),
π G/(δ² ε) → −4 F(ξ)[γ−log L+K(ξ)],
F(ξ)=(1−e^−ξ)/ξ>0 (F(0)=1),
K(ξ)=∫₀¹ [x^(3/2)R_ξ(x)−1]/(1−x) dx,
R_ξ(x)=(e^(ξx)−1)/[x(e^ξ−1)] (R₀=1).
This is for δ comparable to r_ε, outside the [earlier scaled-root transfer](FOUR_TERMINAL_JOINT_CORNER_FINITE_DELTA_TRANSFER.md) at δ=o(ε r_ε).

The matched bracket has one simple finite real zero iff 0<L<4 exp(γ−2). The limiting phase is positive for L<4 exp(γ−8/3), zero at equality, and negative for 4 exp(γ−8/3)<L<4 exp(γ−2). The physical root converges to this phase and is unique/simple in its fixed small neighborhood (indeed all other fixed compact phase sets avoiding this root are free of zeros for sufficiently small ε). If L≥4 exp(γ−2), including equality, the physical amplitude is strictly positive on each fixed compact real phase interval for sufficiently small ε; there is no bounded root sequence. None of these statements excludes roots with |ξ|→∞, including those with ξ proportional to 1/δ.

## Fixed-x expansion and contact term
Set a=η+1/2, B=(2η+1)(1−6η)/2 and f_s(x)=e^(−ξ(1−xs)), p=1−x. At z=1−δ,k=(1−ηδ)/2, the pinned U_j start at δ² at fixed x: U_j=δ² V_j(x)+δ³ T_j(x)+O(δ⁴), polynomials with bounded k path coefficients. The exact replay checks V₃=0, V₀=Bp+p²L₀, V_j=p²L_j for j=1,2, and T_j(1)=0 for j≥1 while T₀(1)=−(3/2)η(2η+1)². The normalized angular weight without 1/π is 1/[√x√p(1−qx)^(3/2)], and 1−qx=(p+aδ)(1+O(δ)) uniformly. This relative error costs O(δ[1+log(1/δ)]) after dividing G by δ²: the only divergent V_j integral is logarithmic and the δ T_j term integral is bounded. Higher jets similarly cost O(δ), since angular weight integral is O(δ^−1). These estimates and the following ones are uniform on compact η around 1/6 and compact real ξ, also after one ξ derivative.

Separate each T_j's value at x=1. The remaining δ term vanishes linearly in p and costs O(δ[1+log(1/δ)]). The constant T₀(1) contributes (2/a)T₀(1) F=−6η(2η+1)F, using δ∫₀∞ p^−1/2(p+aδ)^−3/2 dp=2/a. Replacing x^−1/2 f_s(x) by f_s(1) there costs O(δ log), by subtracting their O(p) difference near x=1 (near x=0 the singular factor x^−1/2 is integrable). For the Bp term, subtract its f_s(1) contribution in the same way. The scalar kernel primitive gives
∫₀¹ p^(1/2)(p+aδ)^−3/2 dp = log(1/(aδ))+log4−2+O(δ).
For the difference term replace that kernel by 1/p at cost O(δ[1+log(1/δ)]), since the bracket vanishes linearly near p=0. For the remaining p² terms the same bound holds when replacing p^(3/2)/(p+aδ)^(3/2) by 1. This justifies termwise finite parts without taking δ≡0 in the singular term.

For the ordinary bulk, integrate by parts in x using (ξs)^j f_s=∂_x^j f_s. The exact identities checked below show the residual bulk density equals −B(x+1)/√x and the total boundary term 12η f_s(1); all x=0 boundary terms vanish and no derivative-of-f_s boundary remains. Combining contact + bulk boundary gives 6η(1−2η) F. Combining residual bulk with the finite-part difference term simplifies exactly to B K(ξ) F, because 1/(1−x)−(x+1)=x²/(1−x) and ∫ f_s(x)ds=F R_ξ(x). Therefore the full uniform expansion is
π G/δ² = F{6η(1−2η)+B[log(1/(aδ))+log4−2+K(ξ)]} +O(δ[1+log(1/δ)]).
The [exponentially small limiting root identity](FOUR_TERMINAL_JOINT_CORNER_LOCAL_ROOT_CENSUS.md) gives log(1/(a r_ε))=η(1−2η)/(aε)−log4+2+γ+o(1). Multiplying by B=−6aε cancels the contact+boundary constant. Since δ/r_ε→L and δlog(1/δ)=o(ε), the displayed matched limit follows.

## Exact sign geometry
R_ξ(x)=(1/x) times the probability of [0,x] for the exponential tilt proportional to e^(ξ y) on y∈[0,1]. For 0<x<1 its ξ derivative is strictly negative (covariance of the lower interval indicator with y). Consequently K strictly decreases, with K′<0 even at finite ξ; the derivative integral is justified by smoothness and vanishing at x=1 of ∂_ξ R. As ξ→−∞ the ratio R→1/x and K→∫(√x−1)/(1−x)=2log2−2 by domination between the ξ=0 and limiting integrands. At ξ=0 use ∫(x^(3/2)−1)/(1−x)=2log2−8/3. At ξ→∞ R→0 on x<1 and monotone convergence gives K→−∞. This proves necessary/sufficient conditions and simple positive slope of the matched normalized amplitude at its sole zero. Compact C¹ convergence yields the physical root claims, not an all-phase census.

## Exact pinned algebra replay
Use Python 3, SymPy, and the pinned `scaled_u.json` from the [joint-corner proof](FOUR_TERMINAL_JOINT_EQUAL_RATIO_LATE_TIME_CORNER.md). Independent exact replay reproduced the fixed-position jets and all integration-by-parts identities.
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

V=[]
for j,L in enumerate(json.loads(raw)):
 A=sum(s.Rational(n,den)*x**i*z**v*k**l for ((i,v,l),n,den) in L)
 P=s.Poly(A.subs({z:1-d,k:(1-E*d)/2}),d)
 assert P.nth(0)==P.nth(1)==0
 V.append(s.factor(P.nth(2)))
 assert s.factor(P.nth(3).subs(x,1)-(target[0].subs(u,0) if j==0 else 0))==0
B=(2*E+1)*(1-6*E)/2
assert s.factor(s.cancel(V[0]/(1-x)).subs(x,1)-B)==0
assert V[3]==0
R=[s.cancel((V[0]-B*(1-x))/(1-x)**2)/s.sqrt(x)]+[s.cancel(V[j]/(1-x)**2)/s.sqrt(x) for j in (1,2)]
assert s.factor(R[0]-s.diff(R[1],x)+s.diff(R[2],x,2)+B*(x+1)/s.sqrt(x))==0
assert s.factor((R[1]-s.diff(R[2],x)).subs(x,1)-12*E)==0
assert R[2].subs(x,1)==0
assert s.limit(R[1]-s.diff(R[2],x),x,0)==0 and s.limit(R[2],x,0)==0
print('PASS fixed-x δ² jets and exact bulk integration by parts')
```
