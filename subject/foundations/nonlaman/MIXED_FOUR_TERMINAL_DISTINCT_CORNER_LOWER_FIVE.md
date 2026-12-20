# A genuine scalar order lower bound of five for the distinct-pin corner

This bound is for the normalized double-scaled cut with d=(1,2,3), not for the fixed finite-source pinned amplitude. Let x=β/r and q=x²/16 as in the [distinct-pin transfer note](MIXED_FOUR_TERMINAL_DISTINCT_SOURCE_DISPLACEMENT_CONNECTION.md). Every nonzero scalar rational ODE in q for the normalized corner has order at least five. The proof uses singular points of a compact spectral distribution and is independent of the moment-transfer eliminator.

## Exact Laplace-density representation

Use g(w)=w^(3/2)√[(6−w)(3−w)/(w−2)] on [2,3]. Before the final jump Euler operator, the x-dependence is the integral of G(−wxu/(1+u²)) against (1+u²)^(-5/2)du g(w)dw, up to an overall nonzero constant. Represent G(y) by ∫₀¹ exp(τy)dτ. Under u=tan φ, the u measure is cos³φ dφ. On u≥0, the two preimages of t=2u/(1+u²) give total density
(cos³φ+sin³φ)/(2√(1−t²))=(1−t/2)/(2√(1−t)), 0<t<1.
After the τ integration the resulting symmetric compact Laplace density on λ∈[−3/2,3/2], up to a single nonzero constant, is
f(λ)=∫_{max(2,2|λ|)}³ [g(w)/w] H(2|λ|/w) dw,
H(s)=∫_s^1 (1−t/2)/(t√(1−t))dt.
Its logarithmic singularity at zero is locally integrable. The Euler operator E_x=x∂x acts on the transformed density as −(E_λ+1), E_λ=λ∂λ in the distribution sense. Thus normalized final Y is the bilateral Laplace transform of the compact distribution μ=E_λ(E_λ−2) f, times a nonzero constant. Distributional integration by parts incorporates every endpoint contribution.

## Five genuinely singular points of μ

At λ=3/2, H(s)=√(1−s) times an analytic function positive at 1. Meanwhile g(w)/w is √(3−w) times an analytic function positive at 3. Substitution w=2λ+(3−2λ)t gives f=(3−2λ)^2 times an analytic function positive at 3/2 on the left and f=0 on the right. Applying E_λ(E_λ−2)=λ²∂²−λ∂ leaves a nonzero step. Reflection gives the same singularity at −3/2.

At λ=1 use y=w−2 and δ=2λ−2. The local threshold contribution is of the form ∫_{max(0,δ)}^ε √(y−δ)/√y A(y,δ)dy with A real analytic and A(0,0)>0. On the δ<0 side its first δ derivative is −A(0,0)/2 times ∫₀^ε [y(y−δ)]^(-1/2)dy plus a bounded remainder. The integral equals 2 asinh√(ε/(−δ)). More directly its second derivative is −A(0,0)/4 times ∫₀^ε y^(-1/2)(y−δ)^(-3/2)dy plus O(log(1/|δ|)); the latter bound follows from A(y,δ)−A(0,0)=O(y+|δ|) and the bounded first and second derivatives of A. The displayed integral times (−δ) tends to ∫₀^∞ t^(-1/2)(1+t)^(-3/2)dt=2. The second-order Euler action therefore has a nonzero simple pole on this side, independent of the choice of distributional continuation at the point. Reflection gives −1.

At λ=0 expand (1−t/2)/√(1−t)=1+t²/8+t³/8+O(t⁴). Uniformly over the integration w∈[2,3] this gives f(λ)=−A₀ log|λ|+A₁+A₂ λ²+A₃|λ|³+O(λ⁴), with A₃=−(1/24) ∫₂³[g(w)/w](2/w)^3 dw≠0; omitted terms are convergent one-sided power series. The distribution identity E_λ log|λ|=1 shows that E_λ(E_λ−2) replaces the log by a smooth constant and annihilates A₁,A₂ terms. The nonzero |λ|³ coefficient survives with multiplier 3. Hence μ is not smooth at zero.

## Order certificate

Suppose an ODE in x is ∑_{j=0}^m p_j(x)∂_x^j Y=0 with polynomial coefficients, not all zero; rational coefficients can be cleared. Under the bilateral Laplace transform, ∂_x becomes multiplication by λ and x becomes −∂_λ. Injectivity on compact distributions implies ∑ p_j(−∂_λ) λ^j μ=0. Let N=max deg p_j and c_j=[x^N]p_j. The transformed differential operator has derivative-order N and its leading coefficient is (−1)^N∑ c_j λ^j, a nonzero polynomial of degree at most m. A distribution solution of an ordinary scalar differential equation is smooth on every open interval where its leading coefficient does not vanish: rewrite it as a first-order system for μ and its first N−1 derivatives, multiply by a smooth inverse fundamental matrix, and use that a distribution with zero derivative is locally constant. The N=0 case is immediate. Thus the leading polynomial vanishes at all five distinct singular points −3/2,−1,0,1,3/2, giving m≥5. Rational q-operators pull back through q=x²/16 without changing order, proving the stated bound. This reasoning does not assume or identify any actual Stokes matrices, does not claim minimal order five, and does not use the size of the discrete recurrence as a scalar order.

## Exact small checks

A cold symbolic check of the phases and Taylor terms needs only:
```python
import sympy as s
t=s.symbols('t')
assert s.series((1-t/2)/s.sqrt(1-t),t,0,4).removeO()==1+t**2/8+t**3/8
assert s.beta(s.Rational(1,2),1)==2
# Candidate roots of the highest-x-degree symbol, not an annihilator:
assert s.factor(s.prod(t-r for r in [-s.Rational(3,2),-1,0,1,s.Rational(3,2)]))==t*(t-1)*(t+1)*(2*t-3)*(2*t+3)/4
```
