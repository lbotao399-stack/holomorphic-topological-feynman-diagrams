# Exact next global higher-mode term from paired-phase cancellation

Canonical real fixed mixed K5 2244343341, complete paired physical
positive angular remainder R_K and exact leading coefficient
C_* = 7sqrt(π)/75. The result is

    R_K = C_* K^(-5) − (5/2) C_* K^(-6) + O(K^(-7)).

The first two terms equal C_* (K+1/2)^(-5) up to O(K^(-7)).
This is a global asymptotic of the physical canonical tail; no
practical finite-K second-order remainder is claimed. Use the separate
proved finite inequality when recomposing exact archive bounds.

## Exact factorization

Root normal coordinates at u, the half-edge endpoint. Set ε=1/K,
A=|X|, B=|Y|, D_ε=K h_xy, D=|X−Y|, L_ε=A+B+D_ε, L=A+B+D and T=2a+L.
Under w=exp(−a/K) the exact angle, Jacobian and normalized geodesic
factors put the full exponential at

    exp[−(1+ε/2)(2a+L_ε)].

The remaining ratio Q_ε equals sqrt[a(a+B)]/(a+L_ε/2), times the
separate quotient of sinhc factors

    S_ε = sqrt[S(εa) S(ε(a+B))] / S(ε(a+L_ε/2)),   S(z)=sinh(z)/z.

The transferred site comparison with the collision product
W_x(u)W_y(u)W_u(u) equals exp(ℓ_ε), with positive Poisson exponents
(3/2,1/2,1) at x and (3/2,1,1) at y. Exact log expansion gives

    ℓ_ε = ε G_u(X,Y) + O(ε²(A²+B²)),
    |ℓ_ε| ≤ (7/2) ε(A+B).

Here G_u is a linear form in (X,Y). Its uniform second derivative
bound follows from the hyperbolic identity that the Hessian of
log P is the negative of g minus the rank-one outer product of
d log P with itself, i.e. −[g − d log P ⊗ d log P]. Compute it for
P=y/2 at the infinity anchor in the upper half plane, then transfer
by isometry; its norm is at most one.

## Uniform integrable second-order remainder

Let R=max(A,B). Apply the hyperbolic normal metric upper bound to the
straight segment from X to Y in the Euclidean disk of radius R.
Together with polar metric dominance this gives

    0 ≤ D_ε−D ≤ D[S(εR)−1] ≤ D ε² R² exp(εR)/6.

The last inequality follows termwise from the factorial
coefficients of sinh. The exact area multiplier S(εA)S(εB)
differs from one by at most ε²(A²+B²) exp[ε(A+B)]/6.

Also Q_ε/Q_0 differs from one by at most (D_ε−D)/L, off the null set
T=0. Since L_ε≥2B, 0<S_ε≤1. The inequality 1−1/S(z)≤z²/6 for z≥0
follows from the series comparison S(z)≤(1−z²/6)^(-1) for z²<6,
using (2n+1)!≥6^n; for z²≥6 the claimed upper is already ≥1.
It bounds |1−S_ε| by ε²(a+L_ε/2)²/6. Use L_ε≤exp(εR)L to
give an O(ε²) factor with polynomial T times exp(2εT).

The exponent can use L in place of L_ε with error bounded by
exp(−T)(1+ε/2)(D_ε−D). Then exp[−(1+ε/2)T] equals
exp(−T)[1−ε T/2+O(ε²T²)]. The site factor similarly equals
1+ε G_u+O(ε² T² exp[(7/2)εT]), by the exact log estimate and
ordinary exponential Taylor remainder.

Combining these bounds leaves an integrable uniform remainder at most
ε² C (1+T)^d exp(−T/2) W_x(u)W_y(u)W_u(u) for small ε, e.g.
0<ε≤1/32, with finite absolute C,d. All positive exponential losses
are bounded by 8 εT. Since T≥2a+A+B and the true collision-density
product is integrable, this controls the root ideal regions,
unbounded tangent vectors, and the full angular-layer variable a
without deleting the coincidence set.

## Odd linear site term and exact next coefficient

To first order the rescaled physical integrand relative to the
collision density times exp(−T)Q_0 is 1+ε(G_u−T/2). Simultaneous
inversion (X,Y)→(−X,−Y) preserves A,B,D,a,Q_0 and T and negates
G_u, so its contribution is exactly zero at every finite u.
For the remaining term Q_0 is degree zero and T degree one in the
five integration variables. Thus scaling gives

    ∫ exp(−λT) Q_0 = λ^(-5) ∫ exp(−T) Q_0,

and differentiation gives ∫ T exp(−T)Q_0 = 5∫ exp(−T)Q_0,
justified by the same exponential domination. The exact next
coefficient is therefore −5C_*/2 = −7sqrt(π)/30. No extra physical
phase factor or extension to an unpaired source sign is assumed.
