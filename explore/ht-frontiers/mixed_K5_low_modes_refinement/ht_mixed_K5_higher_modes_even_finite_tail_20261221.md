# Even reflection yields a sharper global finite higher-mode ceiling

This concerns only the positive, physically paired higher modes of the
canonical fixed real mixed K5 period, label 2244343341. Let R_K be the
whole physical sum of modes k ≥ K and let C_* be the exact leading
coefficient of K⁵R_K. This is a finite upper bound, not an estimate
obtained by inserting an uncontrolled asymptotic.

## Even averaging in the actual physical phase

Use normal coordinates at u, the endpoint of the half-edge, with
ε = 1/K. Write x = exp_u(εX), y = exp_u(εY), A = |X|, B = |Y|,
D_K = K h_xy, D = |X − Y|, L_K = A + B + D_K and L = A + B + D.
Set w = exp(−εa) and T = 2a + L. The hyperbolic polar metric dominates
the Euclidean normal-coordinate metric, hence D_K ≥ D.

After the exact physical phase factors are combined, their exponential
is exp[−(1 + ε/2)(2a + L_K)]. The remaining angular ratio is the
ordinary nonnegative quotient

    Q_K = sqrt[a(a + B)] / (a + L_K/2)

times a sinhc quotient at most one because L_K ≥ 2B. Here
S(z) = sinh(z)/z with S(0) = 1. Thus Q_K ≤ Q_0, with L in place of L_K.

The transferred site-weight ratio is exp(ℓ_ε(X,Y)). Its log consists
of positive Poisson exponents (3/2, 1/2, 1) for x and (3/2, 1, 1) for y,
relative to the collision value at u. The hyperbolic log-Poisson
Hessian is negative semidefinite along each geodesic. Therefore
ℓ_ε(X,Y) ≤ ε G_u(X,Y), the root tangent linear form. The simultaneous
rotation by π about u sends (X,Y) to (−X,−Y) and leaves all other exact
phase, kernel and area factors invariant. After exact averaging the
site ratio is bounded by cosh(ε G_u), not exp(ε |G_u|). Also

    |G_u| ≤ 3A + (7/2)B ≤ (13/4)L,

using |A − B| ≤ D. The two exact area Jacobians, after extracting their
scale factors, obey

    S(εA) S(εB) ≤ S(ε(A + B)) ≤ S(εT).

S is the moment generating function of the uniform law on [−1,1].
Its log is convex, vanishes at zero and is nondecreasing for positive
arguments; this proves supermultiplicativity on that domain.

Thus K⁵R_K is at most 128sqrt(π) times the true collision-density mass
∫ W_x W_y W_u dA times

    ∫ exp[−(1 + ε/2)T] Q_0 S(εT) cosh(13εT/4) da dX dY.

This is an all-shape bound with the genuine positive phase. In
particular it does not posit sign cancellation among different modes.

## Exact finite bound and ownership

Represent S(εT) as the average of exp(qεT) for q in [−1,1], and cosh
as the average of two exponential shifts. Since Q_0 is homogeneous
of degree zero and T of degree one, the five-dimensional scaled
integral is the exact same C_* channel times the reciprocal fifth
power of the scaling factor. Integrating q gives, for integers K ≥ 4,

    R_K ≤ (C_*/16) Σ over σ = ±1 of:
          (K + 1/2 − σ·13/4 − 1)^(-4)
        − (K + 1/2 − σ·13/4 + 1)^(-4).

The result is no larger than C_*/(K − 15/4)^5 because every exponential
shift in the average is bounded by that extreme. All ideal and contact
regions remain included.

Using the exact C_* = 7sqrt(π)/75 with certified outward digits
0.165429026084514829214496 gives R_8 < 0.000025297993373032.
Retain the exact public Finner caps for whole physical modes 4–7
and apply this tail only to modes k ≥ 8. The resulting complete
physical k ≥ 4 outward charge is 0.000811315116367944. It replaces the
original 0.000861444198764 whole-mode charge once. It does not alter
k0–3, the analytic base, the mode-zero lower or any spatial ownership.
The standard-library exact-constant recomposition checker gives the
full prior ledger and both distinct direct-block variants.
