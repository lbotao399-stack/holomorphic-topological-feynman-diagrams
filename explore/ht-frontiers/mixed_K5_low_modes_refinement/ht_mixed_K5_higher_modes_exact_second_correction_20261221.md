# The complete physical K5 higher-mode remainder through K^(-7)

Canonical fixed real mixed K5 2244343341, ordinary xy/xu and half
yu. R_K is the whole positive physically phase-paired tail over
mode indices k ≥ K. The exact next result is

    R_K = sqrt(π)[7/(75 K^5) − 7/(30 K^6) + 239/(1050 K^7)]
          + o(K^(-7)).

No finite-K replacement or numerical error tolerance is inferred
from this asymptotic. The separate exact finite even upper and its
verified archive splice remain the finite bounds.

## Valid expansion under the global physical integral

Use the exact phase-recentered root at u from the next-term proof.
Set ε=1/K, X,Y the two tangent vectors, A=|X|, B=|Y|, D=|X−Y|,
L=A+B+D, T=2a+L, with w=exp(−εa). The exact phase is
exp[−(1+ε/2)(2a+L_ε)], with L_ε=A+B+K h_xy. The Euclidean ratio is
Q_0=sqrt[a(a+B)]/(a+L/2). Write η=|X∧Y|²/(6D). Hyperbolic law of
cosines through degree four gives pointwise, off D=0,

    K h_xy = D + ε²η + O(ε^4).

Indeed the difference between the ε^4 coefficient in cosh(h_xy)
and that in cosh(εD) is A²B²(1−cos²(angle(X,Y)))/6, so division
by D gives η. The collinear and coincident sets cause no integration
problem: the preceding uniform proof bounds the normal distortion by
D ε² max(A,B)² exp[ε max(A,B)]/6 without dividing by D.

After factoring the collision density and exp(−T) Q_0, the order
ε² channel consists of:

    exponent and ratio: T²/8 − η(1+1/T);
    area Jacobians: (A²+B²)/6;
    angular sinhc: [a²+(a+B)²−2(a+L/2)²]/12;
    site logs and exponent: [H_x(X,X)+H_y(Y,Y)+G²]/2 − TG/2.

Here H_x,H_y and the linear G are the local Hessians and directional
first derivative of the exact transferred Poisson factors with
site exponent rows (3/2,1/2,1) and (3/2,1,1).
All expansions are of the exact paired expression, including the
unchanged physical exterior 128sqrt(π). The prior exact next-term
proof already bounds the full remainder after the linear term by
ε² times an integrable fixed majorant in a,X,Y,u; thus dominated
convergence applies to the second quotient. We need not infer
uniform pointwise fourth derivatives at D=0 or at any ideal anchor.
The odd TG term integrates to zero at fixed u by simultaneous
normal inversion. This gives a genuine integrated order-ε²
coefficient with little-o next error; no finite numerical error
constant is asserted.

## Independently exact collision-site gradient moments

Let expectation over u refer to positive density W_x W_y W_u
divided by its exact mass 7/(960π²). For three equatorial anchors
of our hemisphere convention the correlations of the Poisson
log gradients are

    grad(log P_i)·grad(log P_j) = 1−4(1−anchor_i·anchor_j)P_i P_j.

This follows by projecting their two associated null vectors
onto the hyperboloid tangent plane (or differentiating the
hemisphere Poisson representation). Their ideal anchor cosines
are −1 for (0,3), and zero for the two pairs with 5.

The relevant independently elementary collision moments are
E[P0 P3]=9/49 and E[P0 P5]=E[P3 P5]=9/28. To see this without
a gamma identity, the original signed Fermi collision density
is proportional, after paired θ reflection, to
 c³{cos⁴ψ(1+3v²)+c²cos²ψ sin²ψ}, c=cosθ, v=sinθ.
For P0P3 multiply by c²/4. For P0P5, average e^(−s) across
the ψ reflection to cosh(s), then rationalize one extra
(cosh(s)−v)^(-1); the paired density is proportional to
 one-quarter times c³ times
 [(1+6v²+v⁴)cos⁶ψ + 2c²(1+3v²)cos⁴ψ sin²ψ + c⁴cos²ψ sin⁴ψ].
Beta moments of cosine powers and the exact common mass then give
those two rational ratios. The runnable checker independently
evaluates the rational ratios and their gradient contractions.
Thus, averaging only over the collision root u, the gradient
moments for the transferred exponent rows are

    E|g_x|²=81/49, E|g_y|²=277/196, E(g_x·g_y)=69/49.

Under a simultaneous planar rotation and reflection of (X,Y),
the Euclidean kernel and measure are invariant. The average G²
therefore equals (A²|g_x|²+B²|g_y|²)/2+(X·Y)(g_x·g_y), after
the orientation-odd wedge term cancels. The Hessians are also
orientation-averaged and use Δ log P=−1; this follows from
Hess log P = −[g−d log P⊗d log P].
Consequently the site and area terms combine to

    −(25/147) A²
      + (1/6−7/8+277/784) B²
      + (69/98)(X·Y),

after collision-root averaging.

## Euclidean ellipse reduction to the rational polynomial channels

With fixed Y of length B, use the ellipse parameter U=A+D≥B.
At eccentric angle φ the foci give A=(U+B cosφ)/2 and
D=(U−B cosφ)/2. The positive area weight for X is
AD dU dφ/sqrt(U²−B²); its angular integral is the derivative
of the ellipse area, π(2U²−B²)/(4sqrt(U²−B²)).
Angle averaging under this weight gives

    E[X·Y] = B²/2,
    E[A²] = (8U⁴−3B⁴)/[16(2U²−B²)],
    E[η] = B² U (U²−B²)/[12(2U²−B²)].

For example the last follows from |X∧Y|² equal to
B²(U²−B²) sin²φ/4: the D in the curvature denominator
cancels the D in the area weight, leaving a single elementary
angular integral. Thus the combined B² site/area coefficient
after this angular averaging is −1/336.

Now use L=U+B, ρ=B/L, β=2a/L. The base Euclidean integral
has radial weight L^4 exp(−(1+β)L). For polynomial corrections
this gives exact ratios: L² contributes 30/(1+β)^2, and L³ gives
210/(1+β)^3. Consequently the curvature terms −η−η/T
together give −240 E(ρ)/(1+β)^3, where
E(ρ)=ρ²(1−ρ)(1−2ρ)/[12(2(1−ρ)²−ρ²)].
The term T²/8 gives 15/4 times the base. The angular sinhc channel
is L²[−β(1−ρ)/12+ρ²/12−1/24].

Put t=β/(1+β), q=sqrt(1−2ρ) and let P(q)=(1−q²)(1+6q²+q⁴).
As for the leading coefficient, the common factor in each compact
channel is sqrt[t(1−q²(1−t))] dq dt and its total physical
constant is (7/10)sqrt(π). Explicit polynomial factors of the five
channels, in order, are:

  1. (15/4) P (1−t)^3.
  2. −(25/147)·30 P·A_bar(ρ)(1−t)^5,
     A_bar(ρ)=[8(1−ρ)^4−3ρ^4]/[16(2(1−ρ)^2−ρ²)].
  3. 30 P [(9/112)ρ²−1/24](1−t)^5.
  4. −(5/2) P (1−ρ)t(1−t)^4.
  5. −240 P E(ρ)(1−t)^6.

Here P=8ρ[2(1−ρ)²−ρ²], so both rational-looking A_bar
and E multiply to polynomials in q². All monomials are
q^(2j)t^a(1−t)^b with j≤b. Consequently the exact leading-term
Fourier method applies without any new integral classes:
r=sqrt(1−t), z=q r yields the same triangle with the factor
2 r^(2b−2j)z^(2j)(1−r²)^a, so expand (1−r²)^a finitely
before integrating sine/cosine polynomials.

The exact table of resulting rational and π² coefficients is

    (1/2, 0),
    (−20/441, 0),
    (−41/1470, −65/16384),
    (−8/105, +65/16384),
    (−8/315, 0).

Their sum is (239/735,0); multiplying by (7/10)sqrt(π)
gives the claimed physical K^(-7) coefficient 239sqrt(π)/1050.
The π² pieces cancel by exact arithmetic, not numerical recognition.

Standard-library Fraction replay:
 python3 ht_mixed_K5_higher_modes_exact_second_correction_20261221.py
SHA 78c8af4ab797da9ab29acbef8bebb1b276485bd5070d228852f38c4cc41d70e1.
It pins the elementary leading Fourier fixture, independently verifies
the Fermi gradient moments and all five finite compact channels, and
checks the final rational identity. No full contraction, signed
unpaired positivity or arithmetic statement about P+Q is claimed.

A separate independent rational execution reproduced the exact collision-site moments, all five signed compact Fourier channels and their cancellation of the pi-squared terms. The matched finite-K8 bound is unchanged.
