# Explicit order-six cut operator for the single-z-source algebraic sector

The complete fixed finite source splits into the two outer source sectors 1 and e^{βκ}. This note gives an actual exact scalar operator construction **only for the first (algebraic) sector**, not an annihilator of their sum or of the complete fixed-source definite amplitude. The exponential sector is not evaluated by this operator. Pin d=(1,2,3), one active z-arm source; the constant −1/β of the algebraic sector is suppressed.

## Direct rational-h operator without parity descent

Use the [displaced-cut genus-two model](MIXED_FOUR_TERMINAL_DISPLACED_ORDER_SIX.md) Y²=D(y)P(y), D(y)=y²−h, P(y)=∏(y−d_i), whose standard de Rham basis is y^j dy/Y for j=0,1,2,3. For a numerator N with denominator D^m, reduce its order m branch pole by subtracting the exact differential d(VY/D^m). Its numerator over D^m is
(V'D+(1/2−m) V D')P + V D P'/2.
Choose V≡N[(1/2−m)PD']^−1 mod D. This is a simple two-dimensional modular calculation in y. The new numerator is divisible by D. At m=0 reduce polynomial degree>3 by d(A Y). The same reducer gives the h connection because ∂_h (y^jdy/Y)=y^j dy/(2DY).

For the weighted algebraic jump, combine the Cauchy derivatives and the relative density before reducing poles. With \(L=h-M^2\), \(L_0=h-B\), the rational factor is proportional to \(M[L_0(5h-L)/L^3-2h/L^2-h/(3LL_0)]\); the possible extra pole at M=0 is absent in this summed expression. Put Δh=∏(h−d_i²), e_j elementary symmetric functions, D_i=y_i²−h and
T=(h+e2)(y1 y2+h)−(e1 h+e3)(y1+y2),
U=(e1 h+e3)(y1 y2+h)−(h²+h e2)(y1+y2).
The projective-to-affine relations are M=U/T, L=Δh D_1D_2/T², L0=Δh/T. The ratio to the already normalized scalar C multiplier is exactly
U[5h T²/(Δh² D_1D_2)−1/Δh−2h T/Δh²−h D_1D_2/(3Δh²)].
Thus multiply the scalar C period kernel by this rational symmetric expression. Each resulting term is a separable wedge of the forms (y−d1)(y−d2)y^j dy/(D^mY) with m=1,2 or 3; reduce these by the two-by-two branch calculation above. The scalar C scale in this model is −(h−d1²)(h−d2²)(h−d3²)^2/Δ12 with Δ12=∏_{j≠1}(d1−d_j)∏_{j≠2}(d2−d_j), in the transported complex-sheet convention. Changing to positive roots on both real integration intervals contributes the common compensating sign as noted earlier. The exact row at h=16 in coordinate pairs (01,02,03,12,13,23) is
(1579/5760, −77/240, 173/1920, 659/2880, −51/640, 1/64).
Independent positive simplex quadrature of the original combined form gives 0.010573463566141751; the wedge with both real positive square roots gives −0.01057346356614361, exactly the expected opposite sign of those two conventions.

Let S=∧²G be the rational 6×6 system built from the four-by-four h connection. Covariantly differentiate the actual row R by ∇R=R′+R S. Exact cyclic elimination among R,…,∇⁶R gives L=Σ_{j=0}^6 N_j(h) D_h^j. Rank at h=16 is exactly six and the generated dependence is verified over the rational function field, so this is a concrete cut operator algorithm, not a fitted ode. The denominator-cleared coefficient degrees are [21,23,24,25,26,27,28]. The leading factor is 256 h³(h−1)²(h−4)²(h−9)² times a degree-19 polynomial (printed by the replay). In the old X chart the exact row at the same fibre is (11/3840,−821/20160,−25/256,−42509/241920,−157/384,−105/256); its primitive projection is nonzero (last two entries rule out polarization-only) and its exact Tate contraction is −11/32. Thus this cut detects both primitive and polarization components of the fixed-base Sp4 system, and the order six is sharp generically for this algebraic cut itself. This does not determine the order of the algebraic uncut contribution separately; in particular the N0 degree differs from the earlier displaced leading-source example and its infinity forcing cannot simply be copied.

## Exact constructive replay

[Exact rational operator replay](mixed_single_z_algebraic_operator.py).
The code prints the polynomial coefficients through the rational dependence (the list N), or add `print(N)` to materialize every coefficient. No symbolic square-root parameter or parity descent is required in this direct h model.
