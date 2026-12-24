# Sharp tail control and a coarea formula for the first Gaussian width correction

**Physical parity correction.** In the even-block attached graph, the direct exterior chord `r0` is **D**, not N; both exterior ear legs are N. This supplies the shared-vertex switch sign and multiplies the two surviving singleton faces by the same sign. The magnitudes and the oriented Gram/tomography formulas are unchanged. The local detached one-block coarea calculations themselves do not use an exterior label.

Use the actual signed normalized detached named K4 block of [the even Gaussian tomography theorem](EVEN_GAUSSIAN_WIDTH_GRAM_TOMOGRAPHY.md). For a vector b_i≥0 of inverse profile widths, let U_b=(Σ b_i²(x_i/x0)^2)^(1/2) on the positive articulation projective half-space, and let μ be the undifferentiated finite signed projective measure including the half-space conversion 2. Define B_b(a)=∫exp(−a²U_b²)dμ, a≥0, so B_b(0)=K_ref. Then the tail of the total variation is O_b(1/R), and the following finite signed limits exist:
\[
 T(b)=\lim_{R\to\infty}R \mu(U_b>R),\qquad
 B_b(a)=K_\mathrm{ref}-\sqrt\pi\,T(b)a+o(a).
\]
The exact coefficient T(b) is the chartwise coarea integral below. No general sign or nonvanishing of this signed coefficient is claimed. The uniform bound O(a max b_i) holds with a constant depending only on the graph/source, and the remainder is uniform when b ranges in a fixed compact set (including zero widths in b-coordinates). 'Sharp' here means the chart argument incurs no logarithmic loss and gives a limit; it does not assert sharpness of exponent for a physical signed sum with possible cancellation.

## Why only one time ratio can be lost

Order the six times in a homogeneous greedy chart and set the first time to 1; put r_j=sqrt(t_j/t_(j+1)), 1≤j≤5. Choose earliest independent signed real rows in the order, with last pivot position p_max. Then X=G_B^(-1) diag(sqrt(t_p))y. Let p_* be the latest pivot with nonzero coefficient in the row for x0. An incidence row span contains that coordinate exactly when the spatial connected component containing 0 is unbalanced: balanced signed components have a signed constant null vector nonzero at every one of their sites; unbalanced connected components have full row rank on their sites. If p_*<p_max, then immediately after p_* the component containing 0 is unbalanced but not all of K4. Its size is exactly three, since an unbalanced simple cycle requires at least three vertices. The remaining fourth site is isolated, so the ordered prefix consists precisely of all three triangle edges, and every possible next edge connects the fourth site. Thus p_*=3 and p_max=4. Otherwise p_*=p_max.

The row for x0 has norm at least a fixed positive constant times sqrt(t_p*), and the entire X matrix is bounded by a constant times sqrt(t_pmax). These constants are uniform over the finite bases. If z is the unit projection of y on the x0 row, then U_b≤C max b_i·||y||/(|z|ℛ), where ℛ=1 in regular charts and ℛ=r3 in exceptional charts. There are no other ratio losses.

## Why the exceptional wedge vanishes at r3=0

The normalized projective integrand in (r,y) is a smooth bounded-in-r polynomial-in-y from the real and hol row determinant, times the pivot-dominated Gaussian, by the homogeneous greedy form. For an exceptional chart, all three low triangle edges are the real pivot rows, so they contribute only dy on the chart. At r3=0 the three remaining real rows depend only on the fourth real pivot and r4,r5, since each coefficient of an older pivot contains r3. Consequently those rows have no dr1 or dr2 components there.

Use an ordinary cycle basis with the low triangle cycle first and the two independent quotient cycles last. At fixed positive other ratios, scale times to t4=1. The low times are r3² times their finite ordered ratios. In the cycle time Gram system, the low-low and low-high blocks and the low source right side are O(r3²), high-high tends to the positive quotient Gram, and the high right side tends to the quotient source vector. Eliminate the low row after division by r3²: the two high hol coordinates have limits independent of r1,r2. Equivalently their rows kill both dr1 and dr2 at r3=0. Smoothness through all closed corners follows from bounded derivatives of the greedy normalized Gram formula, and extends this conclusion from positive other ratios to the closed cube. Only the single low hol row can still see dr1 or dr2, so their two-dimensional wedge slot cannot be filled; the top coefficient vanishes identically on the face. Smoothness and the finite degree in y give an envelope C r3 (1+||y||)^2 exp(−||y||²) for the absolute density. In regular charts the same envelope holds with factor 1. Multiplication by the half-space indicator sign(x0)>0 does not change this bound; the density itself is taken from the smooth side before imposing the indicator. In particular the exceptional small ratio loss in the ratio observable is exactly paid by the vanishing of the actual full oriented wedge.

## Uniform tail and coarea limit

The radial Gaussian envelope times its degree-two polynomial has angularly uniform direction in R^4. The unit projection of its direction has density bounded by 2/π. At fixed r this yields the absolute tail bound ≤C ℛ min(1,C max b_i/(Rℛ)). Integrating on the ratio cube gives ≤C' max b_i/R. It controls the total variation of the pushed-forward measure, not just its signed mass.

Write the positive half-space measure of one chart as Φ(r,z,Y) dr dz dY, where z>0 is the normalized x0 row coordinate and Y∈R³ is orthogonal to it. The orthogonal frames can be chosen separately for each r; the Jacobian of this conditional real change is one. All orientation signs and the half-space conversion are included in Φ. For fixed r set
\[
 N_b(r,Y)=\frac{(\sum_i b_i^2[X_i(r,Y)]^2)^{1/2}}{\|\text{row}_{x0}(r)\|}.
\]
Then
\[
 T(b)=\sum_{\rm charts}\int_{(0,1)^5}\int_{\mathbb R^3} \Phi(r,0,Y)N_b(r,Y)\,dY\,dr.
\]
At fixed r, use z=u/R on the event U_b>R; its indicator tends to 1_{0<u<N_b(r,Y)}. This is because the numerator depends linearly on (Y,z) before taking its norm, and the normalized x0 denominator is z. For sufficiently large R at fixed r, the event implies u≤2N_b(r,Y), by the norm triangle inequality absorbing the coefficient multiplying u/R. This gives an integrable conditional Gaussian bound in Y and u; possible N_b=0 or the equality u=N_b has no effect. The uniform fixed-r estimate from the preceding paragraph supplies an integrable constant for the outer ratio limit. Compact-b uniformity follows by the same conditional argument (the numerator has uniform Lipschitz bounds, and the symmetric difference of two threshold intervals is bounded by their length change), followed by domination. The signed layer-cake identity
\[
 K_\mathrm{ref}-B_b(a)=\int_0^\infty 2a^2 R e^{-a^2R^2}\,\mu(U_b>R)\,dR
\]
then gives the claimed coefficient using u=aR and dominated convergence, since ∫_0^∞2e^(−u²)du=√π. The expression is not resolved to an elementary signed constant and can cancel across channels.

## Consequence for a measured rank-seven amplitude

With the two nonshared inverse-width vectors b,c and the usual tents g=tent_A, f0=tent_δ, the oriented Gram response at fixed positive finite widths has the two-term expansion as δ↓0
\[
 \mathcal K_\delta(b,c)
 = \frac{K_\mathrm{ref}^2}{4A}\delta
 -\frac{K_\mathrm{ref}\sqrt\pi[T(b)+T(c)]+K_\mathrm{ref}^2/A}{12A}\delta^2
 +o(\delta^2).
\]
This follows by multiplying the two block expansions before the tent integral; its first two moments are δ/2, δ²/6. The exact leading coefficient is δ/(144A) for the named block. The width-shape coefficient is reduced to the real codimension-one coarea period above. At b=c=0 it agrees with the finite tent benchmark, including the quadratic term.

The [independent replay](check_k4_gaussian_width_coarea_tail.py) checks 5,040 exact signed orders, the 432 exceptional one-ratio cases, and the limiting holomorphic block. It does not determine the sign of the final sum of coarea periods.
