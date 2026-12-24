# A finite pole-count bound for one sign change on a fixed annulus

Scope: signed exterior weights for the corrected rank-five Gaussian average, with one transition from an inner negative support to an outer positive support, both in one fixed compact annulus [a,b], 0<a<b<∞. Multiplying W by −1 leaves the ratio and poles unchanged, so the reversed orientation is covered. Supports may approach each other arbitrarily closely and shapes are arbitrary finite measures (the statement applies in particular to smooth densities). Unless the signed measure is identically zero, the number of genuine poles of the average DD/NN is bounded by a finite constant depending only on b/a and the fixed kernel, not on the weight shapes, relative masses, or the gap. The proof does not give an annulus-independent count and does not assert the optimal number is two.

## Tails and a nonsingular normalization

Write z=L^(−2), K(x,z)=G_N(z x²)=N(x sqrt(z)) for x>0. Let W=m_+ μ_+−m_− μ_− with probability measures on ordered outer/inner supports. If m_+≤m_− there is no cancellation, since K strictly decreases with x on positive z. Thus suppose m_+>m_− and write h=∫(x_+−x_−)dμ_+(x_+)dμ_−(x_−)>0. Averaging the fundamental theorem of calculus along the pair intervals and dividing by h defines the probability η on [a,b]:
  ∫f(x)dη(x)= h^(−1) ∫ [∫_(x_−)^(x_+) f(x)dx] dμ_+(x_+)dμ_−(x_−).
The NN transform divided by m_−h is
  J(z)=λ∫K(x,z)dμ_+(x)+∫∂_x K(x,z)dη(x),
  λ=(m_+−m_−)/(m_−h)>0.
This avoids a small-denominator degeneration if both signed supports coalesce. The only h=0 case for ordered probability supports is a common single point; the original signed measure then has no sign-changing cancellation unless it is zero, excluded.

The previous exact endpoint derivatives give an R_b>0 on which E(R)=−RN′(R)/N(R) is strictly increasing for 0<R≤R_b, and R_n>R_b on which E is strictly decreasing for R≥R_n. Hence on 0<z≤z_b=(R_b/b)^2 and on z≥z_n=(R_n/a)^2 there is at most one NN zero respectively: the outer/inner NN quotient is strictly monotone on each such interval. Indeed its derivative with respect to log L is the difference of the two NN-weighted averages of E(x/L); since all outer points lie above all inner points, and E is strictly monotone on the relevant range, this difference has strict sign. It remains to bound zeros on fixed z∈[z_b,z_n].

## Uniform Jensen bound on intermediate widths

If J has a zero in [z_b,z_n], λ lies in a fixed compact positive interval [λ_min,λ_max]. An explicit choice is
  λ_min= min_(x,z) (−K_x) / max_(x,z) K,
  λ_max= max_(x,z) (−K_x) / min_(x,z) K,
where both extrema range over [a,b]×[z_b,z_n]. All denominators and the minimum slope are strictly positive by compactness and the strictly positive Laplace density. Indeed −K_x=2zx∫ v H_N(v)e^(−zx²v)dv. If there is no zero in the compact interval, skip the argument (the two tails alone suffice).

The functions K and K_x extend holomorphically to Re z>0 using the same integral, uniformly bounded on compact subsets for x∈[a,b]. On broad positive z→0, K→N(0) and K_x→0 uniformly in x, by the exact broad expansion or positive-Laplace dominated convergence for z v e^(−zx²v). Pick z_*>0 small enough so K(x,z_*)≥N(0)/2 and |K_x(x,z_*)|≤λ_min N(0)/4 for all x in the common annulus. Then all such normalized J obey J(z_*)≥m_*:=λ_min N(0)/4>0.

Map Re z>0 to the unit disk by w=(z−z_*)/(z+z_*). Let r_0∈(0,1) be any fixed number containing the image of [z_b,z_n] in |w|≤r_0, and prepare r_1=(1+r_0)/2. On |w|≤r_1 we have the uniform bound
  M_* = λ_max sup_(x,w) |K(x,z(w))| + sup_(x,w)|K_x(x,z(w))|.
These suprema are finite on the fixed compact region. Jensen's inequality about w=0 gives at most log(M_*/m_*)/log(r_1/r_0) zeros, with multiplicities, in |w|≤r_0 (one can take a limit from within if a zero lies on the r_1 circle). Adding the two tail bounds gives a finite explicit envelope in terms of fixed kernel extrema and the annulus. Scaling x and L together reduces the dependence to b/a. Every pole of DD/NN requires such an NN zero, so the same bound holds for genuine poles. In fact each existing NN zero here has a nonzero DD numerator: at equal weighted NN masses, pointwise Gaussian D/N strictly decreases with x/L, so the positive outer DD-weighted quotient is below the inner one. This is the same strict cancellation test as in the exact two-pole example.

The result separates quantifiers: arbitrarily many cannot be forced while all supports stay in one prescribed annulus, even if gap shrinks. It does not rule out the count growing over a sequence with b/a→∞. No narrow-to-broad range restriction on the location of the poles themselves was imposed.

