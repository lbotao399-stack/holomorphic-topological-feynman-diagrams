# Independent tree-current audit and second exact resistance integration for the positive W6 projector

Scope: the positive determinant insertion on the spoke-split W6, with fixed balanced sources and mark/gauge 01. The previous rank-one reduction was M=(1/1716) ∫ s(t)^2 Q_d(t)^2/U_d(t)^2 d^(10)t on five-loop G_d=W6 minus spoke e=04. This note independently checks its split weighting by the tree-current mixture and integrates the deletion spoke resistance f=02 exactly as a one-logarithm rational moment. The leftover integral is nine-dimensional and positive; it is not numerically evaluated.

## Independent tree-current verification of the first reduction
For the augmented W6, partition spanning trees by whether they contain e. Let U₀ be the sum of complementary monomials of trees containing e, equivalently the contraction polynomial of W6/e. The trees omitting e each contribute a factor r=t_e and give U_d. Thus U(r)=U₀+r U_d. The repository tree-current formula is y(r)=Σ_T μ_T y^T/U(r), with μ_T the cotree monomial and y^T the unique source flow supported on T. Define θ=r U_d/(U₀+r U_d). For the transverse sources δ₄−δ₀, every tree containing e carries the entire unit dipole along e in reverse, and all other currents vanish. Every tree omitting e is a G_d tree. Therefore y_e^−=−(1−θ) and y_j^−=θ z_j for j≠e, with z the fixed G_d transverse response.

For plus sources, let s=y_e^+(0) be the oriented short-circuit current. The average of the containing-tree currents gives the r=0 shorted solution and hence on G_d restriction equals the G_d response to λ⁺−s B_e=λ⁺+s(δ₄−δ₀), where B_e is the oriented incidence at e=04. It is conservative on every G_d cycle; only the source injection shifts. If u is the unshifted G_d plus response, the total mixture thus gives y_e^+=(1−θ)s and y_j^+=u_j+(1−θ)s z_j for j≠e, independently of any Sherman–Morrison calculation.

In the bordered determinant, clear the transverse part of the e column using the constant border. Shear the plus rows by minus rows to remove the (1−θ)s z shift of the other plus columns (for θ>0 this is the scalar (1−θ)s/θ times each appropriate row, and the resulting identity holds at endpoints by continuity). This adds an upper block along c to the border, which is removed using the e column when nonzero; if s=0 both the claimed determinant and original vanish because the cleared e column is zero. Choose a cycle basis whose last column direction is e's unit vector and other cycles are deletion cycles, and expand the e column and border. Then R=±(1−θ) s θ^5 Q_d. Here Q_d is exactly the fixed-source G_d current-area cofactor (u,z), and not a derivative of an r-dependent source. With r=(U₀/U_d)θ/(1−θ), dr/U(r)^2=dθ/(U₀ U_d), the factor r yields
∫₀∞ r R²/U² dr = (s² Q_d²/U_d²)∫₀¹ θ^11(1−θ)dθ = s² Q_d²/(156 U_d²).
Including the p factor 1/11 gives 1/1716 as before. This rederives the cancellation of U₀ directly from trees and conditional currents.

## Second exact resistance contraction on G_d
Fix all remaining nongauge resistances except x=t_f for f=02. Both G_d and G_c=W6/e have f nonloop and nonbridge: in particular the path via rim 12 and marked spoke 01 bypasses f in both. Thus write
U_d(x)=A+Bx,  U₀(x)=C+Dx,
with A,B,C,D strictly positive polynomials in the fixed resistances. From the same tree-current formula applied to trees containing e in the augmented W6 at r=0, s(x)=(N₀+N₁x)/(C+Dx), with N₀,N₁ the exact signed cotree sums weighted by the tree short-spoke currents. Every cotree uses f at most once, giving the affine numerator. No series expansion in the outside parameters is assumed.

Set θ=Bx/(A+Bx), so dx/U_d(x)^2 = dθ/(AB). The fixed-source G_d cofactor has exact form
Q_d(x)=(1−θ) P₄(θ),   deg P₄≤4.
Proof by tree partition (again independent of differentiating the source): for either source coordinate, every current is affine in θ, interpolating its short-f solution (trees containing f) and deleted-f solution (trees avoiding f). In the f column the latter flow vanishes, so factor 1−θ out of this column. In the remaining columns, the difference of endpoint flows is a circulation with original f component minus its short-f value. Its two-coordinate dependence is proportional to the two-coordinate short-f current y_f(0): explicitly choose the same fixed circulation correction for unit current in f, using uniqueness of Kirchhoff with the fixed remaining resistances, or use Sherman–Morrison on the G_d cycle matrix at x=0. Thus column variations lie in a subspace of dimension ≤5 that contains the fixed f column after factoring; modulo that column rank ≤4, so the determinant polynomial degree is at most four after extraction. If the short current is zero in both components, the f column vanishes identically and P₄=0. Since f is not the gauge, this column is present. P₄ can be recovered by five exact cofactor evaluations in θ, no differentiation of moving source assignments.

Define the real scalars
u₀=N₀/C,   v₀=(A N₁/B−N₀)/C,   λ=AD/(BC)−1.
Then s(x)=(u₀+v₀θ)/(1+λθ). The denominator is positive on [0,1], as A,B,C,D>0. In fact λ≥0: U₀/U_d is the effective resistance R_e of the virtual 04 dipole in G_d (from the contraction/deletion energy or reciprocity), and dR_e/dx=z_f²≥0 by differentiating Thomson's minimum energy at fixed dipole sources. Equivalently the cycle cofactor argument gives U_d/U₀ the corresponding conductance. The recipe does not require strict λ>0.

Thus the exact f-integrated density, before the fixed overall 1/1716, is
[1/(AB)] ∫₀¹ [(1−θ)² P₄(θ)^2 (u₀+v₀θ)^2]/(1+λθ)^2 dθ.
This is positive pointwise in the remaining nine coordinates, including any case of vanishing P₄. Write the polynomial numerator as Σ_(j=0)^12 h_j θ^j. For λ≠0 the inner integral is the exact rational/log combination Σ h_j J_j(λ), where
J_j(λ)=λ^(−j−1) Σ_(i=0)^j binom(j,i)(−1)^(j−i) L_i(λ),
L_1=log(1+λ),   L_i=((1+λ)^(i−1)−1)/(i−1) for i≠1.
This is the substitution y=1+λθ. At λ=0 define the removable case directly by J_j(0)=1/(j+1); the positive integral representation makes the continuation through equality unambiguous. All coefficients are rational functions of the remaining resistances and fixed rational sources; there is at most a single real logarithm log(AD/(BC)) at each point. Tonelli applies to the original positive integrand, and both f endpoints are integrable in this compact representation since the denominator stays nonzero and the numerator has its (1−θ)² factor.

This is a second exact dimension reduction for the actual marked positive determinant projector, not a general rational-integral evaluation or a zeta statement. The remaining base integral is positive but not evaluated.
