# A genuine all-even moving-ratio w-box obstruction

Use the actual strict signed single-return graph family at ξ0=1000 and g0=1, with m=2r for each integer r≥1. Let K_r(w) be its physical signed kernel with all original path and return widths and all three old x,y,z widths already integrated on their full positive axes. Coordinate w is the normalized old width used in the published contour theorem. Both the finite certificate and the physical proof use this same signed kernel; no new insertions are involved.

**Claim.** There exists a single positive λ_0, independent of r, such that for every 0<λ<λ_0 and every r≥1 the actual restricted-width amplitude
    B_(r,λ)(w)=∫_(λw)^w K_r(t) dt, w>0,
is not Liouvillian as a function of the moving scale w. This integrates the fourth old width over a bounded but nontrivial genuine positive interval; it does not classify a fixed numerical interval or the all-axis endpoint.

## A disk for the physical kernel

In the same normalized old geometry put A_fix for the residual positive Gaussian precision after omitting all five varied columns x,y,z,w,e. The checked cycle matrix gives
    det A_fix=6041079043003000,
    c_*=1000 C_w^T A_fix^(−1) C_w=7051106067009000/6041079043003.
The factor 1000 is the exact normalized old weight on the w column. A standalone exact SymPy check is provided next to this note. Let δ=(2c_*)^(−1)=6041079043003/14102212134018000.

At w=0, for nonnegative real x,y,z and b (the effective return width), A_b(0)≥A_fix. Consequently supposing |w|<δ,
    |1+1000 w C_w^T A_b(0)^(−1) C_w|>1/2,
and the same bound holds for the return deletion A_0. The Sherman–Morrison formula controls the whole complex disk; its correction to any old contraction is a product of two old contractions with C_w times a bounded scalar. Regard C_w as a held column at w=0. The independent active columns x,y,z,e still obey the old own-slot and two-distinct-slot bounds. Thus the correction preserves every factor (1+x_i)^−1 already used in the absolute bound: if two varied columns are present, the two separate contractions with C_w supply the two separate factors. The determinant and return ratio a/D are controlled by the two rank-one multipliers, and the nonnegative b powers obtained from Wick matching are actual algebraic factors, unaffected by the complex continuation. The remaining source moments involve compact v and the same finite signed stack.

Combine these with the published unrestricted-width bound for each count:
    [1_(b≤1)+b^(−r−5/2)1_(b>1)] ∏_(i=x,y,z)(1+x_i)^(−5/2).
On any closed subdisk of |w|<δ this is a common integrable majorant in b,x,y,z, with a finite constant allowed to depend on r. The analytic determinant branch is anchored at w=0 and extends over the disk because its factor stays in the open right half-plane. Parameter integration therefore yields a holomorphic, single-valued continuation of the actual K_r(w) on |w|<δ. Compact v and all exact earlier positive Beta/Dirichlet transformations do not affect the argument. Nothing at w=∞ is used.

## Isolating one end of the moving interval

Choose once the finite collection of piecewise-smooth based w paths from the actual old contour theorem, including the two endpoint-flip paths whose difference extracts a nonzero compact cycle. The same paths work for all r by the eight-reference-count finite interpolation transfer. Let R≥1 be any finite upper bound for the modulus of w along their images, with enough clearance for the local detours. Take λ_0=min(1,δ/R). Then the exact w-box difference satisfies
    B_(r,λ)'(w)=K_r(w)−λ K_r(λw).
Every scaled path λγ remains in the above holomorphy disk. Thus all monodromy differences around these paths annihilate the second summand, since it is the same single-valued branch. Applied to the first summand they give the same algebraic remainder plus a nonzero scalar multiple of the compact elliptic period as for the unrestricted moving-w kernel. Use the same unpowered final endpoint flips; an arbitrary replacement by loop powers is not justified.

The compact class is nonzero for all r by the variable-r certificate, and the old nonconstant elliptic modulus gives the compact rank-two irreducible non-Liouvillian period module of the established theorem. Hence B_(r,λ)' is not Liouvillian, since Liouvillian germs are closed under analytic continuation, finite linear combinations and subtraction of an algebraic remainder. The derivative of a Liouvillian germ is Liouvillian, which proves the claim for B_(r,λ). The finite moving interval and arguments remain real positive on the physical initial sheet. No equality to a regulator-removed fixed endpoint or arithmetic assertion for that endpoint follows.

### Explicit sufficient ratio

One may take \(0<\lambda<\delta/2=6041079043003/28204424268036000\). Only the *first* based monodromy difference is needed to annihilate the entire second summand. The first physical root is \(w_d=-24089084023001/28115122040003000\), between −1 and 0. Start at w=1, use the upper half-plane stem through 1+i/4 and \(w_d+i/4\), and approach \(w_d+i\epsilon\) with small \(0<\epsilon<1/4\). Take the certified small local circle and reverse the stem. This whole loop lies in |w|<2, and agrees with the actual physical upper approach with its local detours. Hence its λ-scaled image is contained in the holomorphy disk. After the first difference the entire scaled branch is identically absent as an analytic germ; the later isolating loops act only on the original output and need not satisfy the same radius restriction.

## Dependencies and replay

Use the [exact full-axis original width beta elimination](unrestricted_original_widths_exact_beta_elimination.md), the [common physical contour and endpoint exchanges](unrestricted_eight_widths_physical_moving_cutoff_obstruction.md), and the [all-integer normalized compact class certificate](variable_r_compact_arithmetic_certificate_proof.md). The exact determinant, rank-one constant and safe disk radius were independently replayed from the pinned cycle matrix. Run variable_r_moving_ratio_wbox_disk_check.py for the exact residual matrix and safe disk radius. The explicit sufficient interval above is deliberately conservative; the maximal ratio range is not classified.