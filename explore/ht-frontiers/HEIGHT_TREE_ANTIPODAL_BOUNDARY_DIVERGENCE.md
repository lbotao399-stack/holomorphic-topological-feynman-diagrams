# Antipodal boundary-origin height cut: divergent physical even-terminal branch

Consider the actual N-terminal signed height tree of [the general height-tree formula](HEIGHT_TREE_TERMINAL_PARITY_AND_TOP_FORMS.md). The unmoved distinct circle pins include one antipodal pair and all other unmoved pins are strictly on the same open semicircle between them. Thus q*=1 and the origin lies on the hull boundary, not in the analytic interior-density regime. Rotate the antipodal endpoints to ±i. Write x_i for the inactive shares, c_i=Re z_i>0, and y=Im Z; then T=1−q=y²+(Σ c_i x_i)² exactly. Let h_d∈{0,1,2} count which antipodal endpoints are direct attachments; let A=Σ_inactive α_i with α=3/2 on direct shares and 1/2 on subdivided shares. Then
β=(1+A)/2=(N+3−2h_d)/4.
The inactive coordinates and y all scale as √T, and the active share weight is positive analytic at the midpoint. The radial W-density obeys
f(T)=B T^(β−1)(1+O(√T)),
B=2^(−α_+−α_−) Beta(A/2,1/2) ∏_{i inactive}[Γ(α_i)c_i^−α_i]/Γ(A)>0.
Indeed put r=Σ c_i x_i and integrate its fixed angular Dirichlet variables. The Jacobian from one active share to y is 1/2, and the two active powers at their midpoint multiply by 2^(2−α_+−α_−). Then substitute v=r² and w=y²; v contributes half its radial coefficient and the two y signs give exactly w^−1/2dw. Beta convolution gives the displayed constant. Because active factors are analytic in the inactive coordinates and y near this point, the remaining radial factor is analytic in √T (termwise using compact angular intervals). This also permits differentiated incomplete-beta expansions when needed.

## General even N=2k

Set ε=1+σ, d=1+σ q=ε+(1−ε)T. Use the exact atanh extractor of [the exact even extractor](HEIGHT_TREE_ALL_EVEN_INTERIOR_CANCELLATION.md) with p=k−1−j. In both numerator terms set d=0 in the analytic multiplier; the two Wick coefficients add to c_j=(2k−1)!/[4^j j!(2p+1)!], and the Z extractor at d=0 yields (−1)^(k−1)Γ(k+p+1/2)/[Γ(k)Γ(p+3/2)]. Combining its sign with (−1)^j and canceling Γ(p+3/2) shows that the leading fixed-p contribution is
c_j (−1)^p Γ(k+p+1/2)/Γ(k) × ε^p d^−(k+p+1/2).
For each p, rescale T by ε/(1−ε). Because β<k+1/2, the leading integrable scaling contributes
B c_j (−1)^p Γ(β)Γ(k+p+1/2−β)/Γ(k) × ε^(β−k−1/2).
Everything away from T=0 is bounded and analytic; the radial and multiplier errors are o of this scaling by dominated convergence. Summing p using c_j=c_(k−1)(−1)^p (1−k)_p/[(3/2)_p p!] yields the actual signed leading coefficient
M_e = B c_(k−1) Γ(β)Γ(k+1/2−β)/Γ(k) × (β+1−k)_(k−1)/(3/2)_(k−1).
This is the terminating Chu–Vandermonde sum; unlike analytic interior β=1, it never vanishes for these boundary-origin shapes because β has odd numerator over four, hence is not an integer. Restoring the physical factor ±ℓ√(1−ℓ)=±(−σ)√ε gives a nonzero leading physical exponent β−k, always negative and noninteger (for k≥2), with the fixed angular orientation and nonzero direct chord understood. Thus there is a true divergent physical algebraic branch. The leading coefficient may have either sign. Since all radial exponents increase by half-integers and β is a strict quarter-integer, this local chart has no logarithmic resonance with the half-integral denominator kernels. The result does not apply if the origin is interior despite some antipodal pairs, since the maximizing fiber then need not be a single edge midpoint.

## Explicit N4 verification, independent kernel formula

Take x=i,y=−i as the two direct pins, r=1 as the remaining unmoved subdivided pin. At the varying height pin keep the original holomorphic position zero. Then r_share=t_r, y_coord=t_x−t_y and q=1−r_share²−y_coord². In dr_share dy_coord coordinates the weight is (1/4) r_share^−1/2√[(1−r_share)^2−y_coord²], giving B=Beta(1/2,1/4)/8 and β=3/4. The exact N4 multiplier in the normalization of [the four-terminal spectral calculation](physical_height_tree_so7/README.md) (which strips Γ(3/2)/2 compared with the common gamma normalization) is
(9d−15ε+9εd−d²)/(2d^(7/2)).
The first two terms give the same leading exponent ε^(β−5/2). Their scalar coefficient is
(B/2)[9 Beta(β,5/2−β)−15 Beta(β,7/2−β)]
=3(β−1)B Beta(β,5/2−β).
For β=3/4 this is strictly negative, with normalized exponent −7/4 and actual physical exponent −5/4. With one direct and one subdivided pin antipodal and the remaining direct pin at 1, β=5/4: the same exact formula gives a positive leading coefficient and actual physical exponent −3/4. Both are genuine signed channels with distinct direct holomorphic positions.

## Leading diagnostic for odd N=2k+1

Before exterior ε^p∂_σ^p, the odd Wick term's top singular exponent is β−k−1/2 with coefficient (common square-root phase) B c_j Beta(β,k+1/2−β). This follows by endpoint rescaling with the two numerator polynomials combining to c_j at σq=−1. Exterior derivatives multiply by (β−k−1/2)_(p,falling); the half-power radial expansion justifies the differentiated asymptotics and lower terms are subleading (including subordinate logs when resonant). Thus the leading coefficient of √σ C is
B c_k Beta(β,k+1/2−β) × (β−k)_k/(1/2)_k.
For half-integral β this is nonzero and gives an integer leading pole divergence, which the odd physical ℓ factor cannot remove. For example N5 with one direct and one subdivided antipodal pin has β=3/2 and a genuine leading ε^−1 pole. For integral β in the allowed range this highest row cancels, so no next-order conclusion follows from the formula. Nor is absence of subordinate logarithms asserted in the pole case. These boundary formulas make no rank claim.
