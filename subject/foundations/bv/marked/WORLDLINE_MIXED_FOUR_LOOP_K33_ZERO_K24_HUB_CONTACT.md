# Four-loop H=T=1: K3,3 vanishes, while K2,4 plus its hub edge has a nonzero exact contact

Both graphs are simple with V=6, E=9, cycle rank L=4 and N=5, so eH+1=(H+1)N. The general mixed exterior theorem supplies an arbitrary-ratio holomorphic order-four point contact of the ordered exterior Leibniz sum, and permits finite symmetry projection at matched widths with invariant compact bump. Edge and graph weights external to that exterior expression are not included.

## K3,3 has zero exterior contact

Orient every edge from the first bipartition to the second, and choose any fixed order. A transposition of two vertices on either side permutes exactly three pairs of edges, hence changes the ordered primitive wedge by −1 since each primitive has degree one. The holomorphic tops transform by −1 as well: the permutation on relative vertex coordinates is the ordinary vertex permutation modulo its invariant diagonal and has determinant −1. Their product therefore contributes +1. The oriented real relative integration has determinant sign (−1)^3=−1, hence the contact functional alternates under both S₃ groups separately.

To see the resulting degree obstruction without making a choice of root vertex, lift a holomorphic test polynomial in relative coordinates to the translation-invariant polynomial in all six scalar holomorphic vertex coordinates, and average it with the sign character of both side permutations. Such an alternating polynomial is divisible by each of the three within-triplet differences on either side: it vanishes when any two coordinates in that triplet coincide, so the corresponding distinct linear factors divide it. The product of the two Vandermondes has degree six. No degree-four test has a nonzero sign projection, so the entire K3,3 exterior contact vanishes.

## Nonzero alternative and full tensor

The alternative graph is K2,4 with its two hubs joined by an additional edge; equivalently five disjoint arms of lengths (1,2,2,2,2), with the length-one arm the shared edge of two diamond subgraphs. Take hub y first and internal positions a,b,c,d next; the edges in order are y, a,y−a, b,y−b, c,y−c, d,y−d, all directed along the arms. In each real block use (Re z,Im z,u). The witness is F=z_a z_b z_c z_d.

For each two-edge arm, conditional integration with one z_s insertion and all its anti/top internal slots filled yields −k(r)v_top, r=|y|, v_top=u_y/2, k(r)=4π/r. The minus is the m=2 determinant wedge: i_(e₁)ω_s∧i_(e₂)ω_(y−s), projected to the internal top, has sign −. To verify k directly, the bare scalar is twice the real perpendicular second moment ∫ x_perp² |x|^−3|y−x|^−3 d³x = 2π/r, computed by beta/Feynman parameters. Equivalently in Schwinger variables s₁,s₂, the conditional complex covariance is s₁s₂/(s₁+s₂), and this leads to k=π^(3/2)Γ(1/2)/(Γ(3/2)²r)=4π/r. Terms proportional to the conditional mean in both slots give a zero determinant, so no longitudinal contribution has been omitted. The direct arm supplies i_vω_y, and the four minus signs multiply to plus. Thus the short arm residuals together are (4π/r)^4(u_y/2)^4.

For cutoff rigor, place a compact radial bump on the hub and independent large compact radial cuts on the four short internal positions. Use compact Ward first and then remove internal cuts. At fixed hub radius r, a weighted short-arm raw shell without complete internal projection is O(1): the maximal edge coefficient costs ρ^−2, the other edge coefficient integrates O(ρ) in R³, and the one insertion gives O(ρ). Each internally differentiated cutoff supplies O(1/R). With internal anti/top filled, the arm determinant replaces its maximal vector by v(y), improving the shell mass to O(r/ρ) and the full weighted arm integral to O(1); on the hub support, all remaining factors are dominated by the direct-edge r^−2, integrable in R³. These estimates are uniform in edge widths. The internally differentiated cutoff terms vanish, and the hub-derivative term can be evaluated masslessly by the same bounds. Bump independence from the general exterior theorem identifies this iterated calculation with the graph's contact under every fixed compact cutoff shape and arbitrary shrinking width ratios.

The Ward sign before putting Ω first is (−1)^(deg Ω+1)=+1, since deg Ω=5. Commuting d'χ across Ω gives −, and the nine negative primitive signs give −, canceling. The anti/top raw wedge sign is +: each short extraction contributes − and all four are even in total, and d'χ∧i_vω_y=d'χ(v)ω_y. Full-block real conversion has sign/phase (−2i)^5=−32i. Since d'χ(v)=rχ'(r)/2, ∫χ'(r)dr=−1 flips this phase to +i. The angular factor for u_y^4/r^4 is |S²|/5=4π/5. Thus the exact result in this orientation is
     
    i · 32 Γ(3/2)^9 (4π)^4 · (1/16) · (1/2) · (4π/5)
       = +2i π^(19/2)/5 .
     
Independent integer exterior and prefactor arithmetic are checked in k24_plus_hub_four_loop_exterior_check.js.

The full tensor is already determined by this witness. Reversing the labels of the two oriented increments within any short arm (s→y−s) permutes the degree-one primitive factors by − and holomorphic tops by −, while the real orientation reverses. Using matched widths and a compact bump invariant under these commuting transformations, the contact functional is odd under each short-arm swap. A degree-four monomial omitting any one of a,b,c,d is therefore killed; the only remaining monomial is their product with no y factor. Accordingly the exterior contact distribution in the stated orientation is exactly
     
    [2i π^(19/2)/5] ∂_(z_a)∂_(z_b)∂_(z_c)∂_(z_d) δ₀ .
     
The example separates symmetry-forced K3,3 zero from genuine nonzero exterior contacts at even loop rank four. It does not claim either graph occurs in an externally specified entry-10 reduction.