# Exact bridge-source invariance and rank-independent broad leaf domains

Within the normalized holomorphic/real Schwinger setup used here (zero fixed holomorphic positions, no antiholomorphic source, one centered holomorphic Gaussian), a transfer of holomorphic divergence across an ordinary bridge is exactly invisible to the reduced integrand and complete signed/physical inward lower chain. In particular the named multi-ear family admits an arbitrary complex transfer across the high root edge in addition to broad, independent compatible leaf source changes. The latter do not depend on shrinking the source interval with rank.

## Exact bridge invariance, and the kernel before taking the hol wedge

Write C for any ordinary integral cycle basis, T=diag(t_e), and J^0 for a fixed ordinary incidence solution of the hol divergence. The centered hol Gaussian has source-dependent angular coordinate ell=−(C T C^T)^−1 C T J^0; the angular wedge uses d ell, and the source-dependent hol displacement factor is absent when all fixed holomorphic positions are zero and there is no antiholomorphic source. The remaining Gaussian determinant is source independent. These are the ordinary hol graph and cycle data **before** assigning any real edge reflection signs.

A divergence transfer +ξ,−ξ at the endpoints of a bridge is obtained by adding to J^0 a current supported on that directed bridge. Every circuit row of C is zero on a bridge, so C T J^0 and ell, hence the entire reduced hol form, are unchanged for **all positive times**, not just a limiting corner. Equivalently the voltage difference can be supported by two piecewise constant potentials on the two components cut by that bridge. Nothing changes in the signed real incidence, real Gaussian, profiles, orientation, or cutoffs. Hence the equality holds for arbitrary bounded real profiles in the established setup, every signed image channel, every finite lower Schwinger chain, and its complete physical sum and limiting chain. This is not an invariance claim in the presence of a nonzero source-dependent external holomorphic phase or noncentered/antiholomorphic source; no claim about a physical untwisted operator is drawn.

There is a converse at the level of the full angular **coordinate one-forms**, not at the final amplitude. If the shift in d ell is identically zero on the positive time cone, its ell shift is constant. Insert that constant into the current solution J_*=J^0+C^T ell. It is now independent of the times and satisfies C T J_*=0 for every diagonal positive T. Varying times individually gives C_e (J_*)_e=0 for each edge. Any ordinary nonbridge column appears in a cycle and is nonzero, so J_* can be supported only on ordinary bridges. Thus the linear kernel of the all-time angular coordinate one-forms is exactly the incidence span of bridge transfers. Further cancellations after exterior powers, real integration or image summation are not ruled out.

In the multi-ear graph, a transfer along r0 changes the actual hol divergence at integrated site 0 by an arbitrary amount, compensated at the fixed root r, without changing any amplitude. The previous effective local zero-sum centers are convenient representatives of this equivalence, not an additional restriction on that full root-adjacent divergence.

## Explicit independent leaf cones

For the named physical leaf K4 assignment (D,D,N,D,D,N), write its successive local sources as

    (−μ+s, μ+s, −s+v, −s−v).

The exact normalized localized leaf amplitude is E_ref F(μ,s,v), where |E_ref|=1/9 and its common orientation is defined by the single reflected endpoint gauge reference. The cubic obtained by substituting into DETACHED_K4_GENERAL_SOURCE_CUBIC.md is

    F = (3/2) μ³ + (3/2) μ² v + (1/2) v³
                     − 6 μ (s+v/2)² − 2 s³.

In particular at s=v=0 it is (3/2) μ³, reproducing normalized magnitude |μ|³/6. For independent complex μ≠0,s,v in the scale-invariant region

    |v| ≤ |μ|/2,     |s+v/2| ≤ |μ|/4,

the triangle inequality gives |s|≤|μ|/4+|v|/2≤|μ|/2. Consequently the magnitude of all four perturbing monomials divided by |μ|³ is at most 3/4+1/16+3/8+1/4=23/16, strictly below the anchor 3/2=24/16. Thus |F|≥|μ|³/16 and the actual normalized localized leaf magnitude is at least |μ|³/144. For real μ>0 this is a same-sign cone. On the real plane s=0 the exact identity F=(v−μ)³/2+2μ³ gives the larger unbounded same-sign half-line v>(1−cube_root(4))μ.

Now choose these local records independently at each even K4 leaf, with any nonzero center scalar μ_0 multiplying the reference center source. The actual full source adds local divergences at shared sites and can also carry the arbitrary invisible bridge transfer above. The named central marked coefficient scales exactly by μ_0^(k+3), since that is its number of independent ordinary hol cycles and its centered angular rows are linear in source. The exact physical image factorization and real mark allocation therefore give the lower bound

    |K_named,localized| > (R_k/9) · |μ_0|^(k+3) · ∏_i(|μ_i|³/144)

throughout this product of independent complex cones. No perturbative expansion or source radius that decreases with rank is used in this localized statement. For real sources the relative signs are fixed by the indicated leaf sectors and the explicit center power.

## Uniform finite-width example without tiny source deviations

For k=2 take arbitrary independent μ_0,μ_i in the complex annuli 1≤|μ_j|≤2, and arbitrary compatible s_i,v_i in the two leaf cones above. Before the invisible bridge transfer, total source ℓ1 norm is at most 24: center ≤4 and each leaf ≤2|μ|+4|s|+2|v|≤5|μ|≤10. The previous affine clipping error at E=23 is then at most (24/23)^11 times its bound at norm 23, hence <2·10^-12 at every 0<δ/A≤10^-610. From the certified R₂>0.01115, the localized named amplitude magnitude is >0.01115/(9·144²)>5·10^-8 uniformly on these source annuli. Thus the actual finite-width physical lower chain is nonzero over this substantial independent source domain; arbitrarily large bridge transfers do not affect it because one uses the bounded representative exactly. No common positive width is inferred over the unbounded half-lines or across increasing k.

The exact arithmetic checker check_bridge_source_broad_leaf_cones.py verifies the leaf stencil algebra, the complex-cone estimate and the finite-width comparison, and gives a concrete ordinary bridge kernel replay.
