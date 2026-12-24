# Exact outgoing cubic for every physical label and zero-sum holomorphic source

Use the detached K4 proper-prefix geometry with one high root edge to a fixed real A>0 and the subsequent four-tent localization from [the four-tent localization](DETACHED_K4_WALSH_FULL_LOWER_CHAIN.md). Let λ0,λ1,λ2,λ3 be arbitrary real or complex holomorphic divergences with sum zero. The high holomorphic edge still carries no current. In the common orientation used for the special source, write E_ref for the exact localized tree-gauge coefficient I_{--+} at (−1,+1,0,0); its absolute magnitude is 1/9 by [the exact endpoint and mixed evaluation](DETACHED_K4_EXACT_E_COEFFICIENT.md). This convention encodes an overall sign without changing the relative orientations of physical assignments.

For i<j define the explicit homogeneous cubic

    P_ij = −(λ_j−λ_i)(λ_i²+4λ_i λ_j+λ_j²)/12.

For every even-profile parity label χ=(-αβ,αγ,-βγ,α,β,γ,+1), the complete normalized inward lower-chain localized limit is

    K(α,β,γ;λ) =
    −3 E_ref [−αβ P_01 + αγ P_02 − βγ P_03
                          + α P_12 + β P_13 + γ P_23].

A nonzero value of this cubic implies nonzero full inward lower-chain amplitude at all sufficiently small positive tent widths. Vanishing of the cubic only asserts vanishing of the localization limit, not necessarily at positive width. The stencil, normalization and signs are independent of the positive value of A because the high normalized heat period is one.

## Reflected conductance elimination for general divergence

First take only edge 01 reflected, in the original non-gauged signed representative. Label edge conductances (a,b,c,d,e,f). As before, the Wick numerator is 8 a u (b v+c w)[d(u−v)+e(u−w)], where hol potentials are gauged to (0,u,v,w). Put A0=−λ0, A1=λ1. Conservation gives b v+c w=A0−a u and d(u−v)+e(u−w)=A1−a u. After deleting edge 01, pairwise terminal elimination gives u=Q/(a+C), where C is the effective 01 conductance of the ordinary deleted network and Q=λ1+p λ2+q λ3. Here p and q are the fractions of a unit injection at internal sites 2 and 3, respectively, absorbed by terminal 1 when both terminals are grounded. In particular 0<p,q<1. This follows either by the positive harmonic Dirichlet solution for the two internal sites or by the weighted 2×2 internal Laplacian inverse.

The same determinants det P_signed=4aτ and τ_o=τ(1+a/C) apply. Thus the positive five-edge measure from the preceding exact evaluation multiplies the following integrated source polynomial, with t=a/(a+C):

    ∫₀¹ Q(A0−tQ)(A1−tQ) dt
       = Q A0 A1 − (A0+A1)Q²/2 + Q³/3.

Swapping the two grounded endpoint conductance connections in the five-edge network preserves this measure and sends (p,q) to (1−p,1−q). Thus Q maps to A0+A1−Q by zero-sum divergence. Let μ=(A0+A1)/2, so Q=μ+X and the measure pairs X↔−X. The even average of the displayed polynomial is μ A0 A1−2μ³/3, exactly independent of X: the two coefficients of X² cancel since A0+A1=2μ. This equals P_01. All moments exist because p,q bounded, source fixed and the positive reference five-edge scalar was explicitly integrated. In particular this proof holds equally for complex source by polynomial identity, or by direct absolute bounds against the same positive measure.

Since P_01=1/3 at the reference source, undoing the reference tree-gauge switch gives unweighted native lone-reflection coefficient J_01=−3 E_ref P_01. A vertex permutation carrying (0,1) to (i,j) with i<j has even induced permutation of the six edges, does not reverse the sole reflected edge, and contributes no net spatial sign in the two directions. Its high factor is unchanged after localization. Thus every lone-reflection coefficient is J_ij=−3 E_ref P_ij. The ordinary gauge factors from the earlier chord table yield I_{--+}=−J_01, I_{-+-}=J_02, I_{+--}=−J_03, I_{-++}=J_12, I_{+-+}=J_13, I_{++-}=J_23. These are valid now without the special passive-site symmetry.

## Last unbalanced orbit

The tree gauge --- orbit is switch-equivalent to the representative with all six low edges reflected; the unweighted switching factor is only a common sign. The latter low coefficient is homogeneous cubic in λ, because it has three hol cycle rows, each linear in source, while both Gaussian determinants are independent of source. Its integral is absolutely defined by the affine theorem, and bounded-current linearity allows polarization (alternatively interpolate finitely many real sources to obtain its polynomial coefficient integrals). A site transposition induces an even K4 edge permutation and reverses just the edge between the transposed sites; that edge is reflected, so the native orientation gives sign minus. The two spatial permutation signs cancel and the high factor again does not distinguish low sites at the localized values. Therefore the cubic is alternating in the four λ variables on the zero-sum hyperplane. Lift to all four variables by subtracting their mean, preserving degree and alternating symmetry. Every nonzero such polynomial is divisible by the six pairwise linear differences, impossible in degree three. The --- coefficient is consequently identically zero for arbitrary zero-sum source. The all-direct balanced class still vanishes in localization. Applying the exact Walsh transform to the six remaining coefficients proves the asserted physical stencil.

The symbolic replay check_detached_k4_general_source_cubic.py verifies the endpoint reflection, conductance integral, complete cancellation of any centered second moment, and specialization of all eight labels to the earlier factors ±1/2, ±3/2.

[Symbolic endpoint averaging and specialization replay](check_detached_k4_general_source_cubic.py).
