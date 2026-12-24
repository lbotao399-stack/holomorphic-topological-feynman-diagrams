# Normalization correction: original real time slots in articulation gluing

This audit distinguishes the original normalized real heat wedge from its closed surrogate. The earlier articulation pullback and orientation relations remain correct **for the surrogate**. When expressing them as products of the previously normalized standalone **original** periods, multiply by an extra 2^(k−1) for k detached blocks sharing k−1 spatial identifications. This is an exact correction, not a change to any localized or Schwinger error bound.

## Count before any coordinate changes

For each real edge use the surrogate π^-1/2 e^(-w²) dw with w=z/√t. The original edge is π^-1/2 e^(-w²)(dz/√t−z dt/t^(3/2)), twice its surrogate in the time slot, equal in the spatial slot. In the determinant extracting n real spatial variables from m real edge factors, exactly m−n edges contribute a real time slot. Thus conversion is 2^(m−n), globally and independent of signed images, profiles, hol layers, radial choices or elimination. Do this conversion in the original (x,t) coordinates, before transformations mixing dx and dt.

Write m_b,n_b for standalone low block edge and real normal counts. A standalone detached coefficient expressed with original heat includes 2^(m_b−n_b). Its attached high-root normalized scalar has magnitude 1, from its half-Gaussian surrogate integral multiplied by the separate original time-slot factor 2. The previously used product of standalone original low coefficients and one original high factor therefore carries 2^(Σ(m_b−n_b)+1). On the actual glued graph with the high root edge the counts instead are E=Σm_b+1, n=Σn_b−(k−1), so its conversion is

    2^(E−n) = 2^(Σ(m_b−n_b)+k).

Hence the missing factor is exactly 2^(k−1). The relative radial orientation and same-sign masses in the gluing proof were computed by a genuine differential pullback of the closed surrogate, so they contain no extra thermal time factor. In particular the factors 2^(1−k) or 2^(-k)[1+(-1)^(k−1)] are the surrogate gluing factors, not the conversion to a product of original standalone normalized amplitudes.

There is no compensating π or hol factor: the global π^-1/2 real factors are one per edge, exactly the same product as the standalone low blocks and a single high edge. The shared real coordinates removed from the product are replaced by relative radial coordinates via the exact surrogate differential pullback (no normalization of a missing Gaussian variable). Ordinary hol cycle Gram and normalized hol elimination remain block direct sums; the local gauge-fixed hol spatial dimensions sum to Σ(n_b−1)=n−1. Source determinants and orientation signs are unchanged. The proof used positive factors only for this correction and does not alter any sign or zero.

Existing general width and source-error constants **already use the global factor 2^h, h=E−n**, before grouping charts. They are correct as stated and must NOT be multiplied again. All previously certified strict nonvanishing and conservative margin inequalities remain valid (the corrected nonzero physical magnitudes are larger).

## Independent exact k=2 direct audit

Take two opposite-image digons sharing a vertex u, with free leaves v_i and one high root edge r→u. For each pair times a_i,b_i and α_i=b_i/(a_i+b_i), the ordinary hol source row is λ_i dα_i. Introduce normalized real heat coordinates w_ai,w_bi with opposite images, so u=√s_i U_i, v_i=√s_i V_i, s_i=a_i+b_i, U_i=(√α_i w_bi−√(1−α_i)w_ai)/2. At fixed u, α_i,

    det ∂(w_ai,w_bi)/∂(s_i,v_i)
      = u/[s_i sqrt(s_i(1−α_i)) sqrt(s_i α_i)].

The inward low faces where a/b hits ε combine at |u|=max_i |U_i|sqrt(ε/min(α_i,1−α_i)); there the high real heat coordinate sweeps (−∞,0) in the limit. Restrict to the hemisphere u>0 and choose g_u(A)=0 to remove the high-root lower facet. The Gaussian mass for both independent U_i>0 is 1/4, high half mass is 1/2, and the original global conversion is 2². Thus the direct hemisphere normalized magnitude is (1/4)(1/2)2²=1/2. Each original standalone low digon has magnitude 1 in the corresponding unit source and its attached original high scalar is 1. Applying the surrogate hemisphere factor 1/4 naively to this product would give 1/4, precisely the erroneous missing factor two. The other hemisphere cancels in the full unmarked even-block case; the direct hemisphere test isolates the normalization without using that zero. The same derivation for any k is in DIGON_STAR_EXACT_FINITE_WIDTH.md; check_original_gluing_normalization_and_digon_star.py replays the exact Jacobian and arithmetic.

## Affected boundary formulas

The following entries identify the formulas affected by this measure conversion. Earlier checkers explicitly asserting an old glued magnitude should have those comparisons updated; sign, parity, Gaussian and arithmetic checks not asserting such magnitude stay valid.

* DETACHED_K4_ARTICULATION_ODD_GLUING: original odd-k factor 1 times product, even-k zero; k=3 fixed signed 1/729 (not 1/2916), named physical 1/216 (not 1/864).
* DISTINCT_ARTICULATION_SIGN_CORRELATION: the original tree allocation factor is 1 times any surviving product of standalone marked moments; exact distinct-site k=3 fixed signed magnitude 1/1944 (not 1/7776), vs same-articulation 1/729. Walsh physical maximum lower bound also increases by 4.
* DETACHED_K4_MARKED_KAPPA_BRACKET: all rank-nine fixed signed source-switch magnitudes and margins increase by 4; κ, strict bracket, switch sources, and finite-width error unchanged.
* DISTINCT_TREE_PHYSICAL_MARKED_ENSEMBLE: localized physical positive mixture is ±(1−κℓ²)/864 (not /3456); finite-width comparison becomes stronger.
* DETACHED_ODD_EAR_MARK_GLUING, DETACHED_ODD_EAR_EXACT_PERIOD: original two-block nonzero gluing is ±odd marked × even unmarked, not half; rank-seven signed magnitude 1/756 (not 1/1512). Standalone odd marked 1/84 and odd/even ratio 3/28 unchanged.
* ODD_EAR_NAMED_PHYSICAL_WINNER: named rank-seven localized magnitude >1/252 (not merely >1/504), with same labels and unchanged width estimate.
* MULTI_EAR_NAMED_PHYSICAL_FAMILY: named full localized magnitude is R_k(1+2r_k)/(9·3^k), not /(9·6^k), and its reference lower bound is R_k/(9·3^k). The k=2 named simple lower bound becomes >1/16,796,160 (not merely >1/67,184,640).
* RANK11_NAMED_MIXED_REDUCTION: |K_named|=R₂(1+2r)/81=[E G₂+2E(G₂F_M)]/1620, replacing denominators 324 and 6480. R₂, F_M, r, and every mixed Schur inequality unchanged.
* RANK11_CERTIFIED_D32_ENCLOSURE: the final sharp localized named interval becomes (0.00014344226996, 0.00036937089412) by outwardly multiplying the endpoints by four. Certified R₂ and r intervals, grid integer numerators and mixed residuals unchanged.
* MULTI_EAR_MIXED_ASYMPTOTIC: named physical localized asymptotic 5/[3^k k²(k+3)!], not 5/[6^k k²(k+3)!]; r_k=1/2−6/(5k)+o(k^-1) and R_k asymptotic unchanged.
* BRIDGE_SOURCE_BROAD_LEAF_CONES, MULTI_EAR_SPARSE_PROFILE_LOCALIZATION, SPARSE_MARKER_FRACTIONAL_WIDTH, MULTI_EAR_ASYMPTOTIC_SOURCE_ROBUSTNESS: every stated sign, width, and lower bound stays valid, since bounds were conservative. If presenting the exact multiplicative magnitude in those arguments, use original factor one rather than 2^-k when one marked center glues k leaves.

The standalone single-K4 normalized cubics and marked endpoint moments, old stand-alone rank-four amplitude results, and the odd-ear extension prior to gluing are unaffected. Proper-prefix products that factor low rooted normals and contracted quotient spatial coordinates *without any shared spatial identification* have additive m−n and no such extra factor. No broader audit of unrelated normalization conventions is implied.
