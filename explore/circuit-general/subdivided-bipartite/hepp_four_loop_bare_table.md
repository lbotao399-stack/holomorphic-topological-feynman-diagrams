
# Complete four-loop bare table: all thirteen original source polynomials

All formulas here are original H=T=1 unmarked positive-domain kernels at zero real sources, with balanced injections λ₀,…,λ₅, raw normalization, directed ordered links as printed, and the first printed link as projective gauge. This is separate from the all-four-loop **marked arithmetic closure**, which does not evaluate arbitrary word coefficients.

Canonical edge lists are fixed by the reproducible six-vertex census. The universal exact solver hepp_four_loop_bare_generic.py takes a case number (when that case reduces to SP, K4-one-half, or all-integer W4), projects the source polynomial onto the graph's signed automorphism space after removing mandatory bivalent source factors, chooses exact independent rational evaluations, performs full Wick/cotree numerator collection and exact scalar master contraction, and checks a held-out rational source plus a direct original grounded covariance density. Degree-four kernels are homogeneous. The product of injections at all bivalent vertices divides them: in a local path total/split gauge the real form is split-independent, and the holomorphic current form is also split-independent when that injection is zero. Under graph symmetries, the integrated kernel transforms by the sign of the edge permutation.

| Case | Original edge order | Exact bare value / status |
|---|---|---|
| 1 | 01,02,03,12,14,25,34,35,45 | Exact prism formula in hepp_prism_t1_all_source.md, with the same overall sign (ten edge-order inversions). |
| 2 | 01,02,03,14,15,24,25,34,35 | Identically zero: alternating separately in the three sources on each side of K3,3 requires degree at least six. |
| 3 | 01,02,13,15,24,25,34,35,45 | λ₀(π² D₂/1260−π⁴ D₄/20160), explicit cubics below. |
| 4 | 01,05,12,13,24,25,34,35,45 | −λ₀(λ₂−λ₃)(π² R₂ + π⁴ R₄), with exact quadratics below. |
| 5 | 01,05,12,15,23,24,34,35,45 | λ₀[π² C₂/1260 + π⁴ C₄/420], with explicit cubics below. |
| 6 | 02,03,14,15,24,25,34,35,45 | λ₀λ₁(λ₂−λ₃)(λ₄−λ₅) π²(16−π²)/420, hepp_four_loop_k4_half_full.md. |
| 7 | 02,04,13,15,24,25,34,35,45 | π² λ₀λ₁[8(r+s+t)²+(r+2t)²−(u+2v)²]/720, where u=λ₀+λ₁, v=λ₂+λ₃, r=λ₀−λ₁, s=λ₂−λ₃, t=λ₄−λ₅. |
| 8 | 02,05,13,15,24,25,34,35,45 | Cone path ordered (0,2,4,3,1), hub 5: π² λ₀λ₁[(λ₀+2λ₂+2λ₄)(λ₁+2λ₃+2λ₄)+8λ₄²]/180, hepp_four_loop_cone_path_full.md, even relabel permutation. |
| 9 | 02,04,14,15,23,25,34,35,45 | π²λ₀λ₁ P₂/630 + π⁴λ₀λ₁ P₄/420 (explicit quadratics below). |
| 10 | 03,04,13,15,24,25,34,35,45 | Identically zero for any ordinary current word: fully eared triangle, hepp_ear_transfer_and_vanishing.md. |
| 11 | 03,05,14,15,24,25,34,35,45 | π² λ₀λ₁λ₂[−2λ₅−8λ₄+2λ₃−5(λ₁+λ₂)]/90. |
| 12 | 04,05,14,15,23,24,25,34,35 | λ₀λ₁[π²((u²+r²)/504−17v²/180−s²/63+t²/84)+π⁴(3v²+s²)/420]; u=λ₀+λ₁,r=λ₀−λ₁,v=λ₂+λ₃,s=λ₂−λ₃,t=λ₄−λ₅. |
| 13 | 04,05,14,15,24,25,34,35,45 | Four-leaf book with common terminals 4,5: π² λ₀λ₁λ₂λ₃/5, hepp_book_simple_full_complex_slice.md, even relabel permutation. |

Cases 7 and 11 were solved by the generic exact replay and independent held-out sources. For case 7 the nontrivial signed-symmetry projector is even under (0 1)(2 3)(4 5). The nine symmetric quadratic coefficients simplify in the displayed pair variables after using λ₄+λ₅=−u−v. For case 11 the remaining degree-one residual is invariant under (1 2), and the four fitted coefficients give the displayed linear form. All four-loop entries must lie in the two raw arithmetic channels π² and π⁴; for these two SP cases only the first can appear.
For case 9 put (x,y,z,w,v)=(λ₁,λ₂,λ₃,λ₄,λ₅). Its two exact residual quadratics are

    P₂ = −13 v² −8 wv +8 w² +20 zv +2 zw +8 z²
          +16 yv −8 yw +6 yz +8 y² −17 xv +4 xw +11 xz +4 xy −3 x²,
    P₄ = (w−v)(λ₀+2λ₂+λ₃) − (λ₂²+λ₂λ₃+λ₃²).

The original graph has no nontrivial automorphism in this case; all fifteen independent residual quadratic coefficients were solved and the whole kernel verified with an additional exact rational source. In case 12 the invariant quadratic uses three source-pair difference squares and three products of the two independent source-pair sums. Six exact fits plus an independent held-out value give the printed expression. The half-index K4 scalar evaluations use the same pinned exact tetrahedron evaluator as case 6.


For case 5, use a=λ₁, b=λ₂, e=λ₅, s=λ₃+λ₄ and p=λ₃λ₄. The positive edge-parity swap of vertices 3 and 4 gives an invariant cubic after dividing out λ₀. The 24 exact fit points and one held-out rational point give

    C₂ = 4b(a²+4ab−ae+11b²−3be+e²) −13s³
         +(29a+19b−27e)s² +2(a²+7ab−ae+30b²−4be+e²)s
         −20(a+b−e)p,
    C₄ = −(a+b−e)(s²−p).

The checked source (17/3,−5/3,−4/3,−1/3,−4/3,−1) gives coefficients (−189193/102060,17/270). The companion hepp_four_loop_polynomial_evaluator.py accepts a case, six exact balanced sources, and an optional comma-separated list of zero-based directed original edge indices for an ordinary current word. For example, case 13 with sources 1,2,3,4,-3,-7 and word 8 returned 144π²/35 (nonzero shared-link current moment, in independent agreement with the book Dirichlet formula); case 6 with sources 1,1,1,0,-1,-2 and word 0 returned 263π²/7560−107π⁴/40320 and passed the direct grounded-Wick density comparison. Both are raw kernels, not normalized Gaussian expectations.


For case 4, put d=λ₂−λ₃, z=(λ₁,λ₄,λ₂+λ₃,λ₀). List the quadratic basis as z₀²,z₀z₁,z₀z₂,z₀z₃,z₁²,z₁z₂,z₁z₃,z₂²,z₂z₃,z₃²,d². The respective coefficient rows are

    R₂: −1/42, 29/105, 13/210, −1/42, −4/35, 16/315, 29/210, 1/56, 13/420, −1/126, 17/840;
    R₄: 3/1120, −143/5040, −1/210, 3/1120, 17/1440, −1/210, −143/10080, −1/1440, −1/420, 1/1120, −13/5040.

The independent spoke-specific implementation hepp_four_loop_w4_spoke_full.py fits 11 sources and checks the held-out source (2,−1,1,0,−3,1) in its native labeling. That labeling maps vertices 0,…,5 to (5,1,2,4,3,0) here, mapping the nine ordered links to indices (5,8,7,2,4,6,3,1,0). The 29 inversions explain the displayed overall minus. Its held-out source corresponds to (1,−1,1,−3,0,2) in the canonical table and predicts −566π²/315+23π⁴/120. The basis is complete after factoring out the bivalent injection and the antisymmetric (λ₂−λ₃), with the remaining involution-invariant quadratic dimension 11.

The independent generic solver now directly checked the canonical **original** case-4 chart at that held-out source without relabeling its main matrix: 250,744 collected monomials and 24,285 weight-orbits gave exactly (−566/315,23/120), and the original grounded-Wick density assertion passed. This independently confirms the 29-inversion chart sign.

For case 3, use u=λ₁+λ₂, v=λ₃+λ₄, s=λ₁−λ₂, t=λ₃−λ₄, z=λ₅. The two source cubics are

    D₂ = (123v+15z)s² + (254v+88z)st + (127v+83z)t²
         +(41v+5z)u² + (82v²+92vz+10z²)u
         −111v³−93v²z−16vz²+2z³,
    D₄ = (192v+27z)s² + (384v+146z)st + (192v+119z)t²
         +(64v+9z)u² + (128v²+146vz+18z²)u
         −192v³−155v²z−18vz².

The unique nontrivial involution exchanges (1 2)(3 4), preserves edge parity, and changes (s,t) to (−s,−t). After the obligatory λ₀ factor the invariant homogeneous-cubic dimension is 19 (ten cubics in u,v,z and nine products of one of u,v,z with one of s²,st,t²). The generic solver used 19 exactly independent balanced integer sources and a held-out rational source. The held-out original (−2/3,4/3,2/3,−2/3,−1/3,−1/3) used 208,511 collected Wick monomials and 25,530 scalar orbits and gave (−2558/25515,4267/408240) in the pi²,pi⁴ basis. The original grounded-Wick identity and full held-out rank assertion passed, exit 0.

Together the thirteen rows cover every unlabeled six-vertex Laman graph; all other orderings and labelings follow by exact edge permutation parity (ordinary marked words additionally track edge directions). This is a complete original bare projective H=T=1 calculation through four loops: the two-loop graph is the book base case, odd positive loop ranks vanish at zero real source by Gaussian parity, and all four-loop types are above. The claim does not include nonzero real sources, new boundary/contact insertions, six-loop complete kernels, or regulator-comparison identities.


The replays use Python with SymPy and the repository's `explore/circuit-general/cores/odd_three_point.py` on `PYTHONPATH`. The three canonical held-out cases (prism, rim-subdivided wheel and spoke-subdivided wheel) were also cold-replayed in the generic evaluator.
