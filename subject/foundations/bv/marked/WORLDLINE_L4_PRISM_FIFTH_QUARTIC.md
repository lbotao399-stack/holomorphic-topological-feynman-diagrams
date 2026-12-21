# Prism fifth source: exact midpoint–gap and rank-one cycle simplification

For the same canonically ordered prism, label the two triangles A_i and B_i, i=0,1,2, with matched pairs (0,y),(a,w),(x,b). Let q_i be their relative midpoint positions, q_0=0, and d_i their difference B_i−A_i. These five relative blocks have Jacobian of absolute value one: relative to A_0=0, A_i=q_i+(d_0−d_i)/2 and B_i=q_i+(d_0+d_i)/2. Let p_edge be the sum of the two rates on each corresponding cyclic triangle side, and r_edge the relative difference (B-rate minus A-rate divided by p_edge). Let m_i be the three matching rates. All p,m are positive, all r lie in (−1,1), and Σ(p+m)=1 is the original simplex condition.

Write B for the three oriented triangle sides' 3×3 cyclic incidence matrix, C for B with its zero-root column deleted, P=diag(p), R=diag(r), and ℓ=C^T P C. Define A=Σ p^−1 and w=B^T r. Completing the square in the two midpoint blocks gives their conditional mean

    −(1/2) ℓ^−1 C^T P R B d

and the exact three-gap precision

    K=diag(m)+(1/4)[ B^T diag(p(1−r²)) B + w w^T/A ].

Thus the only additional coupling beyond three positive effective side rates is a positive rank-one cycle term. The identity follows from
`C ℓ^−1 C^T=P^−1−(P^−1 1)(P^−1 1)^T/A` on the cyclic incidence plane; the independent symbolic replay verifies it directly. The full determinant splits **exactly** as τ det K with τ=det ℓ=p_0p_1+p_1p_2+p_2p_0. For each midpoint block the conditional covariance is ℓ^−1 (half that for the physical real top coordinate), and the gap covariance is K^−1 with the same top convention.

The signed unnormalized 12-automorphism projection of `z_a z_y(z_a−z_y)^2` equals the following short cyclic expression, using the holomorphic components of q,d in it:

    f5 = 2 Σ_(i,j) cyclic (d_i+d_j)(q_j−q_i)
             [(q_j−q_i)^2+(6d_i d_j−d_i^2−d_j^2)/4].

To derive it write A_j−A_i=q_j−q_i−(d_j−d_i)/2 and B_j−B_i=q_j−q_i+(d_j−d_i)/2. For each ordered pair combine the two triangle-swap terms with y=d_i and y'=−d_i, then pair oriented cyclic terms with their opposite orders. When the first triangle collapses, q_i=(d_i−d_0)/2 (invariant under a common q translation), so the expression becomes minus the cubic Vandermonde in d_i times Σd_i. This checks that f5 is genuinely outside the collapse-vanishing four-dimensional space.

The exact physical period in these coordinates is

    Λ(f5) = −iπ^(15/2)/128
        ∫_(Σ(p+m)=1) ∫_((-1,1)^3)
        [ Π_i p_i² √(1−r_i²) √m_i ]
        W_midgap(F f5) /(τ det K)^(3/2)  d³r d(p,m).

Here F is the fixed ordered body-rigidity polynomial −area(A) area(B) det of the three matched lines, with its original coordinate arguments reconstructed by the displayed midpoint-gap map. W_midgap means the same formal finite Wick polynomial as in the first prism certificate: pair all four top slots with the inverse precision matrix (the omitted factor 1/4 for the actual two top contractions is already in the prefactor) and the four holomorphic slots with the four antiholomorphic slots using that same matrix. It can be evaluated by conditioning on the three gap blocks and then the two midpoint blocks as shown. The measure conversion follows for each pair of corresponding side rates `(a,b)=(p(1−r)/2,p(1+r)/2)` from `sqrt(ab) da db = [p² sqrt(1−r²)/4] dp dr`, hence the factor 1/64 beyond the original prism prefactor. No missing involution factor: all three r run over the full cube. The absolute convergence of this finite geometric period follows from the proven post-Wick projective theorem for the collapse-nonvanishing source.

The symbolic replay verifies the rank-one Schur identity, τ and the full polynomial source formula independently. This is still a projective master, not a closed period. Any directed sign is established separately by the exact forest coefficient certificate, not by interpreting a real-valued Wick kernel as manifestly positive.

## Exact directed sign of the genuine fifth source

The oriented projective forest replay, using the universal nonvanishing-collapse convergence theorem, gives W_f5(adj S)=T² Q_f5 with 18,858 positive coefficients and exactly three negative coefficients, all −16. Its coefficient ℓ¹ norm is 6,264,096 and signed coefficient sum is 6,264,000. Each of the three negative exponent vectors is the integer midpoint of a distinct pair of positive exponent vectors available within the same degree-14 quotient. Allocate eight units from each donor so every negative is combined with `8(λ^(b/2)−λ^(d/2))²`. The positive remainder has coefficient sum 6,264,000; hence Q_f5>0 at every point of the open rate simplex. The fixed canonical exterior phase being −iπ^(15/2)/2, this proves `Λ(f5)∈−i R_{>0}`. The source is distinct from the four-dimensional collapse-vanishing space by the separately exact Vandermonde restriction, not merely a linear combination of the already certified sign directions. Exact replay: [worldline_l4_prism_fifth_quartic_replay.py](worldline_l4_prism_fifth_quartic_replay.py). No evaluation of the period itself is asserted.

For an explicit, deliberately coarse normalization check, on the subsimplex with all λ_e≥1/18 the AM–GM remainder has a positive integer monomial of degree 14, hence Q_f5≥18^(−14), T≤75, and Π λ_e^(1/2)≥18^(−9/2). This subsimplex has volume 2^(−8)/8! in the exact projective coordinate measure. Therefore `−Im Λ(f5) ≥ (π^(15/2)/2)·18^(−37/2)·75^(−11/2)·2^(−8)/8!`. This lower bound uses the unnormalized 12-term signed source convention and includes the projective prefactor.