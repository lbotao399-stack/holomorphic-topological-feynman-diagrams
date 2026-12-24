# Invariant positive-part full radial Haar mass born at right onset

Set δ=r−r_*>0. In the explicitly pinned prephase right-source compact Haar normalization, the positive-part mass of the actual signed integrand is
    I_+(r) = C_+ δ^(9/2) + o(δ^(9/2)),
    1.40024×10^−6 < C_+ < 1.40026×10^−6.
This restores the common positive carrier and actual compact radial Haar measure. It is not the peak of a reduced marked score or a coordinate-area exponent. It concerns the positive portion of the integrand; the signed full Haar integral remains strictly negative near onset. A separately defined fixed positive source phase, if reinstated and continuous, multiplies the leading coefficient by its value at r_*; the result here uses the exact pinned prephase formula.

## Pinned measure and carrier

Use the [right-source Haar normalization](../k5_positive_placement_negative_haar/HAAR_ANCHORS.md) and [the certified onset branch](25-UNIQUE_ANGULAR_RADIAL_ONSET.md). The exact right-source compact formula with spectator integrated first is
    I = (1−r²)^7/512 ∫₀^π sin³α ⟨ K(α,θ) R(α,θ) ⟩_θ dα,
where ⟨⟩ is (2π)^−1∫₀^{2π}dθ, K is the positive spectator kernel from integrating sin²b sin²(α−b) times its positive Poisson product, and R is the signed axial row sum with actual beta markers. Define I_+ by replacing R with max(R,0). This is the true positive part before or after the spectator integration: for each α,θ, all spectator dependence is a common nonnegative factor, so positive part commutes with that integral.

Let D_{i,±}=1−2Re(a_i exp(i(θ±α)))+|a_i|². The exact score regrouping of marked rows gives
    R = [∏_i(D_{i,+}D_{i,−})^(-5/4)] ∑_i B_i(D_{i,+}D_{i,−})^(1/4) S_i,
    B_i=β(opposite true distance)/√(1−|a_i|²).
No coefficient changes: each mark’s two positive cosh factors are four axial rows of coefficient +1/4, and its negative cosh contributes two rows of coefficient −1/2.

For two ideal light rays n_± at angles ±α, their Lorentz pairing is −2sin²α. Divide both by sinα to obtain pairing −2. Fermi coordinates (ℓ_i,h_i) then give (−X_i·n_+/sinα)(−X_i·n_−/sinα)=cosh² h_i. Since −X_i·n_± = D_{i,±}/(1−|a_i|²) after the θ rotation,
    D_{i,+}D_{i,−}=(1−|a_i|²)² sin²α cosh²h_i.
Thus B_i(D_{i,+}D_{i,−})^(1/4)=√sinα·W_i exactly. At apex 0, cosh h_apex=1/sinα, so √sinα W_apex=β(H). Therefore the signed Haar density is exactly
    (1−r²)^7 β(H)/(512·2π) sin³α K(α,θ) ∏_i(D_{i,+}D_{i,−})^(-5/4) · g² U · dα dθ,
where g is the far projected gap in the positive branch and U is the exact normalized score used in the onset proof. This cancellation is why the marked-score peak exponent 7/4 cannot be used as an actual Haar lobe exponent.

## Local charts and multiplicity

In the centered pre-folded coordinates the triangular domain is complemented by \((\alpha,b,\theta)\mapsto(\pi-\alpha,\pi-b,\pi-\theta)\). The spectator phase \(\theta+\alpha-2b\) and the two axial phases \(\theta\pm\alpha\) go to their negatives modulo \(2\pi\). Complex conjugation exchanges the equal tips, so the signed rows, their positive part, and the sine-squared factors are preserved. Thus the triangular integral is half the folded-square integral in this normalization. Independently, the folded square has the symmetry \((\alpha,\theta)\mapsto(\pi-\alpha,\theta+\pi)\); it exchanges the endpoint denominators and preserves the centered spectator kernel. A lift is \(b\mapsto b-\alpha\pmod\pi\), which preserves the spectator phase modulo \(2\pi\) and interchanges the sine-squared factors. The four equivalent charts counted below are charts of the folded square, not four separate copies in the original triangular domain.

As α→0, v=tan(α/2)=exp(−|h_apex|), sinα=2v/(1+v²), and dα/dv=2/(1+v²). In the principal physical angular chart one can use x=tan(θ−π/4). The seed coordinate in the fixed-slope proof agrees with this at v=0 and may differ by O(v²) at finite v. The Jacobian at onset is (1+x_*²)^−1 and the leading boost derivative is unchanged because the angular derivative vanishes there. The two standardized projections (toward median, away far) have at α=0 D_M=1+r²−2r u and D_F=1+r²+2r p with u=1/√(1+x²), p=x/√(1+x²). The apex D is 1. At the branch,
    K0=3F0/8 − F1(u−p)/(2√2) − F2 p u/4,
with F0,F1,F2 the exact right spectator Fourier coefficients. This uses θ*=π/4+atan x* in the principal chart, so cosθ*=(u−p)/√2 and cos2θ*=−2pu.

The right source conjugation supplies a second chart θ*=−(π/4+atan x*) at α=0. These exhaust eligible α=0 orientations: both tip axial sines must have the same sign, and the half-interval with away median is strictly negative; in the toward-median half-interval the generic maximizing x is unique. The exact in-domain symmetry (α,θ)→(π−α,θ+π) swaps D_+ and D_−, preserves K and signed score, and supplies two identical charts at α=π. Hence four charts in the full integrated domain with the stated normalized θ measure, no extra covering factor. Quantitative onset localization excludes all other angles/boosts from positivity for sufficiently small δ>0.

## Positive-part asymptotic

At the onset branch let A=U_r, B=−U_y, C_x=−U_xx, and B_F=T/(S A_geom), all independently directed in the exact peak note. Then g²∼4B_F² v², while sin³α·dα/dv∼16 v³. In each local chart, the full measure times score is therefore C_H (1+o(1)) v^5 U dv dx with
    C_H=(1−r_*²)^7 β(H_*) B_F² K0 /
        [16π(1+x_*²)(D_M D_F)^(5/2)].
The scaled coordinates X=(x−x*)/√δ, V=v/√δ give U/δ→A−B_v V²−(C_x/2)X², B_v=4 B B_F². Positive support is contained in a bounded scaled neighborhood by the already exact shear and angular localization; all factors except v^5 and U converge uniformly there. Thus dominated convergence, with positive-part applied pointwise, gives a factor δ^(5/2+1+1)=δ^(9/2). The half-ellipse integral is exact:
    ∫_{V≥0,X∈R} V^5 [A−B_v V²−(C_x/2)X²]_+ dX dV
      = 32 A^(9/2) / [945 sqrt(C_x/2) B_v³].
Multiply by C_H and by four identical charts. This is a signed-Haar normalization check, not an invariant assertion about a density maximum in a chosen coordinate chart.


The exact local analytic factorization and differentiability are in [the regularity proof](29-POSITIVE_HAAR_REGULARITY.md). Replay the coefficient inequalities with `python 30-check-positive-haar-mass.py`.
