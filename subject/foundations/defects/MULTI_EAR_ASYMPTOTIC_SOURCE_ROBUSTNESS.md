# Sharp large-k signed ratio and compatible-source stability

The positive marked-center ratio R_k of MULTI_EAR_NAMED_PHYSICAL_FAMILY.md has the sharp asymptotic

    R_k ~ (45/2) / [k² (k+3)!]   as k→∞.

This is an exact leading constant for the signed reference marked-center ratio. It is not an asymptotic evaluation of the named physical coefficient, which also contains the strictly same-sign mixed-core part. Independently, the named physical family is stable under independent local source scalings and, with an explicit conservative margin, small arbitrary compatible source perturbations.

## Gamma representation and two independent stable limits

Normalize the t²-weighted simplex in the exact R_k expression to Dirichlet parameters (ρ,z_1,...,z_k,t)=(1,1,...,1,3) and take all split angles φ_i independently uniform in (0,π/2). The simplex mass is 2/(k+3)!, hence R_k=6 E G_k/(k+3)!. Represent the Dirichlet variables by independent A,Z_1,...,Z_k~Exp(1), T~Gamma(3,1), divided by their sum. By homogeneity the sum norm cancels from G_k. Define

    P_k=Σ_i Z_i/sin²φ_i,   Q_k=Σ_i Z_i/cos²φ_i.
    G_k = 2 sqrt(A T)/sqrt[P_k Q_k+(A+T)(P_k+Q_k)+4 A T].

The Laplace transform of one summand vector is F(s,w)=Eφ[1+s/sin²φ+w/cos²φ]^-1, by the common Z_i exponential integral. In particular

    F(s,0)=1−sqrt(s/(1+s)) ≤ (1+sqrt s)^−1,

the equality by elementary tangent substitution. To expand the two-variable transform let H(v)=v/(1+v), U=s/sin²φ and V=w/cos²φ. Its decreasing derivative and monotonicity give 0≤H(U)+H(V)−H(U+V)≤min(U,V), and min(U,V)≤2 max(s,w). Thus

    F(s,w)=1−sqrt s−sqrt w+O(s+w).

It follows that F(s/k²,w/k²)^k tends to exp(−sqrt s−sqrt w). By the Laplace continuity theorem, (P_k,Q_k)/k² converges to two **independent** positive index-half stable variables (L_1,L_2) with individual Laplace transforms exp(−sqrt s). These limiting stable variables are independent even though each prelimit Gaussian-conductance pair uses the same Z_i and angle. In the limit the two opposite angular endpoint singularities supply different heavy tails.

## Uniform integrability of the reciprocal factor

For any s,w≥0 the transform F(s,w) is at most min(F(s,0),F(0,w)), hence at most their geometric mean. Consequently

    F(s/k²,w/k²)^k ≤
    (1+sqrt(s)/k)^(-k/2) (1+sqrt(w)/k)^(-k/2).

For k≥4 each factor is bounded by its k=4 version, by monotonicity of (1+x/k)^k. Applying the positive Laplace integral formula for each inverse moment gives a uniform bound on E[(P_k/k² · Q_k/k²)^(-3/4)]: each of the resulting integrals with s^(−1/4) times this majorant converges near zero and infinity. In particular k²G_k ≤2sqrt(AT)/sqrt[(P_k/k²)(Q_k/k²)] is uniformly L^(3/2), using independence and the finite gamma moments. The scaled correction (A+T)(P_k+Q_k)/k^4 tends to zero in law, and L_i>0 almost surely (the individual Laplace transforms tend to zero as their argument tends to infinity). Therefore convergence in distribution plus uniform integrability gives

    lim k² E G_k = 2 E sqrt(AT) E (L_1 L_2)^(-1/2)
                = 2 (15π/32) (4/π)
                = 15/4.

Indeed each E L_i^-1/2 is π^-1/2 times ∫_0∞ s^-1/2 exp(−sqrt s) ds = 2/sqrt π. This proves the stated sharp asymptotic and gives the exact polynomial correction to the earlier factorial upper bound.

## Independent compatible source directions

Each local block source still sums to zero, and at any shared site the global source is the sum of incident local sources. By hol cycle decoupling at the articulations, the named localized marked central coefficient is homogeneous of degree k+3 in its own block source, and each even unmarked reference leaf's physical coefficient is cubic in its own source. The orientation signs and Gaussian time integrals do not depend on source. Thus independently multiplying each local reference source by an arbitrary nonzero real or complex scalar r_0,...,r_k multiplies the named localized coefficient exactly by

    r_0^(k+3) ∏_{i=1}^k r_i³.

In particular no common positive scaling or locked source ratio is needed. This identity concerns localized values; positive-width other prefixes need not factor.

For a conservative open neighborhood allowing noncollinear independent local source changes, use the source dependence in the affine chart bound. Let C_E be the integer constant of DETACHED_K4_EXPLICIT_FINITE_WIDTH.md for the present graph (same signed-tree and unicycle proof), and restrict both total source norms to at most E. The bound on each hol current derivative row is linear in the source norm (tree interpolation). For the difference of two h-fold hol wedges, telescope in the h slots, bounding the changed row by H_E ||Δλ||_1/E and all others by H_E. All remaining spatial/ratio majorants are source independent. The no-clipping version of C_E is at most C_E itself: in its Gaussian argument use the unrestricted conditional Gaussian mass, omit the ratio half-moment and any clipping factor; the stated integer bound contains only additional factors ≥1. This also covers the possible no-affine-amplitude chart, for which the Gaussian moment estimate is the same and affine integrals are absent. Thus the actual full label at any fixed supported profile width obeys

    |K_δ(λ+Δλ)−K_δ(λ)| ≤ (h/E) C_E ||Δλ||_1.

The same bound holds for its localized limit by taking δ→0. Complex directions are allowed by triangle inequality on tree currents. In the named k=2 case (E=23,h=11,C_E<10^293) impose the sum of the ℓ1 deviations of the three local compatible sources ≤10^-305, while δ/A≤10^-610. The induced total source deviation is no larger than the sum. The source perturbation error is <(11/23)10^-12 and the width error at the reference source <10^-12, far below the previous localized lower bound 1/67,184,640. Therefore the specified actual full physical amplitude is nonzero throughout this explicit compatible complex source neighborhood and finite-width chamber. No exact finite-width value or generic all-source nonvanishing is claimed.

The arithmetic replay check_multi_ear_asymptotic_source_robustness.py verifies the gamma factors and safety margins; the asymptotic and analytic continuity are proved above, not inferred from numerical fitting.
