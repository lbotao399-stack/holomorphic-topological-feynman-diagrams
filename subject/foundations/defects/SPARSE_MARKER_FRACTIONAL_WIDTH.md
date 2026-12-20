# Sharper explicit sparse-marker width by slot counting and fractional moments

> **Normalization audit:** Absolute prefactors of articulated assemblies are provisional pending a comparison between the original real Schwinger measure and the closed surrogate. Relative ratios and standalone blocks are separate. See the [index notice](../../../HT_EXACT_REDUCTIONS.md).


Retain the named rank-eleven graph, independent compatible complex source cones, and sparse profile family of MULTI_EAR_SPARSE_PROFILE_LOCALIZATION.md. Both marker profiles are even continuous, supported in [-δ,δ], equal to one at zero, and bounded by one in absolute value; the ten unshrunk profiles are even continuous, bounded by one in absolute value, and satisfy |g_v(0)|≥1/2. The same actual full inward lower chain is nonzero at every

    0<δ/A≤10^-255,

with finite-width error to its profile-weighted localized value <2·10^-11 uniformly on the earlier compatible source cone. This replaces 10^-610 for this sparse family, without changing its exact localization limit. The width is still highly conservative and not asserted near optimal. Arbitrary invisible bridge-source transfers remain allowed using the bounded representative.

## One-coordinate fractional clipping

Work after the joint Schwinger cutoff limit using the same affine chart exhaustion, and estimate the unwanted charts with a free marker as before. After real spatial extraction (there are n real coordinates here), the number of real time slots is h=E−n=n−1. If d affine differentials da_i are selected, 1≤d≤h, then exactly m=h−d ordinary ratio differentials dr_j are selected from the real edge forms. A no-affine chart is the total low collapse; for the present support it is incompatible or forbidden at the positive anchor, so needs no error bound.

At fixed amplitudes and ratios, condition the Gaussian on all real normalized pivots except the high pivot used by a free marker. As in the sparse profile proof its conditional Gaussian density is at most 2√(En), and the interval in that pivot has length at most 4(δ/A) a_p, even when its center depends on the other pivots. Thus its Gaussian mass is bounded by the full mass times min(1,8√(En)(δ/A) a_p). For θ=1−1/q with integer q≥2, use min(1,L)≤L^θ and upper-bound the constant to power θ by 8 ceil√(En). Bound a_p^θ by a_{i1}^θ times a product of retained ratios r_j^(-θ), using the initial affine step as in the previous proof. Each such ratio costs at most q under integration. There are at most E−1−d retained ratios altogether. With B the previous real Gaussian coercivity reciprocal, one distinguished affine moment costs at most

    ∫_0∞ a^θ exp(−a²/(4B)) da ≤ 2 sqrt B + 2 B,

using a^θ≤1+a. The other d−1 affine integrals cost at most 2 sqrt B each. Counting the number d before applying Gaussian moment bounds avoids assigning an affine factor to every ratio as if both were independently present.

## Real wedge columns rather than raw expansion

In a real chart v_i=P_i(r)y+c_i a_i, so a dy column of the real edge coefficient matrix has entries at most 2 in absolute value, an affine da_i column has its single possible entry c_i with magnitude at most 2, and a dr column has entries bounded by 2√n ||y|| (because each derivative of a coefficient of P_i is at most 2). For a fixed choice of d affine labels and m real dr labels, the real wedge coefficient is an E-by-E determinant after using all n dy columns. By column Hadamard its absolute value is at most

    (2 ceil√E)^n · 2^d · (2 ceil√(nE))^m · ||y||^m.

There are at most binom(E−1,d) binom(E−1,m) choices for these time labels; the first affine a_1 is fixed and irrelevant to the wedge. Counting disjointness more carefully is unnecessary. The remaining hol time labels are bounded by the previous hol factor binom(E−1,h) h! H_E^h. The degree m in y is exact in this estimate because each selected real dr comes from (dP_i)y, while dy and da_i columns carry no y. Absorb ||y||^m against the first e^(−Q/4), obtaining at most ceil√(2m)^m (take 0^0=1). Use the second Gaussian factor for affine decay and the last e^(−Q/2) for the conditioned Gaussian; its full real normalization is at most 3^n. This proves a uniform absolute bound without treating all E real slots as independent y factors or counting their determinant terms separately.

## Integer coefficient and rank-eleven threshold

Write c(x)=ceil sqrt(x), H_E=8 E h binom(E,h), B=3+8n(E−1). One sufficient integer prefactor for the error is

    K=2^E E! 2^h binom(E−1,h) h! H_E^h ·3^n·(8 c(En))·(2c(E))^n,
    A_d=binom(E−1,d) binom(E−1,h−d) ·2^d·(2c(nE))^(h−d)
        ·c(2(h−d))^(h−d) ·(2c(B))^(d−1)·(2c(B)+2B)
        ·q^(E−1−d),
    C_θ=K max_{1≤d≤h} A_d.

The 2^E E! overcounts all image and ordering charts, 2^h is the real heat conversion, and the marked-source choice can be made deterministically per discarded chart (no extra count of markers). The affine step has at most one nonzero Jacobian for each chosen real term; the step determinant and exact cutoff Heavisides are as already proved, so these wedge counts do not omit a geometric factor. Replacing every hol row bound by its true source-linear version gives error ≤C_θ (||λ||_1/E)^h (δ/A)^θ.

For E=23,n=12,h=11 and q=28 the integer replay check_sparse_marker_fractional_width.py gives B=2115, H_E=2736605872, maximizing d=1, and C_θ<10^234. With the bounded compatible source representative of BRIDGE_SOURCE_BROAD_LEAF_CONES.md, (||λ||_1/23)^11≤(24/23)^11<2. At δ/A≤10^-255 we have (δ/A)^(27/28)<10^-245, hence absolute error <2·10^-11. The exact localized lower bound on this sparse broad-profile cone is 2^-10·5·10^-8>2·10^-11. This proves the named finite-width nonvanishing above, with no simultaneous assertion about convergence rate in Schwinger epsilon and no new equality at a finite width.
