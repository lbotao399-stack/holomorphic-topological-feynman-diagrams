# An unbounded nonpositive owner for the folded physical K5 regular score

Use the original regular contrast A-E, which has the sign of R_E-R_A. We prove a conditional sign after the exact site-permutation fold, not a separate sign for each original marked term or a sign of the full integral. Sort the axial coordinates s_L<=s_M<=s_R and write b_i=tanh(t_i), c_i=sech(t_i), where t_i is the true transverse Fermi height. The owner is

    b_L b_R <= 0,    b_M between b_L and b_R,    |b_M| <= min(|b_L|,|b_R|).

It is invariant under relabelling (by performing the sorting), simultaneous transverse reflection, and simultaneous axial reflection. It imposes no upper bound on either axial gap, the common axial center, absolute heights or transverse spread.

## Exact mark conversion on the original positive symmetric carrier

At the mark i let j,l be its other two sites. The opposite axial gap is d_i=|s_j-s_l| and opposite true geodesic distance is D_i. Use the exact folded E-A scores

    U_i=cosh(3d_i/2)-cosh[s_i-(s_j+s_l)/2] cosh d_i.

The original common centered per-site weight has P0P3 power 5/4 and a single P5 at each site. Restoring the distinguished original mark reduces its P0P3 power from 5/4 to one, giving sqrt(2) sqrt(cosh t_i). Its actual moving-edge multiplier is exp(D_i/2) J_k(exp(-2D_i)). The common phase exp[-(k+1)L] and true labelled geometric volume do not depend on the mark. Therefore the original exact orbit formula uses sqrt(2)/3 times the sum of the three marked scores, with B_i=sqrt(cosh t_i) exp(D_i/2) J_k(exp(-2D_i)). The overall physical constants are positive.

In the positive beta representation, extract the same factor 1/sqrt(c_L c_M c_R) from every B_i. The remaining mark kernel inside the original w integral is

    K_i(w)^2=(1-w^2) A_i+(1+w^2) G_i,
    A_i=cosh d_i-b_j b_l,
    G_i=sqrt[A_i^2-(c_j c_l)^2].

Indeed c_j c_l exp(D_i)=A_i+G_i and c_j c_l exp(-D_i)=A_i-G_i by the true Fermi distance formula, so K_i(w)^2 equals c_j c_l exp(D_i)(1-exp(-2D_i)w^2). Use its nonnegative square root and the same weight w^(2k) sqrt(1-w^2) for every mark. This is the original weighted fold, not a separately reweighted model. Eliminating the common axial boost S multiplies this expression by its exact positive T(v,b). Averaging simultaneous transverse reflection replaces T by [T(v,b)+T(v,-b)]/2; it leaves scores and kernels unchanged. Neither operation affects the conditional sign.

## Middle mark dominates the outer kernels

For either outer mark i and the other outer site l, compare the opposite edge to that for the middle mark M. The common endpoint is l and d_M>=d_i. On this owner,

    A_M-A_i=cosh d_M-cosh d_i+(b_M-b_i)b_l >= 0.

The last product is nonnegative because b_M is between the oppositely signed outer heights. Also |b_i|>=|b_M| gives c_i<=c_M. The subtracted squared term in G_M^2 is (c_i c_l)^2 and in G_i^2 is (c_M c_l)^2. Since A_M>=A_i>=0, it follows that G_M>=G_i. Consequently K_M(w)>=K_i(w) simultaneously for all 0<=w<=1. This argument uses the actual edges and does not require any approximation to J_k.

## Exact axial score inequality

Write the ordered adjacent gaps a=s_M-s_L, b=s_R-s_M. The middle score is nonnegative and obeys

    U_M >= [cosh(3(a+b)/2)-cosh((a+b)/2)]/2,

because its axial displacement from the other two sites' arithmetic mean is |a-b|/2 <= (a+b)/2. For either outer mark, its displacement from the other two's mean is at least d_i/2, giving

    U_i <= [cosh(3d_i/2)-cosh(d_i/2)]/2.

The function on the right is increasing in its gap, strictly for a positive gap. In particular U_M>=U_i for either outer and U_M>U_i if the ordered adjacent gaps are both strictly positive. At most one outer mark is strictly positive, since the outer mark opposite the smaller adjacent gap has displacement at least 3d_i/2 and nonpositive U_i. Write P for the sum of positive scores and N for the sum of magnitudes of negative scores. The previously verified exact axial balance is P>=2N for these same scores. Because P<=2U_M, we obtain U_M>=N, and strict inequality for two positive adjacent gaps: if an outer score is positive it is strictly smaller than U_M, and otherwise P=U_M>0.

Thus for every 0<=w<=1,

    sum_i U_i K_i(w) >= (U_M-N) K_M(w) >= 0.

For two positive adjacent gaps, D_M>=d_M>0 and K_M(w)>0, giving strict E-A positivity and therefore strict A-E negativity before every original common positive factor. This is a genuine conditional sign over all common axial centers and all modes, not a count of equally likely height orderings. No actual weighted fraction of the total mass or global sign is asserted.

## Convergence and boundary cases

For every fixed finite physical configuration with positive axial span, n=exp(-L)<1 and w in [0,1]. The all-weighted-mode sum inserts the single common factor sum_{k>=0}(k+1)^5 (n w^2)^k, uniformly convergent in w at that configuration. Thus it preserves the sign. On the full integrated owner, use the already proved positive absolute radial/placement majorants of the original signed score: their (k+1)^5-weighted mode bounds are summable in the tail, and each fixed mode is absolutely integrable. The folded integrands inherit this bound by summing and applying the same measure-preserving label permutations; multiplication by the invariant owner indicator does not increase their L1 norms. The exact log boost formula and the paired reflection can therefore be interchanged with the finite or infinite fold using the original absolute convergence. This requires no claim that the two separate unregularized all-mode traces converge.

All non-strict comparisons allow equal transverse heights, including zeros. If an outer height is zero the hypotheses force the middle height to be zero, and the preceding inequalities still apply. Coincident true edges can be handled by continuity of the square roots K_i and the finite-mode beta integrals. At tied axial coordinates the nonpositive conclusion holds by the non-strict algebra (or continuity under consistent sorting), but no general strictness is claimed. If all axial coordinates coincide every U_i is zero modewise; this avoids any separate evaluation of a singular generating factor at a fully coincident configuration. Values b_i=+/-1 are ideal boundaries outside the finite physical chart, not extra physical positions; the non-strict algebra persists when approached, and no finite nonzero limiting full weighted density is claimed.

No numerical debit follows without a matched positive measure bound on a global complement. This note establishes only the exact signed owner and its compatibility with the original fold.
