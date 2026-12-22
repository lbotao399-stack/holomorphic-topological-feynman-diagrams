# An unstripped physical seven-terminal half-power at σ=−1

Use the [seven-terminal signed cut and its Wick densities](HEIGHT_TREE_TERMINAL_PARITY_AND_TOP_FORMS.md). Fix distinct nonantipodal unmoved circle pins containing the origin in the interior of their hull, and let f(T)=Σ a_n T^n be the radial W-pushforward at T=|Z|²=0, assuming analytic there. A specific split-equilateral family satisfying this assumption is given below. Define ε=1+σ. The common √σ is an analytic nonzero factor at σ=−1 on either chosen local sheet; normalize by studying √σ C₇(σ). The physical stripped height factor for odd N7 is ℓ=−σ and is also nonzero there.

## Exact half-power compiler

Let q=1−T and D=1+σq. The complete normalized cut is the sum of terms
√σ ε^p ∂_σ^p [c σ^a q^b D^−7/2],
integrated against f(T)dT. The six rows (p,a,b,c) are
(0,−1/2,−1/2,15/8),
(1,1/2,−1/2,−15/4), (1,3/2,1/2,15/2),
(2,5/2,1/2,−5), (2,7/2,3/2,5/2),
(3,9/2,3/2,−1).
They follow directly from the four Wick densities and include all differentiated denominator channels. The integration outside a fixed small T interval is analytic in ε (the q=0 endpoint is integrable as in the general tree bound).

For each row and j=0,…,p derivatives on D, set H=a+1/2−p+j (a nonnegative integer, namely H) and b_j=b+j. The surviving monomial, before T integration, has prefactor
U=c binom(p,j) (a)_(p−j,falling) (−1)^(j+H) (7/2)_j
and equals U ε^p (1−ε)^H (1−T)^b_j D^−(7/2+j).
Expand f(T)(1−T)^b_j to degree three. Its T^n coefficient is B_n=Σ_{r=0}^n a_r(−1)^(n−r)binom(b_j,n−r). Upon T integration the local half-power contribution is
U B_n Beta(n+1,5/2+j−n) ε^(p+n−5/2−j) (1−ε)^(H−n−1).
The beta value is exactly n! divided by ∏_{i=0}^n(5/2+j−n+i). If the second beta argument is negative, this formula means the cutoff-independent half-power coefficient obtained by analytic continuation of the incomplete beta: subtract the leading large-t powers in T=εt/(1−ε) and the finite-cutoff upper-end terms are analytic at ε=0. No beta argument crosses an integer pole. Equivalently expand the polynomial in D−ε and integrate each half-integer power between ε and the fixed analytic upper limit. The T Taylor remainder of degree≥4 gives only analytic terms and an O(ε^3/2) nonanalytic contribution; this follows by ordinary cutoff rescaling with subtraction or by one extra Taylor term and uniform estimates.

To replay the first four half-power coefficients, for target e∈{−5/2,−3/2,−1/2,1/2}, set m=e−(p+n−5/2−j) and omit negative m. Multiply each displayed beta contribution by (−1)^m binom(H−n−1,m) and sum over the six rows, 0≤j≤p, 0≤n≤3. The exact coefficient table, columns a₀ through a₃, is
−5/2 : (0,0,0,0)
−3/2 : (0,0,0,0)
−1/2 : (0,0,0,0)
+1/2 : (0,1,32/3,−192/5).
Thus the first possible half-power after full cancellation is (a₁+(32/3)a₂−(192/5)a₃)√ε. Analytic contributions are not claimed to vanish.

## Exact nonzero configuration

Choose three equilateral groups of two unmoved circle pins each: direct-plus-path in each of the first two groups and two paths in the third. First coalesce within each group. Exact Dirichlet grouping gives aggregate shapes (2,2,1) and planar pushforward proportional to t₁t₂. Its normalized radial expansion has a₁/a₀=−1 and a₂=a₃=0: after centering, t_j=(1+L_j)/3 with |∇L_j|=2 and ∇L₁·∇L₂=−2, hence angular mean L₁L₂=−T. The half-power coefficient is exactly −a₀<0.

The conclusion persists for all sufficiently small splits to distinct nonantipodal pins. Near planar Z=0, the three-dimensional sections have eight vertices, indexed by the triples taking one pin from each group, also at the grouped limit. Each such triple stays strictly origin-containing, and all other triples remain disjoint from a neighborhood of the origin (possibly degenerate in their own groups at the limit). Consequently a fixed combinatorial triangulation of the fiber can be transported over this neighborhood and across a small split (e.g. pulling triangulation, no shape change of incidences). The ratios of each affine share to its reference value on a triangulation simplex are weighted averages of the nonzero ratios at its vertices, uniformly analytic and bounded away from zero; identically zero vertices stay zero. This proves analytic pushforward and continuity of the needed density coefficients by integration against the fixed reference weight, exactly as in the [six-terminal quadrilateral proof](SIX_TERMINAL_HEIGHT_TREE_INTERIOR_ORIGIN_BRANCH.md). The two direct pins are in different groups, so restoring their chord prefactor does not create a zero. Since both √σ and ℓ are nonzero at σ=−1, this is a genuine √(1+σ) branch in the actual unstripped signed height cut, not merely a normalized divergence or a rank result.
