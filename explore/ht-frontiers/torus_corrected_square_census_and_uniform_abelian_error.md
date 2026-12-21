# Corrected ordinary-square shell mass and a uniform artificial Laplace law

For the ordinary square Gram Q=I, every occupied reciprocal shell has positive leading physical-minus-real-lateral-average coefficient after exact subtraction of shorter shells. Square N use the vertical lower power ρ^(3/2), and are **not** in the mass below. For any nonsquare occupied N, write its leading coefficient at power ρ^(5/2) as a_N=(π/4)N^−1/4 S_N. Then for all real X≥1,
`
M(X)=Σ_{N≤X, N nonsquare} a_N = (π³/27) X^(5/4) + O(X^(3/4)),
`
with an absolute error constant <600. The negative coefficient mass is exactly zero. Unlike the previous withdrawn rare-negative claim, no exception at N=5m² remains.

## Sign and quantitative counting proof

For each positive p,n with N=p²+n², the corrected complete rectangular orbital coefficient is
`S=(4/27)[15N/p²+80−156p²/N]`.
This includes the previous apparent p=2n ‘resonance’. If p≠n its sum with the swapped orbit is (20/9)N(p^−2+n^−2)+16/27>0. If p=n the one unpaired orbit is 128/27>0. For nonsquare N there are no axial pairs, so this proves the claim without counting which lattice norms are occupied.

Let U(X) be the unweighted sum of S over all positive p,n with p²+n²≤X, including square N. Swapping p,n reduces it to
`U(X)=(4/27)[17#positive points+15 Σ n²/p²]`.
For T≥0, |Σ_(n≤T)n²−T³/3|≤4T²: compare with both neighboring integrals, treating T<1 directly. For T=√(X−p²), this costs ≤4X ζ(2) when summing over p with 1/p² weights. Also
`0≤ X^(3/2)−(X−p²)^(3/2) ≤ (3/2)√X p²`,
so replacing the truncated inner cubic costs ≤X/2 after the 1/3 and the sum over p. The omitted p>√X tail costs at most (2/3)X, using Σ_(p>√X)p^−2≤1/floor√X≤2/√X. The resulting unweighted asymptotic is
`U(X) = (10π²/81)X^(3/2)+E(X),  |E(X)|<24X;`
we used ζ(2)<2 and #positive points≤X. Remove the square-norm points: for each p>0, (m−n)(m+n)=p² gives at most τ(p²) choices. The coefficient bound |S|≤38 X/p² costs at most 38X Σ τ(p²)/p²<304X, since the Euler product gives ζ(2)^3/ζ(4)<8. Hence the nonsquare unweighted error is ≤328X, uniformly for all X≥1. Partial summation with N^−1/4 multiplies the leading constant by 6/5 and converts the error to ≤(π/4)·328·(4/3) X^(3/4) plus the harmless lower-end leading constant (the sum starts above N=1). This is <600X^(3/4) as asserted. Neither the proof nor the coefficient normalization depends on an asymptotic theorem for the occupancy count. If needed, classical Landau concerns occupancy only, not the mass here.

As a consequence the normalized positive mass of N≤tX among N≤X is t^(5/4)+O(X^−1/2), uniformly 0≤t≤1 (tX<1 contributes only O(X^−5/4)). This is a statement about separately defined fixed-shell leading coefficients and not a uniform large-shell expansion of the physical graph at fixed ρ.

## Artificial Laplace parameter and improved Mellin strip

Put R=√N and let A(R)=Σ_(√N≤R,nonsquare) a_N. The exact bound above is A(R)=cR^(5/2)+O(R^(3/2)), c=π³/27, with A(R)=0 for R<1. For s>0 define the artificial coefficient census Z(s)=Σ a_N exp(−s√N). Stieltjes integration by parts, justified by the proven polynomial growth, gives
`Z(s)=s∫_0∞ A(R)e^−sR dR = cΓ(7/2)s^−5/2 + O(s^−3/2)`
as s↓0. Under this normalized positive measure the random variable s√N tends to Gamma(shape 5/2, scale 1), with a uniform CDF error O(s). Indeed the truncated Stieltjes-by-parts error up to t/s is bounded by the boundary e^−t·O((t/s)^(3/2)) plus the integral of e^−z·O((z/s)^(3/2)); the same O(s^−3/2) bound is uniform t≥0, and the denominator is of order s^−5/2. There is no companion negative measure. The Dirichlet–Mellin function Σ a_N (√N)^−z, originally absolutely convergent for Re z>5/2, has meromorphic continuation to Re z>3/2 with sole simple pole at z=5/2 of residue (5/2)c: use z∫_1∞ A(R)R^−z−1 dR and subtract cR^(5/2). This improved half-plane follows from the sharper post-erratum counting error. No relation to the physically opposite limit s=2π/ρ→∞ is asserted.

