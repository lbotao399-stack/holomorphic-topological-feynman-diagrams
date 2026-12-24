# Two ordered localized Q-exact BV test legs: middle Ward boundary

Let d=[Q,·]_graded be the operator differential. For three consecutive propagator arms set A_i=∫_(ε_i)^(L_i)P_t dt (odd) and B_i=dA_i=H_(ε_i)−H_(L_i) (even), i=0,1,2. Let M=ad_g and N=ad_h be even multiplication by localized even color test primitives through the cubic BV bracket. Then X=dM=ad_(Qg) and Y=dN=ad_(Qh) are odd, closed operators. Keep the fixed kernel orientation x←w←v←y; compose operators in the displayed order.

The test-leg chain T=A0 X A1 Y A2 satisfies the exact finite-box identity
T = B0 M A1 Y A2 − A0 M B1 Y A2 − A0 M A1 Y B2 − d(A0 M A1 Y A2).
Here the middle endpoint term is the product −A0 M H_(ε1) Y A2 + A0 M H_(L1) Y A2. It is not one operator commutator or a Lie bracket of external profiles. This follows directly by the graded derivation law, including dY=0. Integrating by parts in the second exact leg instead gives
T = B0 X A1 N A2 + A0 X B1 N A2 − A0 X A1 N B2 − d(A0 X A1 N A2).
The two Ward completions differ by a d-exact piece; each separately makes the completed closed pairing vanish. Ordered end factors do not commute with nonconstant profiles. These statements are operator identities; further cancellation from additional cyclic orderings would require a separate graph sum.

## A strictly nonzero omitted middle term

In one real topological dimension let g=e^(−σu²)H and h=e^(−βu²)H for σ,β>0, with sl2 colors [H,E]=2E. Use the analytic closed right test α=u du⊗E. Then A2α=−Δ2 E with Δ2=L2−ε2, and B2α=0. The middle of the first Ward formula acts as
−A0 M B1 Y A2 α = −4Δ2∫_(ε0)^(L0) ∂_u H_t [e^(−σu²)(H_(ε1)−H_(L1)) h0']dt E,
where h0=e^(−βu²) is the scalar part of h. This sign follows from A0=−∂_u ∫H_t on one-forms, the negative A2 input, and two adjoint color factors of 2.

At u=0 define F(s,t)=[(1+4βs)(1+4σt)+4βt]^(-3/2). Completing the scalar Gaussian gives ∂_u H_t[e^(−σu²) H_s h0'](0)=−2β F(s,t). Hence the middle contribution at zero is exactly
8βΔ2∫_(ε0)^(L0)[F(ε1,t)−F(L1,t)]dt E,
strictly positive because F decreases strictly in s. Taking a nonnegative compact scalar dual bump in a sufficiently small neighborhood of zero and pairing in the E channel preserves strict positivity; this scalar dual test is closed. One may replace α with the compact closed test d[(u²/2)χ(u/R)E] without losing the strict positive pairing for sufficiently large R, by Gaussian dominated convergence at fixed cutoffs. The omitted middle term is therefore visible even between closed endpoint tests. It is not canceled by the algebraic exact term.

## Limits and collision terms

For smooth compact external profiles and compact tests on flat Euclidean space, finite upper cutoffs permit removal of every lower cutoff in these open-chain pairings. Derivatives may be placed on smooth inputs at time zero, H_ε→I in smooth norms on compact sets, and short-time A integrals converge. The middle lower heat endpoint becomes the literal fused multiplication product −A0 M Y A2 in the first formula (or +A0 X N A2 in the second), with no inverse time needed. Thus removing the regulator does not justify dropping the collision term. The fused product can vanish on a particular pairing, e.g. when the multiplication supports do not intersect, but is generically nonzero.

With those same compact localization and endpoint hypotheses the large-time arms also converge as tested kernels on flat R^D with D>0: each arm has compactly restricted endpoints due to adjacent profile multiplication or endpoint testing, a derivative heat kernel is O(t^(−D/2−1)) there, and each upper heat factor is O(t^(−D/2)). Therefore both cutoffs can be removed for this chain, with lower heat factors replaced by identities and upper factors by zero. A genuine loop trace, singular point insertion, noncompact tests, zero modes or a boundary of configuration space need separate analysis. In particular survival of this open regulated term is not a claim of a gauge anomaly or an undeformed dynamical bivalent interaction.
