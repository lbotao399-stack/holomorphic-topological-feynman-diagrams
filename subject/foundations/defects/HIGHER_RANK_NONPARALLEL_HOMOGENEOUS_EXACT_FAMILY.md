# Exact higher-rank nonparallel two-junction benchmark at homogeneous anchor

Choose \(m\ge1\), \(p=2m\). The graph has fixed root r, junctions u,w, p degree-two vertices \(x_1,\ldots,x_p\) on distinct paths \(r\to x_i\to u\), and one degree-two z on \(r\to z\to w\). Its other edges are b:r→u, c:r→w, e:u→w. Use original order
\[
(b,a_1,d_1,\ldots,a_p,d_p,c,e,a_z,d_z)
\]
and spatial order \((u,w,x_1,\ldots,x_p,z)\) in each direction. All physical image labels are D. All integrated profile projections can be even: u has outdegree one and even total degree \(p+2\), w has outdegree zero and odd degree three, each ear has one in/out. The graph is coupled and nonparallel: deleting the root leaves both junctions connected by e and degrees \(p+2,3\) at two distinct vertices. It is not a product of graphs only joined at the root.

There are \(2p+5\) edges, \(p+3\) integrated spatial variables per direction and loop rank \(p+2=2m+2\), so the combined relative time degree is \(2p+4=E-1\). Put the fixed hol and real positions at zero (in particular **A=0**), no antiholomorphic sources, and hol divergences
\[
\lambda_i=1,\quad \lambda_z=1,\quad \lambda_u=1-p/2,\quad \lambda_w=-3/2.
\]
For constant profiles the jointly removed original inward period is
\[
\boxed{K_m=(-1)^m\frac{2^{\,2m+2}\pi^{m+1}}{3(2m+1)}.}
\]
This includes a new higher-rank nonparallel strict benchmark: **rank six**, m=2, K=+64π³/15. The same value holds with independent arbitrary fixed cosine waves at all free real sites, since in this homogeneous limit the profiles evaluate at zero. This does not claim the same value, or continuity of the amplitude, at positive anchor A.

## Joint removal and projective orientation

Every signed real channel has full integrated incidence rank by the rooted spanning tree containing b,c and all first-ear edges. At A=0 the affine corrections of AFFINE_GREEDY_RATIO_JOINT_LOWER_REMOVAL.md vanish identically. In each smallest-time ordering of a lower face, use the two opposite greedy bases and ratios \(r_i=\sqrt{t_i/t_{i+1}}\). Pivot heat coordinates are unconstrained real Gaussians; all other heat variables are polynomial ratio combinations and hol current derivatives are bounded on the closed cube. The Gaussian/polynomial bound and bounded even profiles dominate each oriented sector independently of both cutoffs. At every fixed interior ratio tuple all time coordinates shrink, so all inserted profiles evaluate at zero. This proves actual simultaneous \(\varepsilon\downarrow0,L\uparrow\infty\) convergence. It is not a declaration that an incomplete set of positive-height separated corners already sums to the full chain.

After taking the constant profile value, scale homogeneity lets us use the slice \(e=1\): radial time scaling with its corresponding spatial half-scaling annihilates the full time pushforward, which is therefore radially basic. This follows directly from the closed real heat form and homogeneous hol current solution. Mapping the summed inward minimum-time chain to \(e=1\) preserves its radial orientation because the Euler vector points **inward** at the minimum; the ratio domain exhausts as \(L/\varepsilon\to\infty\). The original e index is \(2p+2\) zero based (even), so the slice order is simply the original order with e omitted. The repository real form is recovered from the closed surrogate by \(2^{p+2}\), one factor for each extracted real time slot; fixed differentials are zero. This conversion is done in the original normalization, not inferred from Gaussian moments.

## Hol splits, covariance and signed orientation

Convolve each ear with total times \(X_1,\ldots,X_p,Z\) and splits \(s_i,s_z\). Choose hol cycles consisting of the p paths minus b, the z path minus c, and b+e-c, in that order. Each first row supplies its split slot with coefficient its total time; the residual row on the e=1 slice is \(h=-J_b\,db+J_c\,dc\). Its coefficients are linear in the splits at fixed totals. At finite projective ratio cutoff the split domains are individually symmetric in \(s\leftrightarrow1-s\), because the two original edge times of that ear are swapped. Hence the exact mean enters here without assuming independent uniform cuts. After exhausting the domains the splits range independently on \((0,1)\). The effective midpoint junction divergences are +1 and -1, by the prescribed lambda. Put
\[
P=1/b+\sum_i1/X_i,\qquad Q=1/c+1/Z,\qquad D=P+Q+PQ .
\]
The reduced hol prefactor after the split wedge is \(1/(bcD)\) by the tree determinant; its two h coefficients are \(Q/(bD),P/(cD)\). The real tree gauge makes b,c and first ear edges direct; at zero anchor each D-folded ear becomes \(-2P_{X_i}(u)\) or \(-2P_Z(w)\) in closed-surrogate form. The remaining e image carries D weight \(\sigma\).

For h_b (h supplies db), the real spatial slots are b and e. In base edge order \((b,X_1,\ldots,X_p,c,e,Z)\) their combined spatial/reorder sign, including the signs of the real time numerators, is \(\sigma\); D weight cancels it. The real polynomial is \(u^{2m}w^2\). For h_c those slots are c,e, their spatial/source extraction gives a minus after real time signs, and moving dc before the earlier b and p X times gives another minus. Here the image weight remains in the exponential difference, with polynomial \(u^{2m+1}w\). Both covariance moments therefore have the same base sign. In the positive e image the inverse covariance (without the factor two) is \(\begin{pmatrix}P+1&-1\\-1&Q+1\end{pmatrix}\). Gaussian Wick gives
\[
\begin{split}
\int u^{2m}w^2\,[e^{-Pu^2-Qw^2-(u-w)^2}+e^{-Pu^2-Qw^2-(u+w)^2}]\,du\,dw
&=\frac{\pi(2m-1)!!}{2^mD^{m+3/2}}
[(Q+1)^m(P+1)+2m(Q+1)^{m-1}],\\
\int u^{2m+1}w\,[e^{-Pu^2-Qw^2-(u-w)^2}-e^{-Pu^2-Qw^2-(u+w)^2}]\,du\,dw
&=\frac{\pi(2m+1)!!}{2^mD^{m+3/2}}(Q+1)^m .
\end{split}
\]

The remaining orientation can be computed exactly in the original edge order. The hol complementary index set consists of all p second-ear indices d_i, then e, then d_z. The cycle minor has determinant -1 (the last two slots are interchanged). Moving these rows to the end uses \(p(p-1)/2+2p+1\) inversions; the complementary signed incidence minor is -1 (b, the p first-ear edges, c, a_z, in that order, versus spatial order u,w,ears). Hence the original hol complementary sign is \((-1)^{m+1}\). Edge-major reordering into the two direction blocks has sign \((-1)^{E(E-1)/2}=+1\), and the hol-time-degree \(p+2\) crossing is even. Moving the interior spatial slots before all earlier effective factors in the real convolutions crosses \(p(p+1)/2+p+3\) positions. Moving the split slots first from the e-removed original time order crosses \(p(p+1)/2+p+2\) positions. Their product sign is -1, so the final signed factor is \((-1)^m\). The convolution's \(p+1\) negatives cancel the \(p+1\) D fold negatives. Including the absolute real normalization, convolution and folding gives \(2^{2p+3}/\pi\), while the \(p+2\) closed time slots supply \(2^{-(p+2)}\). This records the complete signed normalization; the positive rank-six value is not inferred by signing the rank-four result.

## Exact final conductance integral

Invert the remaining five-or-more base times. Group b and X's into P and c,Z into Q. The first Dirichlet shape sum is \(m+3/2\) and its beta multiplier is \(2^m\pi^m/(2m+1)!!\); the second has sum 2 and multiplier \(\pi/2\). After combining covariance factors the total scalar prefactor is
\[
(-1)^m\frac{2^{2m}\pi^{m+1}}{2m+1}.
\]
The remaining positive double integral has measure \(P^{m+1/2}Q\,dP\,dQ/D^{m+7/2}\), with numerator
\[
N_m=Q[(Q+1)^m(P+1)+2m(Q+1)^{m-1}]+(2m+1)P(Q+1)^m .
\]
For each of its terms integrate first in P using a Beta integral with \(D=Q+(1+Q)P\). The P-independent part contributes \(B(m+3/2,2)(2+4m/3)=4/[3(m+5/2)]\). The part linear in P contributes \(B(m+5/2,1)[4/3+2(2m+1)/3]=4(m+3/2)/[3(m+5/2)]\). Their sum is exactly \(4/3\), with each separately integrable on the whole positive quadrant. The prefactor above times \(4/3\) proves the stated benchmark. This evaluates the actual homogeneous boundary period, not a physical renormalized distribution or a conjectural extension to general positive height.

Replay the exact orientation determinants and both orders of Beta integration for ranks 4 through 14 with [the SymPy checker](check_higher_rank_nonparallel_homogeneous_exact_family.py).
