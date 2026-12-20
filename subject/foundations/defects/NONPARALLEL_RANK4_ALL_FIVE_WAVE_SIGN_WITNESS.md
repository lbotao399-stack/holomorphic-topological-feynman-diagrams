# Exact finite all-five-wave witness in the e,d1-Neumann mixed graph

Use the original nonparallel rank-four graph and original inward lower-chain orientation, with **only e and d1 Neumann** (in particular a1 is D). This is the sourced-x assignment of the [sourced-x calculation](NONPARALLEL_RANK4_UNMATCHED_X_FINITE_SOURCED_WITNESS.md), now with **both formerly unsourced ears y,z independently sourced too**. The compatible profiles are
\[
F(u)=\cos(pu),\quad G(w)=\sin(qw),\quad H_x(x)=\sin(k_x x),\quad H_y(y)=\cos(k_y y),\quad H_z(z)=\cos(k_z z).
\]
At A>0 write \(P=Ap,\ Q=Aq,\ R_x=Ak_x,\ R_y=Ak_y,\ R_z=Ak_z\). For any real \(P,Q,R_y,R_z\) and \(R_x=n\pi,\ n\ge1\), the full period separates **exactly**:
\[
\boxed{K=\frac{\pi^2}{3}\cos P\,\sin Q\,\cos R_z\, U(R_y)\,I(R_x).}
\]
Here \(U\) is the usual even return transform and \(I\) the split-odd return moment. In particular the named pure waves
\[
(P,Q,R_x,R_y,R_z)=(\pi/3,\;\pi/2,\;\pi,\;\pi/4,\;2\pi/3)
\]
are five pairwise different nonzero site frequencies and satisfy the strict bound
\[
K\ \ge\ \pi^2 e^{-5\pi/4}/1536>0 .
\]
Changing only \(R_z\) to \(\pi/6\) gives a strictly negative amplitude, again with all five frequencies unequal and nonzero. No numeric search, limiting unsourced ear, or comparison to an atom supported at zero momentum is used for these signs.

## Original jointly removed lower groups

The switch-character rule already gives u,y,z even and w,x odd; the supplied wave projections therefore preserve the original physical image sum. All profiles are bounded, and the affine greedy exhaustion proves the actual joint cutoff limit for every fixed quintuple. The surviving group list is not assumed to factor merely by continuity from unsourced y,z; check the sourced profiles separately:

* **x singletons:** a1 puts x=A on its direct normal, hence kills its own unprotected singleton by \(H_x(A)=0\). d1 can be chosen normal-direct, leaving the D a1 parallel to D b and fixing the substituted F(u)H_x(u). This swap kills the group. The y/z cosine sources are unaffected by either operation.
* **y,z singletons:** each still contracts to an equal-label forward D parallel pair. The substituted cosine at A or at the corresponding junction is independent of the survivor label in the physical image sum. Its even parity, together with the other compatible projections, preserves the swap; no new q- or k-dependent exception appears.
* **b:** the x and y ears are independent rooted returns after contraction. The x profile is odd; its real split insertion wedges out against the outer hol return split, and its remaining weighted split is antisymmetric. The y return may now have nonconstant even split weight, but it belongs to the independent y slot and cannot supply an x split factor. Thus b remains zero.
* **e:** both forward parallel b,c are D after identifying u=w in the direct gauge. All three sourced ear coordinates are fixed by their exchange, as is the substituted F(u)G(u). This reverses time orientation and kills e.
* **c:** w is anchored, and the even sourced z return is independent. In the weighted x/y star, the fixed-u scalar after the e reflection gate remains odd: under \(u\mapsto-u,\ b\leftrightarrow e\), flip the two remaining x/y images, so all real weighted Gaussian means and centered first moments are unchanged. The two fold characters are that of d1 N and d2 D, with product -1. This works for the entire weighted star determinant, including both sourced real ear split alternatives, not only for its unsourced formula. Therefore the even F pairs to zero.
* **Total collapse, S1 and S2:** x is anchored to A in the compatible direct low cluster, giving the exact x node zero. In S1 the other high z profile does not change this zero even though the central swap is broken in this labeling.
* **S3:** x and z are the two outer returns. The low effective source involving an outer split is \(-3/2+s_z\), independent of \(s_x\). The sourced z return now has an even split weight, but again belongs only to its own bubble. The x odd-return integral integrates to zero independent of both the low source and the other return. The y cosine is anchored at A in this group and causes no change.
* **S4:** the unique surviving group, tracked below.

All absolute compact spectator exhaustions and the required symmetric swaps are justified by the affine theorem and the earlier weighted-return envelope, which is unaffected by bounded cosines/sines. These arguments make the sign a statement about the full amplitude, not a local facet model.

## S4: exact factorization with both outer returns sourced

The low S4 block has z anchored (hence \(\cos R_z\)), u and w anchor values \(\cos P,\sin Q\), and its signed low factor is the previously oriented \(+\pi(s_x+s_y)/3\). The original oriented two-outer-return factor was \(-\pi\); the reflected d1 image changes sign under its N label, giving \(+\pi\), while y stays D. These are the same inversion and hol complementary incidence signs as in the known S4 formula. The split slots of both outer bubbles must be filled by their hol split rows. Consequently the **real** split Gaussian moment on either sourced bubble wedges out; the remaining time coefficient is the Gaussian mean of its profile. At height A, after its elementary independent time integral, this gives weights
\[
W_x(s_x)=e^{-2|R_x|\sqrt{s_x(1-s_x)}}\sin((1-2s_x)R_x),
\quad
W_y(s_y)=e^{-2|R_y|\sqrt{s_y(1-s_y)}}\cos((1-2s_y)R_y).
\]
Because \(W_x\) is antisymmetric under \(s_x\mapsto1-s_x\), the \(s_y\) term of the low source drops and \(s_x\) can be replaced by \(s_x-1/2\). Thus
\[
\int_0^1\!\!\int_0^1(s_x+s_y)W_x W_y\,ds_xds_y=I(R_x)U(R_y)
\]
exactly. This split statement requires both sourced return weights, not an approximation by unsourced or mean phases. The \(s_x+s_y\) low hol source comes from its original effective terminal divergences; its derivatives in outer directions cannot replace any low fill slot in the actual low block degree. This shows why the two-wave product appears despite the shared low cluster.

Finally \(I(\pi)\le-e^{-\pi}/64\) by the earlier paired return check or the direct positive integrand on \(1/4\le x\le1/2\), while \(U(\pi/4)\ge \tfrac12 e^{-\pi/4}\), because both the split cosine lower bound \(1/2\) and damping lower bound \(e^{-\pi/4}\) hold throughout the unit split interval. With \(\cos P=1/2,\sin Q=1,\cos R_z=-1/2\), this proves the stated positive rigorous margin. The \(R_z=\pi/6\) contrast follows from the opposite sign of its cosine. No general off-node five-wave factorization is asserted, and these are normalized boundary periods, not a physical renormalized contact claim.


[Independent heat-time replay for the two strict signs](check_all_five_wave_sign_witness.py).
