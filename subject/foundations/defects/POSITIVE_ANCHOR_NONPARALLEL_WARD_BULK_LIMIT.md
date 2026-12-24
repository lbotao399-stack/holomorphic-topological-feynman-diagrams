# Joint removal of the positive-anchor Ward bulk for generic two-junction waves

Use the all-D nonparallel rank-four example with fixed \(A>0\) and junction cosines p,q; its three ear interiors are unsourced. This note proves a joint \((\varepsilon,L)\) limit for the **Ward bulk term** in finite-box Stokes, for \(pq(p-q)(p+q)\ne0\). It does not prove that the physical upper chain has a limit or vanishes. Thus it does not prove a full lower-chain limit.

## Exact conductance envelope

Convolve the three ears as before, now at positive A. Set \(B=1/b,C=1/c,E=1/e\), \(\xi=1/X,\eta=1/Y,\zeta=1/Z\), \(P=B+\xi+\eta,\ Q=C+\zeta,\ \Delta=PQ+E(P+Q)\). On the finite Ward bulk the split widths are symmetric at every fixed ear total, so the average effective hol divergences are precisely (1,-1). The filled split slots leave \((bce\Delta)^{-1}\) as the relative Gram prefactor and
\[
h_b=Q/(b\Delta),\quad h_c=P/(c\Delta),\quad h_e=-(P+Q)/(e\Delta).
\]
The real Ward derivative retains only one real spatial differential; its row must be the complement of its own selected hol time row, hence one of b,c,e. All other effective real slots are time slots. In each image channel the residuals are \(A-u,A-w,u-\sigma w\) on b,c,e and corresponding \(A\pm u,A\pm w\) on the ears. All Ward signs/weights, the cosine derivative prefactors, and the bounded split widths can be absorbed in the constants of the estimates below.

After changing to the six conductances, a scalar absolute majorant for an option with spatial row \(j=b,c,e\) is
\[
B^{1/2}C^{1/2}E^{1/2}\xi^{-1/2}\eta^{-1/2}\zeta^{-1/2}\,
\frac{L_j}{\Delta^2}
\prod_{i\ne j}|z_i|\,\exp(-\textstyle\sum_i g_i z_i^2),\qquad
(L_b,L_c,L_e)=(Q,P,P+Q).
\]
The extra conductance in \(h_j\) exactly compensates the use of the spatial factor rather than the time factor at j. This is a sum of absolute majorants of the original finite-cutoff scalar slots, not an estimate only after removing cutoffs. Time factors and their derivatives with respect to nonzero residuals are bounded by the same envelope with weakened Gaussians and the corresponding powers of the inverse differentiated residual. One can first integrate E and ignore its Gaussian, obtaining the beta bound
\[
\int_0^\infty \frac{E^{1/2}dE}{[PQ+E(P+Q)]^2}
=C(PQ)^{-1/2}(P+Q)^{-3/2}.
\]
When row e is a time slot retain its residual factor \(|u-\sigma w|\). If this residual is bounded away from zero, an alternative is to keep its Gaussian and use \(\Delta^{-2}\le(PQ)^{-2}\); this gives \(C_A(PQ)^{-2}\) where that lower bound is a fixed multiple of A.

## Compact-space integrability

We provide the details at possible residual coincidences. Write \(d_b=|A-u|,d_c=|A-w|\) and work on a fixed bounded u,w set. Segment residuals in the numerators are bounded there. Any unchanged ear factor \(\int_0^\infty g^{-1/2}|z|e^{-c g z^2}dg\) is bounded uniformly in z; its value at z=0 can be assigned on a null set. With the E beta bound, row e leaves \(P^{-1/2}Q^{-1/2}(P+Q)^{-1/2}\le P^{-3/4}Q^{-3/4}\). Allocate those powers to \(B,C\), which are both time slots in this option. This gives at worst \(C d_b^{-1/2}d_c^{-1/2}\), integrable.

For b spatial the residual conductance factor is \(P^{-1/2}Q^{1/2}(P+Q)^{-3/2}\). Distribute \((P+Q)^{-3/2}\) with exponents \(1/2\pm\vartheta,1\mp\vartheta\), e.g. \(\vartheta=1/8\). Allocate to \(B,C\) to get the two alternatives \(d_b^{-1+2\vartheta}d_c^{-1-2\vartheta}\) and \(d_b^{-1-2\vartheta}d_c^{-1+2\vartheta}\), times the retained \(|u-\sigma w|\). The c case is identical with base distribution \(1\pm\vartheta,1/2\mp\vartheta\). If one of \(d_b,d_c\) is bounded below, take the better exponent on the small one; if both are small and e is direct, \(|u-w|\le d_b+d_c\) makes the better estimate integrable: for \(d_b\le d_c\) use \(C d_b^{-1+2\vartheta}d_c^{-2\vartheta}\), and vice versa. If both are small and e is reflected, then \(|u+w|\gtrsim A\). Use the alternate Gaussian E bound for b spatial: its remaining factor is \(P^{-2}Q^{-1}\). Allocate P powers as \(B^{-5/4}\xi^{-3/8}\eta^{-3/8}\), and Q to \(C^{-1}\), obtaining only \(d_b^{-1/2}\) singularity. For c spatial interpolate the alternate \(P^{-1}Q^{-2}\) estimate with the beta estimate \(P^{-1}Q^{-1/2}\) in this neighborhood; their positive geometric mixture with beta weight 1/3 is \(P^{-1}Q^{-3/2}\). Allocate to \(B^{-1}C^{-5/4}\zeta^{-1/4}\), yielding at worst \(d_c^{-1/2}\). These cases cover the compact plane. No cutoff-dependent spatial strip is excluded here. Compact spatial/time convergence for the joint cutoffs follows by absolute time integration and dominated convergence on spatial compact sets; admissible split integrals tend to their full widths.

## Far uniform tail after the two phase integrations

Write \(U=1+|u|,\ W=1+|w|\); once the respective variable is outside a fixed compact interval, all its anchor-path residuals are of that order. If both U,W are large, group the three u conductances into P with power \(P^{3/2}\) and the two w conductances into Q with \(Q^1\) after angular shape integration. The E beta factor gives the following post-group rational factors before inserting \(e^{-c(PU^2+QW^2)}\):
\[
b:\frac{P Q^{3/2}}{(P+Q)^{3/2}},\qquad
c:\frac{P^2Q^{1/2}}{(P+Q)^{3/2}},\qquad
e:\frac{P Q^{1/2}}{(P+Q)^{1/2}} .
\]
The corresponding products of residual sizes are bounded by \(U^2W^2(U+W),\,U^3W(U+W),\,U^3W^2\). For comparable U,W, homogeneous integration in P,Q directly yields \(C/\max(U,W)\). For \(U\ge W\) use \(P+Q\ge Q\) in b,e and \((P+Q)^{-3/2}\le P^{-1/4}Q^{-5/4}\) in c. The resulting bounds are respectively \(U^{-1}, U^{-3/2}W^{1/2}, U^{-1}\). For \(W\ge U\) use \(P+Q\ge P\) throughout, giving \(UW^{-2},W^{-1},W^{-1}\). These prove the same radial tail.

If U is large and w is bounded, the same estimates on the P group apply, and for Q allocate the inverse conductance powers instead to individual times: for b,e use \(Q^{-1}\le C^{-1}\) and both w slots are time factors. For c use the same P/Q interpolation with Q exponent \(-7/4\), allocate to \(C^{-11/8}\zeta^{-3/8}\). This gives at most \(d_c^{-1/4}\) singularity, since Z is still a time slot, and U decay at least \(U^{-1}\). If W is large and u bounded, use the symmetric cases of the independent-time allocations: b has \(P^{-2}\) with \(B^{-5/4}\xi^{-3/8}\eta^{-3/8}\) and gives at most \(d_b^{-1/2}\), while c,e have \(P^{-1}\le B^{-1}\) and no singularity. W decay is at least \(W^{-1}\). Singular exponents here are integrable across the compact small-coordinate intervals.

Now expand the two cosine source factors and their derivatives into finitely many signed exponentials. On the u-dominant and w-dominant cones use respectively \(\partial_u\) and \(\partial_w\), so the potentially small other hub's residuals are untouched and the cross-edge residual is large. In the comparable cone near \(u=\sigma w\) use \(\sigma\partial_u+\partial_w\), which kills the potentially small cross-edge residual while all anchor-edge residuals are large. On the complementary comparable cone the cross-edge residual is also large; use \(\partial_u\). The corresponding phase divisors are bounded away from zero exactly under the stated nonresonance assumption on p,q, uniformly on compact subregions of it. Introduce smooth homogeneous cone partitions and a smooth outer spatial mask for radius \(\ge M\). They have directional derivative cost one inverse radius per order. In any chosen direction the differentiated heat residuals are large, so two directional integrations by parts give an additional factor \(C/\max(U,W)^2\) relative to the preceding estimates. Do this first at finite time boxes, where all spatial boundary terms vanish by the Gaussian. Thus the total high spatial tail of the **oscillatory** bulk, uniformly in \(\varepsilon,L\), is \(O(1/M)\); integrable axis singularities do not change this because they live in bounded-width strips. This makes the resulting bulk limit independent of the smooth spatial exhaustion and verifies joint time cutoff removal at the generic fixed frequencies.

This calculation does not assert positive bulk density, absolute spatial integrability of the unoscillated envelope, or continuity on \(p=0,q=0,p=\pm q\). Most importantly, the upper-chain flux in finite-box Stokes is an additional term; neither the bulk limit nor the separated singleton/corner values alone control it.


## Explicit signed formula when the upper limit vanishes

To state the exact signed Ward representation in the time order of the period note, let \(c_p(u)=\cos(pu),c_q(w)=\cos(qw)\). Use effective order \(I_0=(b,X,Y,c,e,Z)\), the actual residuals \(z_b=A-u,\ z_c=A-w,\ z_e=u-\sigma w\), and write \(F_X,F_Y,F_Z\) here for the folded time factors \(F_X(A-u)-F_X(A+u)\), \(F_Y(A-u)-F_Y(A+u)\), \(F_Z(A-w)-F_Z(A+w)\), respectively. The other F and D factors have their literal named residuals. Define
\[
\begin{split}
\Gamma_b &= h_b\,c_p c'_q,\\
\Gamma_c &=-h_c\,c'_p c_q,\\
\Gamma_e &=-h_e(\sigma c'_p c_q+c_p c'_q).
\end{split}
\]
Using the proved upper theorem, the jointly removed lower result at the generic frequencies equals
\[
-\frac1{2\pi}\sum_{\sigma=\pm1}\sigma
\int_{\mathbb R^2}\int_{(0,\infty)^6}
\frac{\sum_{j=b,c,e}\Gamma_j D_j\prod_{i\in I_0\setminus\{j\}}F_i}
{bce\,\Delta}\, d{\bf t}\,du\,dw .
\]
Interpret it by the compact absolute time integrals and the far oscillatory exhaustion just proved, not as an absolute integral over all u,w.

For the sign audit, in the convolved effective real form write
\(du\,dw\,\beta+dw\,\gamma_u+du\,\gamma_w+\cdots\). Closedness gives \(d_t\beta=-\partial_u\gamma_u+\partial_w\gamma_w\), hence integration against the profiles yields \(c'_p c_q\gamma_u-c_p c'_q\gamma_w\). In the singleton spatial slot j, moving its differential to the front and inserting the complementary hol time slot j back into the ordered time volume contribute the same sign, which cancels. The remaining five real time slots contribute \((-1/2)^5\). The ear convolutions produce real normalization \(-16/\pi\): path interiors cross \(1+2+5\) earlier factors, the two junctions cross three interiors each, and all three exact convolutions carry their common negative sign. Fixed central b,c representatives are not reoriented in this formula. The three split coordinates move first with \(1+2+5\) swaps in the complete bulk time order, even, and the hol complementary incidence sign is \(+1\). Finally inward lower equals upper minus the bulk. This gives the displayed prefactor and the three incidence derivatives.
