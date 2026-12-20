# Mixed two-block three-wave formula with a nonconstant z profile

Use the two distinct labels B,C of NONPARALLEL_RANK4_EXACT_MIXED_TWO_BLOCK.md, also interpreted numerically as -1 for D and +1 for N. The x,y ears are unsourced. Let F,G be bounded continuous compatible profiles at u,w and source z with \(\cos(kz)\). Set \(R=Ak\). The exactly exhausted full normalized period is
\[
K=\pi^2 F(A)G(A)[-4\cos R/9+2U(R)/3]+E ,
\]
where the e singleton is the following three-dimensional absolutely convergent scalar. For \(\tau=\pm1\) put \(d_\tau=A-\tau u,\ D_\tau=d_\tau^2+h,\ m_\tau=(1-v)A+v\tau u,\ w_C(+1)=1,\ w_C(-1)=C\). Define
\[
L_B=d_+/\sqrt{D_+}+B d_-/\sqrt{D_-},\qquad
T_C=\sum_\tau w_C(\tau)\,d_\tau D_\tau^{-1/2}\cos(km_\tau)e^{-|k|\sqrt{v(1-v)D_\tau}},
\]
\[
J_C=\sum_\tau w_C(\tau)\,\frac{k}{2\sqrt{D_\tau}}\sin(km_\tau)e^{-|k|\sqrt{v(1-v)D_\tau}},\quad
\ell=v-\tfrac12.
\]
Then
\[
\boxed{E=-\frac{C A\pi^2}{2}\int_{\mathbb R}\!du\int_0^\infty\!dh\int_0^1\!dv\
\frac{F(u)G(u)L_B^2}{(D_+D_-)^{3/2}}
\left[h\ell T_C-\frac{h^2}{2}(\ell^2+\tfrac16)J_C\right].}
\]
This reduction includes the term from the real z split differential. In particular it is not the formula obtained by naively assigning the hol z split its midpoint before real extraction.

## Quotient, orientation and determinant

Use a normal-adapted spanning tree containing b,e and the first edges of all three ears. On the e singleton, the real normal \(d(u-w)\) identifies \(w=u\). The remaining central edges b,c are both forward from the root to u. Let \(X,Y,Z\) denote path totals and \(s,t,v\) first-edge fractions. The conductance sum is \(g=1/b+1/c+1/X+1/Y+1/Z\). The hol effective source and numerator are \(\lambda=s+t+v-3/2,\ \phi=\lambda/g\). The three split rows can be taken as \(Xds+\phi(dX/X-db/b),Ydt+\phi(dY/Y-db/b),Zdv+\phi(dZ/Z-db/b)\), followed by \(\phi(db/b-dc/c)\). Indeed original z path compares to c; adding the last row to that row up to its sign changes its comparison to b without changing the wedge. The denominator is \(M=bcXYZg\).

The residual real factors, in their original effective order, are \(P_b(A-u),P_X(d_{\tau_x}),P_Y(d_{\tau_y}),P_c(d_\sigma),Q_z^\tau\). For z, \(Q_z^\tau=C_zP_Z(d_\tau)+K_z\,dv\), with \(C_z=\mathbb E[\cos(k(m_\tau+\delta))]\), \(K_z=D_Z(d_\tau)\mathbb E[\delta\cos(k(m_\tau+\delta))]/(2v(1-v))\); here \(D_Z(d)=Z^{-1/2}e^{-d^2/Z}\). The analogous real X,Y split terms vanish because their profiles are constant. In split-first order \((s,t,v,b,X,Y,c,Z)\), the hol wedge times the real u contraction has coefficient
\[
-\frac{A(1-\sigma)D_b(A-u)D_c(d_\sigma)\phi}{16bcM}
\,XF_X(d_{\tau_x})\,YF_Y(d_{\tau_y})
\left[Z C_zF_Z(d_\tau)+\frac{2\phi K_z}{Z}\right],
\]
where \(F_T(d)=dD_T(d)/T\); the product of image weights is not shown. The minus in this determinant is included explicitly. To check it, order columns \((du,ds,dt,dv,db,dX,dY,dc,dZ)\), put the four hol rows first, then the five real rows in the listed physical order. The two central spatial alternatives have difference \(d_\sigma-\sigma(A-u)=A(1-\sigma)\). Expanding by the z real slot yields the ordinary and real-split terms with the same displayed minus; the checker expands this determinant symbolically for each of the sixteen sign alternatives. Only \(\sigma=-1\) survives and gives the BC weight C.

The e edge has zero-based index six. Extracting its normal \(-dw\) past six preceding real factors and moving w after u gives sign +, which equals its inward normal sign. The residual real edge order is \((b,a_1,d_1,a_2,d_2,c,a_3,d_3)\). The three convolution and spatial-order signs give \(-(\sqrt\pi)^3\), as in the c singleton computation, before reversing any edge. No residual edge reversal is needed here. With the real normalization \(16\pi^{-2}\) after the e normal Gaussian, the common factor is \(-16/\sqrt\pi\). Moving the three split slots first costs \((-1)^{1+2+4}=-1\). The hol complementary incidence sign remains + in the same original cycle basis. Thus the net multiplication of the displayed split-first determinant is \(+16/\sqrt\pi\).

Integrate s,t before the Laplace reduction: \(\mathbb E[\lambda]=\ell,\ \mathbb E[\lambda^2]=\ell^2+1/6\). The ordinary term uses \(g^{-2}\), the real-split term \(g^{-3}\), since \(2K_z/Z=-D_Z(d_\tau)(k/2)e^{-k^2Zv(1-v)/4}\sin(km_\tau)\). Their Laplace weights are h and \(h^2/2\). The two central transforms give \(\Gamma(3/2)^2/(D_+D_-)^{3/2}\), and the three ear transforms give \((\sqrt\pi)^3\). Combining this with the common sign and normalization gives \(-CA\pi^2/2\), proving the box.

## The other corner groups and cutoff control

The odd F still kills c: z is its independent return bubble, while the u density from the two identical-label x/y ears is even. The parallel swap zeros all persist with z sourced: when a z segment is collapsed it substitutes the same \(\cos(kA)\) or \(\cos(kw)\) before the spectator swap; b and S1 fix the uncontracted z profile. In S2,S3 the outer N/D pair of returns supplies the relative sign - and one U(R); the split weight for z is even under interchanging its two time halves, so its averaged low-source multiplier is unchanged. In S4 and total collapse z is anchored at A. These groups give the non-E terms in the full formula. All groups are the actual joint-exhaustion groups; there are no extra large-spectator contributions by the affine-ratio theorem.

For clarity at fixed A rescale to A=1 and put \(\kappa=|R|\le1\). At bounded u and bounded h, the possibly vanishing one of \(D_\pm\) gives integrable worst h powers \(h^{-1/2}\) and \(h^0\) in the two bracket terms. The ordinary integrated split factor permits the exact replacement \(\cos(km_\tau)\mapsto\cos(km_\tau)-1\) because \(\ell\) is antisymmetric and the damping is split-symmetric. Near the anchors this replacement costs \(O(\kappa^2)\); the sine factor also costs \(O(\kappa^2)\) after the exterior k. For large \(W=u^2+h\), or more uniformly \(W=1+u^2+h\) outside these anchor neighborhoods, \(D_\pm\asymp W\), \(L_B\) is bounded, and the ordinary term is bounded by \(C hW^{-3}\min(1,\kappa^2 W)\). Integrating in h then u gives \(O(\kappa)\): compare \(W^{-2}\min(1,\kappa^2W)\) in the variables \(u\in\mathbb R,\sqrt h\in[0,\infty)\), whose radial measure has order \(r^2dr\). The split-damped sine term is bounded after v integration by \(C h^2 W^{-7/2}\kappa\min(1,\kappa\sqrt W)/(1+\kappa^2 W)\), from the elementary square-root endpoint bound. The same radial estimate gives \(O(\kappa)\), including tails beyond \(r=1/\kappa\). These estimates prove absolute existence and
\[
|E|\le C\|F\|_\infty\|G\|_\infty |R|\qquad(|R|\le1)
\]
at fixed height, in fact with dimensionless C after rescaling. If B=N, the ordinary fold sum satisfies \(|L_B|\le C/\sqrt W\) outside shifted-anchor neighborhoods by the mean value theorem in A. Its square gives an extra \(W^{-1}\) in both estimates. Then dominated convergence after division by \(R^2\) yields a finite quadratic coefficient, since \(R^{-2}(\cos(km)-1)\to-m^2/(2A^2)\) and \(R^{-2}k\sin(km)\to m/A^2\). In particular E is O(R²) for B=N. This improves the general continuity statement and separates the two choices of mixed assignment.

At k=0 E is zero by split antisymmetry and the boxed three-wave formula reduces exactly to the earlier \(2\pi^2F(A)G(A)/9\). Keeping its nonzero two-frequency benchmark and taking sufficiently small nonzero k gives a genuinely three-site nonzero regime, without claiming a specified numerical k bound. For B=N,C=D the analytic first correction of E is at worst quadratic, so the full z waveform has leading \(-(\pi^3/6)F(A)G(A)|R|\) cusp from the single return factor U, nonzero at the two-axis benchmark. At A=0 the odd compatible F vanishes at zero and the homogeneous ratio chart gives zero; no physical renormalization claim is made.
