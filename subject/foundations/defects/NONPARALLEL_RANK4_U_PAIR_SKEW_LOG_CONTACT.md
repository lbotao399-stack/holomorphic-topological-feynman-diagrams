# Transverse logarithmic contact and an exact real-source bump in a new mixed labeling

Use the same original nonparallel rank-four graph, hol divergences and normalized inward orientation as NONPARALLEL_RANK4_ALL_UNSOURCED_EAR_LABEL_CLASSIFICATION.md. Choose **b,c and both z-ear segments Neumann**, and e and both x/y ears Dirichlet. This is neither the c-only/z-only w-pair geometry nor an opposite block. All ears are unsourced. The compatible F(u) is odd and G(w) even. Let G be fixed nonnegative, nonzero, continuous, compactly supported away from \(w=\pm A\), e.g. in \(2A\le |w|\le3A\).

The two transverse u-ear segment pairs, not the w pair, now control the real-source contact. At u near \(A>0\), each transverse pair's locally integrated u density has a **skew logarithmic contact** in addition to its even cusp:
\[
\boxed{\mathcal U_G(u)=S_0+S_1 d+C_{\rm skew}\,d\log|d|
+C_{\rm even}|d|+O\big(d^2(1+|\log|d||)\big),\quad d=u-A ,}
\]
\[
C_{\rm skew}=-\frac{\pi^2}{16A^2}\int H_{+,A}(w)G(w)\,dw<0,\qquad
C_{\rm even}=-\frac{\pi^2}{8A^2}\int H_{+,A}(w)G(w)\,dw.
\]
Here \(H_{+,A}\) is the positive N fold explicitly evaluated in NONPARALLEL_RANK4_H_ELEMENTARY_DENSITY_AND_TRANSFORM_CONSTANTS.md. These coefficients come from **different surviving image alternatives**; they are not inferred from a w-pair contact under relabeling.

## Exact conductance reduction of the transverse primitive

Use the orientation and forced reflected surviving L of the x-pair from the general classification. Denote the labels by \(X_0,Y_0,Z_0,e_0\) as there. Temporarily retain these four signs. After contracting the x segments and combining opposite inward signs, write conductances \(P=g_b+g_L+g_Y,\ Q_c=g_c+g_Z,\ j=g_e,\ S=Q_c+j,\ \beta=Q_c j/S\), \(\Delta=S(P+\beta)\). The residuals are
\[
z_b=A-u,\quad z_L=A+u,\quad z_Y=A-\sigma_y u,\quad z_c=A-w,\quad
z_e=u-\sigma_e w,\quad z_Z=A-\sigma_z w .
\]
Put \(D_e=z_e-\sigma_e z_c=u-\sigma_e A\). In the x-pair four-slot determinant, the full coefficient after the reflected-L gate is
\[
-\frac{D_e}{S^2(P+\beta)^2}+
\frac{2\,(\beta D_e+\sigma_e Q_c z_c)}{S^2(P+\beta)^3}
\]
times \(z_Yz_Z\), the real exponential and the conductance shape densities. This follows from
\(B_u/\Delta=-(P-\beta)/[S^2(P+\beta)^3]\) and \(A_u/\Delta=2Q_c/[S^2(P+\beta)^3]\), i.e. it uses the exact u-source derivative, not the w derivative. The original common prefactor remains \(2A X_0/\pi\), and the surviving image weights for Y,Z,e are \(w_{Y_0}(\sigma_y),w_{Z_0}(\sigma_z),w_{e_0}(\sigma_e)\). The four direct/reflect scalar alternatives and inward signs are those checked in the general classification. In particular the high-level topology here is a *pair* of singletons with their original opposite inward normals, not an elementary one-edge Ward term.

## Direct Y image: a logarithm instead of a second square-root fold

If \(\sigma_y=+1\), b and Y have the same residual \(-d\); fuse their conductances with shapes 3/2 and 1/2. The aggregate has shape two and multiplier \(B(3/2,1/2)=\pi/2\). Set \(\Lambda=g_L+\beta\); the two remaining one-variable time integrals become
\[
J_m(d,\Lambda)=\int_0^\infty\frac{c\,e^{-d^2c}}{(c+\Lambda)^m}dc,\qquad
J_2=(1+x)e^x E_1(x)-1,\quad x=\Lambda d^2,
\]
and
\[
J_2=-2\log|d|-\log\Lambda-\gamma-1+O\!\left(x(1+|\log x|)\right),\qquad
J_3=(2\Lambda)^{-1}+O\!\left(d^2(1+|\log x|)\right).
\]
The identity follows by writing \(c/(c+\Lambda)^2=(c+\Lambda)^{-1}-\Lambda(c+\Lambda)^{-2}\). The J2 asymptotic uses the convergent small-argument \(E_1\) expansion; the indicated bound extends to all x≥1 (the defining integral is bounded there, and the logarithmic terms lie under the stated bound). For J3 use the difference bound \(|e^{-xc}-1|\le\min(xc,1)\) in the dimensionless integration to obtain the stated uniform estimate. These are real positive-integral identities, no complex regulator ambiguity.

Since \(z_Y=-d\) in this image, the logarithm contributes a **signed** \(d\log|d|\). In its coefficient the direct e image vanishes, because \(D_e=d\) there. The reflected e image has \(D_e=2A+d\), and its label multiplier is \(e_0\). At d=0 the L integration is Gamma(3/2) at rate \(4A^2\), giving \(\sqrt\pi/(16A^3)\); the remaining c,Z,e Laplace integral with \(S^{-2}\) and \(z_Z\) is \(\pi^{3/2}(\int H_{Z_0,A}G)/(4A)\), with its original signed image on Z. Multiplying original prefactor, fused Beta, affine minus signs and reflected weights gives
\[
C_{\rm skew}=-X_0e_0\,\frac{\pi^2}{16A^2}\int H_{Z_0,A} G .
\]
The plus image weight on Y is one regardless of its physical label, so \(Y_0\) does not enter this coefficient.

## Reflected Y image: the distinct even cusp

If \(\sigma_y=-1\), the b residual alone is d and its shape remains 3/2. Set \(\Lambda=g_L+g_Y+\beta\), so these same two pieces reduce to \(I_m(d,\Lambda)=\int c^{1/2}e^{-d^2c}/(c+\Lambda)^m dc\) from the w cusp proof. The only first-order nonanalytic term is \(I_2=\pi/(2\sqrt\Lambda)-2\sqrt\pi|d|+O(d^2\sqrt\Lambda)\). The reflected e remains the sole contribution of the first-order cusp, as \(D_e=0\) at d=0 in its direct image. Now Y is reflected at u=A, so \(z_Y=2A\) and its independent conductance integral with the shape \(1/2\), including \(z_Y\), is \(\sqrt\pi\), times the label \(Y_0\). Adding the same L integral and c,Z,e H scalar gives exactly
\[
C_{\rm even}=X_0 e_0 Y_0\,\frac{\pi^2}{8A^2}\int H_{Z_0,A}G .
\]
There is no \(d\log|d|\) from this image. For the declared labeling \(X_0=Y_0=e_0=-1,\ Z_0=+1\), both constants specialize to those in the box.

## Validity of the local integrated expansions

After b (or pooled b,Y) is exactly integrated, G's separated compact support gives uniform positive lower bounds on all residual moduli of c,Z,e for u sufficiently close to A, for both signs. L always has residual \(A+u\) there. In the reflected Y case its residual also stays bounded away from zero. Thus every remaining Gaussian radial moment of positive order is controlled by a fixed exponential in total conductance; coefficients and derivatives of the smooth residuals have bounded position factors on this chart. Near zero conductance \(Q_c,j\) have shapes 2 and 3/2, \(S^{-2}\) costs two powers of their sum; L has shape 3/2, and the reflected Y shape is 1/2. For the direct fused expansion \(\Lambda=g_L+\beta\ge g_L\), so the \(1/\Lambda\), logarithmic terms, and remainder multipliers are integrable. For the reflected expansion \(\Lambda\ge g_L+g_Y\) of combined shape two, permitting even its \(\Lambda^{-3/2}\) factor. Positive powers of \(\Lambda\) cost only Gaussian moments. These prove dominated integration of the given remainders and the smooth constant/linear parts; products of smooth residuals with \(d\log|d|\) or \(|d|\) give at worst \(O(d^2(1+|\log|d||))\). Support separation is important: no assertion is made about simultaneous w≈±A or its additional geometric layers. The scalar contractions are the actual groups by the affine joint exhaustion, so this argument does not interchange the original all-edge cutoff removal with a conditional local expansion.

## Explicit source test of the skew coefficient in the full period

Let \(\psi(x)=x(1-x^2)(x^2-3/7)\) on \([-1,1]\), zero outside. It is odd; \(\int x\psi(x)dx=0,\ \int x\psi(x)\log|x|dx=16/735\). Form the global compatible odd u test
\[
F_\epsilon(u)=\psi((u-A)/\epsilon)+\psi((u+A)/\epsilon),\qquad 0<\epsilon<A/2 .
\]
The plus sign is essential because the local shape is already odd. In the actual declared graph c/e's broken swap allows b/S1 but both multiply \(F_\epsilon(A)=0\); all collapsed atomic groups also multiply this factor. e is split-midpoint zero. c is zero by the admissible parity mismatch (\(b_0\ne e_0\), and in any event \(G(A)=0\)). The w pair is protected because \(c_0=Z_0\). The two unprotected transverse pairs are equal by x↔y; there are no other groups. The transverse density is odd by its compatible u parity, so the two mirrored bumps add. Around u=A the odd shape cancels the smooth constant and the \(|d|\) cusp, its first moment cancels the smooth linear term and the \(\epsilon^2\log\epsilon\) term, but the skew cusp gives a nonzero finite \(\epsilon^2\) coefficient. Summing both anchors and both pairs yields
\[
\boxed{\quad K[F_\epsilon,G]=-\frac{4\pi^2}{735A^2}
   \left(\int H_{+,A}(w)G(w)\,dw\right)\epsilon^2+
   O\!\left(\epsilon^3(1+|\log\epsilon|)\right)<0\quad}
\]
for all sufficiently small positive \(\epsilon\). This is a different real-source contact test from the earlier w even-cusp filter: here a local **odd** bump selects the \(d\log|d|\) term, and the even cusp is entirely rejected. There is no identification with a renormalized physical contact term.


[Exact conductance and skew moment replay](check_u_pair_skew_log_contact.py).
