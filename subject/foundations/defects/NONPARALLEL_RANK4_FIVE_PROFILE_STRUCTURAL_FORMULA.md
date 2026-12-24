# Exact five-profile corner formula with one sourced-star quotient

Use the same nonparallel all-D rank-four graph, holomorphic data and signs as NONPARALLEL_RANK4_EXACT_THREE_WAVE_CORNER_SUM.md. At positive real height A allow arbitrary bounded continuous even one-variable profiles \(F,G,H_x,H_y,H_z\) on u,w,x,y,z, respectively. The affine-ratio theorem gives actual joint lower removal and complete localized-sector exhaustion for these profiles. All groups except singleton c still have elementary atomic/return-bubble expressions. The c group has an exact reduced star integral specified below; there is no claim of a scalar closed form for two independently sourced ears within that star.

Write \(f=F(A),g=G(A),x_0=H_x(A),y_0=H_y(A),z_0=H_z(A)\) and \(w_i=\int W_A(v)H_i(v)dv\), with \(W_A\) the explicit positive return density of NONPARALLEL_RANK4_PROFILE_MEASURE_AND_HIGH_FREQUENCY.md. Then the full functional is
\[
\boxed{
K[F,G,H_x,H_y,H_z]
=-g\left\{\frac{\pi^2}{9}\,f x_0y_0z_0
+\frac{\pi^2}{3}f(x_0 w_yw_z+y_0 w_xw_z+z_0 w_xw_y)
+8 w_z\,\mathcal S_A[F,H_x,H_y]\right\}.
}
\]
Only \(\mathcal S_A\) requires a new integral. The singleton ear and b/e swaps continue to vanish because they fix every surviving real vertex and its profile, including a profile evaluated at a contracted point. The \(S_1\) parallel c/e cancellation survives arbitrary H_z. In the three other five-edge models the displayed single ear profile evaluates at A and the other two are even weighted return bubbles; their split symmetry still averages the effective low hol divergence at exactly its midpoint. The comparable total collapse is the sole balanced representative with all five reals at A. All signs and original-label inversion counts are the previously checked ones. The positive return factors \(W_A\), not unsourced approximations, are used for both outer ears.

## Exact sourced-star expression for singleton c

In this quotient w merges into the anchor and the z ear is an independent weighted D return bubble. The other component is the star rooted at A with u, direct b and the reversed e giving a relative N image sum, and two D/D paths x,y of totals \(X,Y\) and splits \(s,t\). Define
\[
G_*=\frac1b+\frac1e+\frac1X+\frac1Y,\qquad
\phi=\frac{s+t}{G_*},\quad
v_1=X\,ds+\phi(dX/X-db/b),\quad
v_2=Y\,dt+\phi(dY/Y-db/b),\quad
v_0=\phi(db/b-de/e).
\]
These are the two hol path rows and the original b+e residual row on c=0, after separating the independent z cycle. The hol star form is
\(\Omega_h=v_1\wedge v_2\wedge v_0/(beXYG_*)\). In particular the old average \(\phi=1/G_*\) must **not** be inserted when the x,y profile weights depend on splits.

Here is the real form without a Fourier restriction. For a total T and split \(s_i\) on the respective ear, and its second-edge image \(\sigma=\pm1\), put \(d=A-\sigma u,\ m=(1-s_i)A+s_i\sigma u\). Let \(\delta\) be the centered real Gaussian of density
\[
(\pi T s_i(1-s_i))^{-1/2}e^{-\delta^2/[T s_i(1-s_i)]}.
\]
For profile \(H_i\) write \(C_i^\sigma=\mathbb E[H_i(m+\delta)]\), \(N_i^\sigma=\mathbb E[\delta H_i(m+\delta)]\), and define
\[
Q_i^\sigma=C_i^\sigma P_T(A-\sigma u)
+\frac{D_T(A-\sigma u)\,N_i^\sigma}{2s_i(1-s_i)}\,ds_i.
\]
The exact real path pushforward before common normalization is \(-\sqrt\pi Q_i^\sigma\). This follows from the \(dz_i\)-first Gaussian calculation: \((z_a/a,z_d/d)=(d/T-\delta/a,d/T+\delta/d)\), whose N contributions cancel on \(dT\) and add with the indicated sign on ds after removing \(-\sqrt\pi\). The D profile fold is \(Q_i^+-Q_i^-\). These conditions use only bounded continuity of profiles, not spatial differentiation of H. For a cosine profile of frequency k, \(C=e^{-k^2Ts_i(1-s_i)/4}\cos(km)\), \(N=-kTs_i(1-s_i)e^{-k^2Ts_i(1-s_i)/4}\sin(km)/2\), recovering exactly the earlier weighted ear form and its split-slot sign.

In split-first orientation \((s,t,b,X,Y,e)\) the normalized reduced star scalar is
\[
\mathcal S_A[F,H_x,H_y]=
\int_{\substack{b,e,X,Y>0\\0<s,t<1}}\int_{\mathbb R}
 F(u)\left[
 \Omega_h\wedge \iota_{\partial_u}\left(
 P_b(A-u)\wedge(Q_x^+-Q_x^-)\wedge(Q_y^+-Q_y^-)
 \wedge[P_e(A-u)+P_e(A+u)]\right)\right]du .
\]
The bracket is a top form in the six listed times; all fixed position differentials are zero, and contraction acts before time integration. The exterior sign of switching e to effective forward direction, the original inward c normal, the three Gaussian convolution factors, the z return bubble and original time reorientation were tracked in the c singleton audit and give the common coefficient \(-8g w_z\) above. No sign is absorbed by a reorientation of the star chart.

Absolute integrability follows directly from the affine exhaustion, rather than a separate optimistic scale estimate for each signed star subslot: the singleton-c local limiting signed measure is the pushforward of absolutely integrable affine chart terms. On compact positive spectator charts it equals the exact Gaussian-contracted quotient density just displayed. For \(H_z\equiv1,F_w\equiv1\) the independent z bubble has a nonzero finite absolute mass, so compactly exhausting its times and the star times gives a finite absolute measure for the star contracted density itself. Convolution in x,y preserves this bound for the bounded profiles (equivalently use modulus one at the pre-convolved spatial level). Thus the full star integral exists as an ordinary integrated signed density. This argument does not claim positivity of individual two-sourced-star subslots.

## Exact finite specializations

* If \(H_x=H_y=1\), both \(C_i^\sigma=1\) and \(N_i^\sigma=0\), so real forms cannot fill split slots. Hol splits occupy both ds,dt slots, and \(\int_0^1\int_0^1(s+t)\,ds\,dt=1\). The residual two spatial alternatives reduce to the exact reflected e bracket \(A(1-\sigma)/(beG_*)\); the star scalar becomes \(A D_b(A-u)D_e(A+u)[F_X^- -F_X^+][F_Y^- -F_Y^+]/(4b^2e^2G_*^2)\). Its Laplace integration is precisely \(V_A(u)\); hence \(\mathcal S_A[F,1,1]=\int V_A F\), including its signed original normalization through the common \(-8\).
* If either input is a constant, the formula is linear in that constant with no ds term from that ear. This follows immediately from the Gaussian moment definitions, not a midpoint assertion for the nonconstant ear.
* Interchanging x,y swaps their whole two-edge blocks (even), both real and hol ear orders consistently, and \(s\leftrightarrow t,\ X\leftrightarrow Y\) changes split-first chart orientation by two swaps. Thus \(\mathcal S_A[F,H_x,H_y]=\mathcal S_A[F,H_y,H_x]\) exactly. In the full five-profile expression the \(S_2,S_3\) terms exchange accordingly.
* At \(H_x=H_y=H_z=F=G=1\) the formula gives \(-\pi^2/9-\pi^2-8(\pi^2/12)=-16\pi^2/9\) with the same physical inward orientation, not just its magnitude.

This is an exact structural formula for independent x,y wave profiles and more general even profiles. Its new analytic unknown is the one weighted star integral, not any additional unclassified limiting time sector. No physical counterterm is inferred.


## Explicit scalar factorization of the weighted star and four-variable plane-wave reduction

The weighted star exterior algebra permits a stronger exact simplification. Let \(d_\tau=A-\tau u\) with \(\tau=\pm1\) for an ear, and retain the actual e sign \(\sigma\) in its N-folded return factor. For a single ear image set \(C_i=C_i^\tau\), \(K_i=D_{X_i}(d_\tau)N_i^\tau/[2s_i(1-s_i)]\) (the coefficient on its real split slot). Write \(M_*=beXYG_*\). The four choices of which real ear split slots are occupied combine in the split-first star chart into
\[
\frac{A(1-\sigma) D_b(A-u)D_e(A-\sigma u)\,\phi}
     {8 b e M_*}
\left(X C_x F_X(d_{\tau_x})+\frac{2\phi K_x}{X}\right)
\left(Y C_y F_Y(d_{\tau_y})+\frac{2\phi K_y}{Y}\right).
\]
The ear image weights \(\tau_x\tau_y\) multiply this expression. This is a polynomial identity of the full ordered determinant coefficient. The no-real-split term supplies \(XY\phi/(8M_*)\); the two mixed terms each use the surviving other split row and coefficient proportional to \(\phi^2/4\); in the both-real-split term the determinant gives precisely
\[
\frac{A(1-\sigma)D_bD_e\phi^3 K_xK_y}{2beM_*XY}.
\]
Equivalently compute \(\iota_{\partial_u}(P_b\wedge Q_x\wedge Q_y\wedge P_e)\) and expand the three log-time hol rows. Pairing the two spatial choices b/e leaves the single identity \(z_e-\sigma z_b=A(1-\sigma)\) in **all four** terms. Thus only reflected e survives even with both independently sourced x,y profiles. This is not an assumption that their individual split forms vanish.

For \(H_x=\cos(k_xx),H_y=\cos(k_yy)\), introduce a single positive Laplace variable h, splits \(s,t\), and \(D_\tau^*=d_\tau^2+h\). For a split s and source momentum k define
\[
\begin{split}
\mathcal A(k,s)&=\sum_{\tau=\pm1}\frac{\tau\,e^{-|k|\sqrt{s(1-s)D_\tau^*}}}{\sqrt{D_\tau^*}}\ d_\tau\cos(k[(1-s)A+s\tau u]),\\
\mathcal B(k,s)&=\sum_{\tau=\pm1}\frac{\tau\,e^{-|k|\sqrt{s(1-s)D_\tau^*}}}{\sqrt{D_\tau^*}}\ \frac{k}{2}\sin(k[(1-s)A+s\tau u]).
\end{split}
\]
They depend on \(u,h,A\), suppressed in the argument list. Define \(\mathcal A_x,\mathcal B_x\) with \((k_x,s)\) and y analogously with \((k_y,t)\). The resulting exact four-variable star reduction is
\[
\mathcal S_A=
\frac{A\pi^2}{16}
\int_{\mathbb R}\!du\int_0^\infty\!dh\int_0^1\!ds\,dt\,
\frac{F(u)}{(D_+^*D_-^*)^{3/2}}
\left[
h(s+t)\mathcal A_x\mathcal A_y
-\frac{h^2(s+t)^2}{2}(\mathcal B_x\mathcal A_y+\mathcal A_x\mathcal B_y)
+\frac{h^3(s+t)^3}{6}\mathcal B_x\mathcal B_y
\right].
\]
Here each x/y Gaussian split formula yields \(d_\tau C_i+\phi N_i/(s_i(1-s_i)X_i)\), whose cosine version is a damped \(d_\tau\cos-\phi k_i\sin/2\). Expanding the two brackets produces powers \(G_*^{-2},G_*^{-3},G_*^{-4}\); their Laplace weights are \(h,h^2/2,h^3/6\). The b,e time transforms give \(\Gamma(3/2)^2/(D_+^*D_-^*)^{3/2}\), and the two ear time transforms each give the elementary \(\sqrt\pi e^{-|k|\sqrt{s(1-s)D_\tau^*}}/\sqrt{D_\tau^*}\). This recovers the sign, combinatorial coefficients and factor \(A\pi^2/16\), without a further unresolved Schwinger integration.

The reduced integral is absolutely convergent for all fixed real \(k_x,k_y\). At bounded u and small h, the worst shifted-anchor powers in the three bracket terms are respectively \(h^{-1/2},1,h^{1/2}\), because \(|d_\tau|/\sqrt{D_\tau^*}\le1\) and the other anchor denominator stays bounded below. For large \(|u|\), \(D_\tau^*\asymp W=u^2+h\). The A factors are bounded by their split exponentials; each nonzero B offers a \(C|k|/\sqrt W\) factor and split-integrated damping \(C/(1+k^2W)\) by the square-root endpoint estimate. Thus the no-B term integrates in h like \(|u|^{-2}\), the one-B term at worst like \(C_k|u|^{-3}\), and the both-B term is bounded using \(h^3/W^4\) times the product of the two dampings, so integrates at worst like \(C_{k_x,k_y}|u|^{-4}\). At bounded u and large h the same estimates give integrability. When a corresponding momentum is zero its B term drops exactly, rather than invoking a singular damping constant. These estimates justify the Laplace exchanges even term-by-term after the elementary spatial folds.

At both momenta zero, \(\mathcal A_x=\mathcal A_y=B_-(h,u)\), the B terms vanish, and \(\int_0^1\int_0^1(s+t)\,ds\,dt=1\), giving exactly \(V_A\). At \(k_y=0\) the s/t polynomial averaging reduces this to the three-variable formula and logarithmic cusp in NONPARALLEL_RANK4_ONE_X_EAR_LOG_CUSP.md. Arbitrary even continuous profiles still use the preceding exact form-valued star formula, not a Fourier integration hypothesis.
