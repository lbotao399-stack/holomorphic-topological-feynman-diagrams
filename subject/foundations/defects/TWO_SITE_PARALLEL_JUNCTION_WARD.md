# A genuine two-site Ward formula for the coupled rank-two half-space graph

Use the rank-two graph from [the single-site parallel-junction Ward theorem](PARITY_PARALLEL_JUNCTION_WARD.md): root, free junction u, two long branches, and the central edge. Denote the two long interiors by x and y. The root has real height \(A\ge0\) and holomorphic position zero. Use uniform Neumann real image conditions and place two independent even Schwartz source profiles \(f(x)\) and \(g(u)\) at x and u; the y branch interior is unsourced. Thus examples include two independently modulated Gaussian wave packets, with no requirement that their real frequencies agree. Use holomorphic divergence \((\lambda_0,\lambda_1,\lambda_2)\) at (u,x,y), and zero antiholomorphic source. We take the complete inward lower-face chain and the same normalized orientation as the one-site Ward notes. This is a normalized Schwinger computation, not a contact or renormalization statement.

Both cutoffs can be removed simultaneously. The answer is the absolutely convergent bilinear formula below, with the two spatial variables and only **three compact angular time coordinates** remaining. For any \(0<\alpha<1/2\), the difference between the finite box chain and this value is
\[
 O_{A,f,g,\lambda,\alpha}(\varepsilon^\alpha+L^{-\alpha}+L^{-1/2}).
\]
This establishes arbitrary independent localized profiles at the two sites. For unwindowed plane waves at both sites we check the exact finite-box Ward identity, but do not infer the removed limit from those checks.

## Ordered variables and exact Ward sign

Use time order (central b, first a on x branch, second d on x branch, first c on y branch, second e on y branch), and integrated order (u,x,y) in each direction. Orient both long paths forward and the central edge backward. Switching fixes the signs of b,a,c to direct; \(\sigma,\tau\) are the remaining signs on d,e. Even Neumann profiles give unit weights for the four representatives. For computation reverse the central edge to forward: a direct edge reversal has a minus in each direction, giving no total sign.

Convolve only the **unsourced** y branch and use
\[
Y=c+e,\quad s=c/Y,\quad X=a+d,\quad {\bf T}=(b,a,d,Y),\quad
{\bf z}=(A-u,A-x,x-\sigma u,A-\tau u),\quad
\Delta=XY+b(X+Y).
\]
The closed real surrogate is \(P_T(z)=e^{-z^2/T}d(z/\sqrt T)\). Its dt coefficient is half that in the repository heat form. Exactly two real dt slots survive after pushforward with fixed differentials zero, so convert by the factor four. Write \(\mathcal A=P_b(z_b)\wedge P_a(z_a)\wedge P_d(z_d)\wedge P_Y(z_Y)\). Convolving the y pair gives \(-\sqrt\pi P_Y\); moving the extracted dy across three edge forms and then to the end of the integrated order gives the real pushforward
\[
R=\frac4\pi\int_{\mathbb R^2} f(x)g(u)\,\iota_{\partial_x}\iota_{\partial_u}\mathcal A\,du\,dx .
\]
Decompose \(\mathcal A=du\wedge dx\wedge\beta+du\wedge\gamma_u+dx\wedge\gamma_x+\delta\), where the coefficients use only base time slots. Closedness gives \(d_{\bf T}\beta=\partial_x\gamma_u-\partial_u\gamma_x\), whence
\[
dR=\frac4\pi\int [-f'(x)g(u)\gamma_u+f(x)g'(u)\gamma_x]\,du\,dx .
\]
This has two independent source-derivative terms; neither is absorbed into an effective single Fourier source.

In the all-forward holomorphic cycle basis the Gram off-diagonal entry is \(+b\), and
\[
\begin{pmatrix}X+b&b\\ b&Y+b\end{pmatrix}\ell
=\binom{\lambda_1 a-\lambda_0 b}{\lambda_2 Ys-\lambda_0 b}.
\]
The coefficient of \(ds\) in the holomorphic wedge is \(+\lambda_2 Y\,h\wedge ds/\Delta\), with base one-form
\[
h=(-\lambda_0-\ell_1-\ell_2)\,db+(\lambda_1-\ell_1)\,da-\ell_1\,dd,\qquad h_Y=0.
\]
Indeed \(ds\) differentiates only the second right-hand entry. All factors involving the real pushforward are independent of s. The s interval in the cutoff box is symmetric about \(1/2\), and h is affine in s, so one may use \(s=1/2\) exactly in both the finite-box bulk and its limit. The holomorphic exterior sign is positive in this edge ordering, and the two-direction reordering contributes the even sign. The Jacobian of the original edge times from \((b,a,d,Y,s)\) is \(-Y\). Thus moving \(ds\) across the real three-form and using the chart sign gives a **positive** \(\lambda_2Y/\Delta\) factor in the bulk. Stokes says complete inward lower chain = complete outward upper chain minus this bulk.

For a time variable with spatial slot k, set
\[
D_k=T_k^{-1/2}e^{-z_k^2/T_k},\qquad
F_k=z_kT_k^{-3/2}e^{-z_k^2/T_k},\qquad k\in\{b,a,d,Y\}.
\]
Then \(\gamma_v\) with real spatial differential \(dv\) extracted has the slot coefficient \((-1)^{k+3}\partial_v z_k\,D_k\prod_{\ell\ne k}F_\ell/8\) in the ordered complement of slot k (indices start at zero). Inserting h contributes the sign \((-1)^k\), so their combined sign is negative independently of k. As the upper flux tends to zero (see below), the full amplitude is
\[
-\frac{\lambda_2}{2\pi}\sum_{\sigma,\tau=\pm1}
\int_{\mathbb R^2}\int_{(0,\infty)^4}
\frac{Y}{\Delta}\sum_{k\in\{b,a,d\}}h_k
 \big[f'(x)g(u)\partial_u z_k-f(x)g'(u)\partial_x z_k\big]\,
 D_k\prod_{\ell\ne k}F_\ell \,d^4{\bf T}\,du\,dx .
\tag{1}
\]
The absence of the k=Y spatial slot is essential; this is where the holomorphic split \(ds\) contributes an extra structural restriction, rather than merely a degree count. At finite cutoffs the bulk integrand has \(a,b,d\in[\varepsilon,L]\) and the Y integral is multiplied by its split length, as in the earlier one-site theorem.

## Exact removal of the remaining common time scale

Write \({\bf T}=\rho{\bf t}\) with \({\bf t}\) in the positive unit three-simplex and \(\rho>0\). Define \(\mathcal E=\sum_j z_j^2/t_j\). In (1) replace the entire time integrand by an angular simplex integrand, with the same spatial profile factors and h evaluated at \({\bf t}\), given by the substitution rule
\[
\frac{Y}{\Delta}D_k\prod_{\ell\ne k}F_\ell\,d^4{\bf T}
\ \longmapsto\
\frac{t_Y}{\Delta({\bf t})}\,
\frac{\prod_{\ell\ne k} z_\ell}{\sqrt{t_k}\prod_{\ell\ne k}t_\ell^{3/2}}\,
\mathcal E^{-2}\,d^3{\bf t}.
\tag{2}
\]
Indeed h is scale-free, the time-dependent prefactor is \(\rho^{-6}\), and the radial volume gives \(\rho^3d\rho\). The radial integral is exactly \(\int_0^\infty \rho^{-3}e^{-\mathcal E/\rho}d\rho=\mathcal E^{-2}\). Simultaneously vanishing distances form a spatial null set, and the absolute controls below justify this radial integration. Equations (1)–(2) give a compact angular two-site kernel, with algebraic integrand for fixed spatial positions and no product factorization of the two source profiles assumed.

Optionally, Y itself can be integrated in the nonprojective representation. With \(S=X+b\), \(Q=bX\), and \(y=1/Y\), write \(Yh_k/\Delta=(A_k+B_k y)/(S+Qy)^2\), where \(A_k,B_k\) are obtained directly from the displayed 2×2 holomorphic solve at \(s=1/2\). The \(F_YdY\) transform is then \(z_Y Q^{-2}[B_k\Phi+(B_k\zeta-A_k)\partial_\zeta\Phi]\), where \(\zeta=S/Q\) and
\[
\Phi(\zeta,z_Y^2)=\pi\zeta^{-1/2}e^{\zeta z_Y^2}\operatorname{erfc}(\sqrt\zeta\,|z_Y|).
\]
This follows by differentiating \(\int_0^\infty y^{-1/2}e^{-z_Y^2y}(y+\zeta)^{-1}dy\). It is an alternative reduced kernel, not an additional assumption about the order of cutoffs.

## Absolute bounds and removal of the upper flux

Let \(\Lambda=\sum_i|\lambda_i|\). The holomorphic currents are bounded by the unit-current decomposition, so \(|Yh_k/\Delta|\le C\Lambda/(a+d+b)\). Among a,d,b there is one spatial heat slot \(D_k\) and two time slots \(F\); Y is always a time slot. The elementary transforms for \(\xi>0\) are
\[
\int_0^\infty D_T(z)e^{-\xi T}dT=\sqrt\pi\,\xi^{-1/2}e^{-2|z|\sqrt\xi},\qquad
\int_0^\infty |F_T(z)|e^{-\xi T}dT\le\sqrt\pi\,e^{-2|z|\sqrt\xi}.
\]
Use a Laplace integral for \(1/(a+d+b)\) and integrate the Y time directly. This bounds the time integral by \(C/(|z_b|+|z_a|+|z_d|)\), hence by \(C/(|A-u|+|A-x|)\). With the Schwartz source derivatives this is integrable in two spatial variables. The estimate holds pattern by pattern; it does not rely on cancellations of signed tails. For a deleted small-time range or split width insert \(\min(1,C\varepsilon/T)\le C_\alpha(\varepsilon/T)^\alpha\). Absorb \(T^{-\alpha}\) into half a Gaussian at the cost \(|z|^{-2\alpha}\). The resulting spatial singularity \(|z|^{-2\alpha}/(|A-u|+|A-x|)\) is locally integrable for \(\alpha<1/2\), even if the line z=0 meets the joint coincidence (use polar coordinates). The Schwartz weights control infinity. For missing large times insert \((T/L)^\alpha\): for a,b,d absorb \(T^\alpha\) into half the Laplace factor at cost \(\xi^{-\alpha}\), giving the integrable \(\xi^{-1/2-\alpha}\) integral and spatial power \((|z_b|+|z_a|+|z_d|)^{-1+2\alpha}\); for Y the direct \(F_Y\) moment grows at most as \(|z_Y|^{2\alpha}\). This proves the quoted \(O(\varepsilon^\alpha+L^{-\alpha})\) bulk control.

For the upper flux, rescale times by L and spatial variables by \(\sqrt L\); the sources become \(f(\sqrt L x)g(\sqrt L u)\), and the anchor height becomes \(A/\sqrt L\). On an upper face of a,b,d one has \(a+b+d\ge1\), bounding the holomorphic ds coefficient. All remaining time integrations of the real coefficient are bounded by the basic \(D,F\) integrals on times ≤2. If a y-branch edge is upper, then \(Y\ge1\); it is now the full two-base-slot holomorphic coefficient that matters. Its derivatives are a determinant divided by \(\Delta\), with bounded current and source entries, giving \(C\Lambda^2/(a+b+d)\) (since \(\Delta\ge Y(a+b+d)\)). Among a,b,d the real coefficient has either one spatial and two time slots, or two spatial and one time slot. The first yields the \(1/(|z_b|+|z_a|+|z_d|)\) bound above; for the second split the Laplace integral at \(\xi=1\) on the unit box and use \(\int_1^\infty \xi^{-1}e^{-2R\sqrt\xi}d\xi\le C(1+\log_+(1/R))\) with \(R=|z_b|+|z_a|+|z_d|\). This is bounded by \(C(1+1/R)\). Thus the total upper flux is bounded by a constant times
\[
\int_{\mathbb R^2}|f(\sqrt L x)g(\sqrt L u)|\,\left[1+\frac1{|A/\sqrt L-x|+|A/\sqrt L-u|}\right]du\,dx=O(L^{-1/2}),
\]
uniformly in the lower cutoff. All claims then follow from finite-box Stokes, without an unproved upper/lower cancellation.

## Replay and scope

The checker differentiates the literal dense complex Gaussian real coefficients at three rational time points over all four signed assignments and compares all four three-time components to the two independent Fourier Ward source terms (48 exact identities). It also compares lower, upper, and bulk quadratures directly at finite cutoffs for genuine independent Fourier pairs and verifies the q=0 overlap against the previously independently checked one-site normalization. These finite-box checks are valid for cosine momenta, although the removed-limit theorem above is established for even Schwartz profiles, such as independently modulated Gaussian wave packets. The pair of source profiles can also simply be kept as compactly supported test functions, in which case (1)–(2) define their exact fully removed bilinear graph functional.
