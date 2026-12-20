# Exact four-variable chart for remaining nonplanar target entry 10

This is the affine word 001356 on zero-based target 10, not one of the five closed tight-cut values. It removes four of the original internal vertices (first ear and three independent trivalent stars), then both orientation/azimuth integrations are explicit. The final four-dimensional integral is not evaluated. No elliptic nonmembership or nonzero claim is inferred from this representation.

## Select and orient

Original graph:
\(01,02,13,14,25,27,36,37,46,47,56,57,67\), root7, mark67.
Erase ear0 by the proven Gaussian first-ear bridge: normalized factor \(-1\) and scalar \(t_{12}=(u_1-u_2)/r_{12}\). Its degree-two source replaces \(z_0^2\) by \(z_1+z_2\); retained source is therefore \(z_1z_3z_5z_6(z_1+z_2)\). Do not omit the existing \(z_1\).

Before erasing vertex1, integrate the independent stars 3,4,5 in that order. Their ordered centers are \((1,6,7),(1,6,7),(2,6,7)\), with fiber weights \(z_3,1,z_5\). Write \(u=x_1,v=x_2,p=x_6\); terminal 7 is zero. Relative to inherited H ordering, take row grouping \([0,4,5,1,6,7,2,8,9,3,10]\), parity even (12 inversions); marked edge is also even. At terminal \(p\) the marked anti pair is saturated. The two \(u\) stars wedge at \(u\); the \(v\) star wedges against ordinary \(F(v)\) from 27. Denote by \(S_k(w;p)\) the outgoing one-form coefficient at \(w\) for the star with centers \((w,p,0)\) and test \(z_y^k\), divided by \(4\pi\); use exactly the weighted quadratic-vanishing formula in the prism split-wheel note. Set
\[
U(u;p)=\det(S_1(u;p),S_0(u;p)),\qquad
V(v;p)=\det(S_1(v;p),F(v)),
\]
with \(F(v)=(u_v,-2\bar z_v)/|v|^3\) in paired anti axes. The raw numerator before its one mixed distance is
\[
 H(u,v,p)=z_u z_p(z_u+z_v)(u_u-u_v)U(u;p)V(v;p).
\]

For normalization, in the once-peeled H graph the ten bare propagator constants give \(\pi^5/4^{10}\), selected heat gives \(-\pi^{3/2}G\), vertex pairing gives \((-2i)^6\), and normalized H denominator is \(i^6\pi^{23/2}\). After including three star constants \((4\pi)^3\) and first-ear sign \(-1\), the raw fixed-marker prefactor is \(+1/(256\pi^2)\). Divide by 2 for 001356 affine coefficient. Scale \(|p|\) to one; the \(r^2G(r)\) integral supplies \(1/(4\pi)\), matched by its angular average. Fix the common azimuth of \(u\), supplying \(2\pi\). The exact final affine form is
\[
 \frac{1}{256\pi}\!
 \int_{\rho_u,\rho_v>0,\;s_u,s_v\in\mathbb R}
 \rho_u\rho_v\,d\rho_u\,ds_u\,d\rho_v\,ds_v
 \int_0^{2\pi}\frac{\langle H(u,v,p)\rangle_{\mathrm{SO}(3)}}{\sqrt{A-B\cos\phi}}\,d\phi,
\]
where \(p=(0,0,1)\), \(u=(\rho_u,0,s_u)\), \(v=(\rho_v\cos\phi,\rho_v\sin\phi,s_v)\),
\(A=\rho_u^2+\rho_v^2+(s_u-s_v)^2\), \(B=2\rho_u\rho_v\); \(\langle\cdot\rangle\) is the normalized simultaneous orientation average of the three vectors. This normalization addresses the relative position polynomial, not a physical nongeometric amplitude.

## Exact angular operations

All isolated star denominators depend on distances to \(p,0\), hence are independent of the relative \(\phi\) and of a simultaneous rotation. The numerators are finite polynomials in the rotated coordinates. Because the net axial charge is zero, the simultaneous rotational average is a polynomial sphere-moment operation: pair complex transverse basis vectors in the order \(e_i\bar e_j=\delta_{ij}-n_i n_j-i\epsilon_{ijk}n_k\), where \(e=e_1+i e_2\) and \((e_1,e_2,n)\) is right-handed, then use rational moments of \(n\in S^2\). Therefore the \(\phi\) numerator is a finite trigonometric polynomial with algebraic shape coefficients. Its odd-sine part integrates to zero. In the even part replace \(\cos\phi=2\sin^2\theta-1\), \(m=2B/(A+B)\); the resulting terms are \(4/\sqrt{A+B}\) times
\[
 J_l(m)=\int_0^{\pi/2}\frac{\sin^{2l}\theta}{\sqrt{1-m\sin^2\theta}}\,d\theta.
\]
Use \(J_0=K(m)\), \(J_1=(K(m)-E(m))/m\) and
\((2l+1)m J_{l+1}=2l(1+m)J_l-(2l-1)J_{l-1}\), obtained by differentiating \(\sin^{2l-1}\theta\,\cos\theta\sqrt{1-m\sin^2\theta}\). Endpoint arguments are interpreted by limits. Thus the displayed integral really has only four retained real variables, with finite algebraic coefficients of complete elliptic \(K,E\). No conclusion about the arithmetic class of the final number follows. The sibling replay verifies the recurrence and normalized angular integrands at three generic fixed shapes versus independent direct azimuth quadrature, to \(4\cdot10^{-15}\). Spherical and azimuth quadratures in the replay are a check on the algebraic transform, not a final period result.

## Fiber and projected-tail estimates

Use original dominant mark67, first erase ear0, and retain a positive relative Gaussian on \(u,v,p\) while releasing the three star cutoffs. For a star component at \(w\) in centers \(w,p,0\), the raw numerator is, up to sign,
\((A\cdot(y-w))(B\cdot y)\) with \(A\) a row of \(L=(u,-2\bar z)\) and \(B\cdot y=\det(Ly,Lp)\), so \(B\cdot p=0\). For diameter \(R\) and minimum separation \(\delta\), unweighted vertical integration is bounded by \(C R^{-2}/\delta\). Translating the linear weight by a closest-pair center leaves bound \(C R^{-2}(1+\log(R/\delta))\). Proof: near the close pair these are two \(r^{-2}\) poles up to a common \(R^{-2}\) coefficient; when the close pair is \(0,p\), the determinant gives the extra \(|p|\) against the two \(r^{-3}\) factors. Annular integration gives the respective \(1/\delta\) and logarithmic bounds; the outside-radius tail is uniformly integrable. These bounds are uniform in the scalar heat profiles. Synchronize the corresponding cutoffs for the identical stars 3 and 4 in this iterated limit; the full signed-Wick ratio majorant allows it. Then \(\Lambda(c_0)S_0\) cancels exactly in their determinant, so \(U\) has bound \(C R^{-4}\delta^{-1}(1+\log(R/\delta))\). For \(V\) near \(v=0\) choose weight origin 0, giving \(O(|v|^{-2}(1+|\log|v||))\) for unit \(p\); near \(v=p\) it is at worst \(O(r_{v-p}^{-1})\). As \(p\to0\) with \(u,v\) separated from it, \(U=O(|p|^{-1}(1+|\log|p||))\), \(V\) logarithmic, and the explicit \(z_p\) factor cancels this pole. In mixed coalescences \(u,p\) or \(v,p\) the same diameter/closest-pair bounds give strict cluster margins in six real dimensions; the all-small region has total homogeneity \(-6\) in nine dimensions. Together with the retained Gaussian these estimates justify the fiber limits before its removal.

At large unit-marker shapes the explicit star expression shows \(V(v;p)=O(|v|^{-5})\): the nominal \(O(|v|^{-2})\) leading term of the weighted star is proportional to \(L(v)\) and hence parallel to the ordinary \(F(v)\) row. The analogous \(U(u;p)=O(|u|^{-5})\). In the hierarchy \(|u|\ge2(|v|+1)\), its only leading \(r^{-5}\) numerator in the \(u\) angle is proportional to \(\bar z_{\widehat u}\): the leading weighted star at the far center is along \(L(u)\), while the unweighted leading row modulo \(L(u)\) is along \(L B^\mathsf T\), whose second component vanishes (\(L_1\cdot L_1=L_0\cdot L_1=0\)). Multiplication by the leading source \(z_u^2\) and by the leading normal \((u_u-u_v)/|u-v|\to (\widehat u)_t\) gives nonzero axial charge and vanishes after averaging the \(u\) azimuth alone; the subtracted remainder gains \(O((1+|v|)/|u|)\). Integrating that hierarchy gives a bounded remaining \(v\) integral. The \(v\)-large hierarchy has the stronger \(V\) decay and is already integrable; simultaneous comparable growth gives degree \(-8\) in six outside variables. Gaussian factors radial in each retained position preserve the leading axial cancellation, so the projected shape admits dominated removal of the retained Gaussian. The fixed-marker ratio/first-ear identification is inherited from the full bare graph, not presumed to be a pointwise absolute unprojected position integral.

## Independent convergent prolate spectral separation

Use both prolate charts with the common foci \(0,p\) (half-separation \(a=1/2\)). Write \((\xi_u,\eta_u)\), \((\xi_v,\eta_v)\). The azimuth Fourier expansion of the Coulomb factor is
\[
\frac1{|u-v|}
 =\frac1a\sum_{\ell\ge0}\sum_{m=0}^{\ell}(2\ell+1)(2-\delta_{m0})(-1)^m
  \left(\frac{(\ell-m)!}{(\ell+m)!}\right)^2
  P_\ell^m(\xi_<)Q_\ell^m(\xi_>)P_\ell^m(\eta_u)P_\ell^m(\eta_v)\cos(m\phi).
\]
Use \(P_\ell^m(\xi)=(\xi^2-1)^{m/2}\partial_\xi^m P_\ell(\xi)\), similarly for \(Q\), and the usual angular Condon–Shortley factor (which occurs twice). The signs/constants follow by separating the cylindrical Laplace Green equation in prolate coordinates: the radial Wronskian multiplied by \(\xi^2-1\) is \((-1)^{m+1}(\ell+m)!/(\ell-m)!\), and the angular squared norm in \(\eta\) is \(2(\ell+m)!/[(2\ell+1)(\ell-m)!]\); the cosine squared norm is \(\pi\) or \(2\pi\). The spectral replay independently verifies its first seven azimuth Fourier coefficients against direct Coulomb angular quadrature to \(2\cdot10^{-14}\).

After the simultaneous rotational average the finite numerator Fourier coefficient of order \(m\) is a finite sum of separated functions of \((\xi_u,\eta_u)\) and \((\xi_v,\eta_v)\): expand the polynomial in the retained coordinate components before contracting the rotation tensors, and keep the separate distance denominators. Thus order \(m\le16\) only, with each radial spectral mode \(\ell\ge m\) leaving two one-dimensional angular integrals and split nested radial integrals ordered by \(\xi_u\le\xi_v\) or the reverse. On each side, the degree in transverse components has parity \(m\), so multiplying by the associated \(P_\ell^m(\eta)\) and radial \(P_\ell^m\) or \(Q_\ell^m\) clears the two corresponding square roots into integer exponents. Angular integrals are therefore rational in \(\eta\) (poles only from side distances \(a(\xi\pm\eta)\)); on rational cutoffs they yield rational functions and single logs of rational linear factors in \(\xi\). Also \(Q_\ell\) is a polynomial times \(\frac12\log((\xi+1)/(\xi-1))\) plus a rational polynomial, with the usual recurrence. Consequently each cutoff spectral mode is an ordinary finite nested rational/logarithmic integral with algebraic letters, not a separate elliptic integral (elliptic structure can reappear in the infinite sum).

For a rigorous convergent recurrence take a rational outer \(R\), temporarily cut away the prolate axial/focal endpoints and the diagonal strip \(|\xi_u-\xi_v|<\epsilon\). The \(P(\xi_<)Q(\xi_>)\) factor decays exponentially in \(\ell\) uniformly on this compact separated domain, so termwise integration is valid. Remove inner cuts at fixed \(R\) using the proved local absolute bounds after the star folds. Then let \(R\to\infty\) in the angular-subtracted integral established above. Using prolate outer cutoffs rather than spherical ones changes only a shell of bounded width at large radius, whose possible logarithmic leading term on the full shell is \(O(R^{-1})\); this does not alter the limit. This proves the nested spectral recurrence at the same amplitude, without assuming absolute summability of all modes after prematurely removing the diagonal gap or making any inference from finite spectral tests about the full period class.

Replays: [three fixed-shape elliptic-versus-azimuth checks](remaining_nonplanar_entry10_elliptic.py) and [seven independent prolate Fourier coefficient checks](remaining_nonplanar_entry10_spectral.py). The formal reduction, not these checks, gives the convergent four-variable representation; no sign or exact coefficient has been certified.

The fixed-shape replay treats the input vectors as rows and applies `x @ R`. Its physical top direction is the third **column** of `R`, namely `(sqrt(1-q*q)*cos(psi), sqrt(1-q*q)*sin(psi), q)`. This column samples the entire sphere with the stated weights. The opposite matrix order can place a redundant rotation about the final top axis and would not reproduce this orientational average. An independent Haar-rotation sample checks the sphere reduction at a nonsymmetric shape.
