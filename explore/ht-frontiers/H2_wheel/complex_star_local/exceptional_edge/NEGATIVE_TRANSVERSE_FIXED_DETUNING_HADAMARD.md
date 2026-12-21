# A transverse Hadamard finite part on compact positive detuning intervals

Use the [actual transverse surface](NEGATIVE_TRANSVERSE_OUTER_CROSSING.md) \(a=i+u,\ T=-\epsilon a(1+iu),\ b=(T-a)/(1+a)\), with real \(u\), and take \(\epsilon\) in a compact subinterval of \((0,\epsilon_0)\). The split fibre at \(u\ne0\) uses its ordinary isolated-star principal finite parts. Let \(G_{2,\epsilon}^{\rm edge}\) denote the [complete one-edge logarithmic radial counterterm](COMPLETE_NEGATIVE_EDGE_LOG_COEFFICIENT.md) at \(u=0\) in the common physical variable \(X=x+z\). Then the actual complete fibre has one-sided expansions
\[
 F_\epsilon(u)=\frac{2\mathcal C_\epsilon}{u^2}
   +\frac{D_{\epsilon,\pm}}{|u|}
   -2G_{2,\epsilon}^{\rm edge}\log|u|+O_\epsilon(1)
 \quad (u\to0^\pm).
\]
Here \(\mathcal C_\epsilon\) is the previously proved nonzero one-edge leading coefficient. Below are exact, convergent moment definitions of the two subleading coefficients, sufficient to define a new symmetric *outer* Hadamard finite part. No numerical or elementary closed-form values for the \(D_{\epsilon,\pm}\) are asserted, and no uniform limit as \(\epsilon\downarrow0\) is part of this theorem.

## Fixed-ε two-scale decomposition

Let \(k=\epsilon/(1+\epsilon)\), \(d=ku\), \(\delta=|d|\), \(s=\operatorname{sign}u\). Localize to one physical edge by a smooth cap equal to one near the joint zero. Use \(t=(z-x)/X\), \(Y=y-y_0=Xv\), with \(y_0=k\). Split by a fixed smooth \(\psi(X/\delta)\), equal to one for \(X/\delta\le M\) and zero for \(X/\delta\ge2M\), where \(M\) is large. Write \(\varphi=1-\psi\).

**Outer half of the cap.** Put \(\sigma=d/X\). Its density integrated in \(t,v\) is \(X^{-3} H_\epsilon(X,\sigma,u)\,dX\) after the principal dark angular pairing. In defining \(H_\epsilon\), regard \((X,\sigma,u)\) as independent small parameters: wherever \(V/X\) occurs, replace the exact displacement divided by \(X\) by \(\sigma(1-iu)\), keeping all other coefficients unchanged. This factorization is valid because the exact source row has \(i+k+p+q\ge6\). The finite \(v\) angular pole is a smooth uniformly interior normal chart for \(|\sigma|\le 1/M\), and its cut near an angular face crosses that face as a bounded transverse jump. The bright companion is regular for the chosen small physical cap. For large \(|v|\) inside the physical localization, its bright normalized factor stays bounded below and the dark one is comparable to \(|v|\). With \(d_b=i+k+p\ge5\), stripping \(X^6\) from each row and differentiating \(j\le3\) times in \(X\) gives the integrable angular majorant \(C_\epsilon |v|^{j+1/2-d_b}\). Derivatives in \(u,\sigma\) preserve this bound: the dark normalized derivatives are at most its order of magnitude there, the other coefficient derivatives are bounded after the physical support restriction, and the \(X\)-dependent test derivatives only introduce the already counted \(v\) powers. This proves the needed joint Cauchy/Taylor bounds of order three in \(X,u\), with coefficients smooth in \(\sigma\) including at zero. In particular if \(H_{ij}(\sigma)=\partial_X^i\partial_u^jH_\epsilon(0,\sigma,0)/(i!j!)\), then \(H_{20}(0)=G_{2,\epsilon}^{\rm edge}\).

Expand in \(X,u\) at fixed \(\sigma\) through degree two, uniformly over \(|\sigma|\le1/M\). After \(X=\delta\rho\), the outer contributions to the \(u^{-2}\) and \(|u|^{-1}\) coefficients are exactly
\[
 C^{\rm out}_s=k^{-2}\int_0^\infty \varphi(\rho)\rho^{-3}H_{00}(s/\rho)\,d\rho ,
\]
\[
 D^{\rm out}_s=k^{-1}\int_0^\infty\varphi(\rho)\rho^{-2}H_{10}(s/\rho)\,d\rho
  +s k^{-2}\int_0^\infty\varphi(\rho)\rho^{-3}H_{01}(s/\rho)\,d\rho .
\]
The integrals converge, and extending their upper bounds from a fixed physical cap radius to \(\rho=\infty\) alters only the \(O(1)\) part. The \(X^2 H_{20}\) term gives exactly \(-H_{20}(0)\log|u|\) at order one: its difference from \(H_{20}(0)\) is \(O(|\sigma|)\) and is integrable against \(dX/X\) on this half. The other quadratic terms are \(O(1)\) after radial integration, and the cubic Taylor remainder is \(O(1)\) because \(|u|\le C_\epsilon X\) here.

**Inner half of the cap.** Scale \(X=\delta\rho,\ Y=\delta w,\ u=s\delta/k\), with \(\rho\le2M\). The exact local pairing is \(\delta^{-2}J_{\epsilon,s}(\delta)\), where \(J\) includes \(\psi(\rho)\) and the physical cap profile. It has a one-sided Taylor expansion through order one with \(O_\epsilon(\delta^2)\) remainder. On compact positive \(\rho\) and bounded \(w\), this follows from smooth angular finite-part pullbacks. At the possible scaled face crossing \(\rho=2\), use \((\Re(V/\delta),\Im(V/\delta),t)\); transversality is \(\partial_\rho\Re(V/\delta)=t/2\ne0\) on the limiting face and \(\partial_w\Im(V/\delta)=1+\epsilon\). Integrating the remaining \(t\) variable yields a smooth normal test, so this is not a distribution product with a hard \(\rho\) threshold.

For \(\rho\) small, the normalized bright star \(U/(\delta\rho)\) is bounded away from zero and its cut; the dark real part stays away from zero for \(w\) bounded, and \(|V/\delta|\asymp1+|w|\) on the entire physical cap. For large \(|w|\) the same latter bound holds for bounded \(\rho\) generally and both cuts are harmless there. For a row with \(d_b=i+k+p\ge5\), the normalized \(\delta\) derivative of order \(j\le2\) has an integrable majorant \(C_\epsilon\rho^{d_b+1-11/2}|w|^{j+1/2-d_b}\) on the regular tail. This follows by writing the raw \(X,Y\) factors as \(\rho^{d_b}\delta^{d_b+q-6}\) times bounded normalized factors, using \(\delta|w|\) bounded, and counting at most one \(|w|\) per derivative. Near \(\rho=0\) the radial exponent is at least \(1/2\), and the worst \(w\) exponent after two derivatives is \(-5/2\). Derivatives of the smooth physical cutoff are obeyed by the same estimate. Thus dominated differentiation justifies the stated Taylor expansion on the whole inner cap, including the joint small-\(\rho\), large-\(w\) overlap. Its contributions to the two pole coefficients are exactly
\[
 C^{\rm in}_s=k^{-2}J_{\epsilon,s}(0),\qquad
 D^{\rm in}_s=k^{-1}J'_{\epsilon,s}(0).
\]
There is no inner \(\log|u|\) term.

The one-edge \(|u|^{-1}\) coefficient is \(D^{\rm in}_s+D^{\rm out}_s\); these expressions do not require separate continuation of two divergent scalar moments. Both \(u^{-2}\) coefficients equal the previously proved \(\mathcal C_\epsilon\). Reflection doubles the coefficients without changing orientation. The compact complement of the two physical caps has uniformly regular isolated-star angular pairings at fixed positive \(\epsilon\), so it contributes only \(O(1)\) in \(u\). This gives \(D_{\epsilon,\pm}=2(D^{\rm in}_{\pm}+D^{\rm out}_{\pm})\) and the displayed exact logarithmic coefficient.

## The new, explicit symmetric outer distribution

Let \(L_\epsilon(u)\) be the smooth oriented outer multiplier (including the exact two-form Jacobian). Fix a small symmetric \(u\) interval and a smooth test \(\phi(u,\epsilon)\). Write \(A=2L_\epsilon(0)\mathcal C_\epsilon\) and \(B_\pm=L_\epsilon(0)D_{\epsilon,\pm}\pm2L'_\epsilon(0)\mathcal C_\epsilon\). At each fixed \(\epsilon\), define the transverse Hadamard pairing by
\[
 \lim_{\eta\downarrow0}\left[
 \int_{|u|>\eta}L_\epsilon(u)F_\epsilon(u)\phi(u,\epsilon)\,du
 -\frac{2A\phi(0,\epsilon)}{\eta}
 +(B_++B_-)\phi(0,\epsilon)\log\eta
 \right].
\]
It exists: the odd \(u^{-1}\) contribution from differentiating the test cancels in the symmetric cutoff, the displayed even one-sided simple poles have been subtracted, the density logarithm is locally integrable, and the remainder is bounded. The bounds can be chosen uniform on every fixed compact interval of positive \(\epsilon\), so this defines a distribution on the corresponding open outer surface away from its endpoint. The need for a nonzero inverse-square subtraction follows from the previously proved \(\mathcal C_\epsilon\). No nonzero value for \(B_++B_-\) is assumed; the formula is legitimate whether or not that coefficient vanishes.

This is a defined new outer renormalization, not a symmetric principal value, invariance under arbitrary transverse reparametrizations, or evidence that continuing the physical outer integral selects it. Endpoint \(\epsilon\downarrow0\) estimates of this new distribution and other possible contour deformations remain open.