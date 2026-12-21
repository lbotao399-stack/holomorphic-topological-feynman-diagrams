# Actual uncancelled complex split singularity away from the angular cut

At the exact complex outer rates
\[
 a=i,\qquad b=-3/10-3i/5,\qquad T=a+b+ab=3/10+i/10 ,
\]
the **fully reconstructed, signed and exactly star-divided physical wheel source** has a genuine uncancelled interior split pole on the original real cube. This example lies off the real angular-resolvent cut; it is a separate obstruction to merely continuing the two angular prefactors while leaving the split integration real and absolute.

Let \(X_*=(1/4,1/3,1/2)\), \(U=ab\,xy+a\,xz+b\,yz\), \(V=U(1-X)\). Exact evaluation gives \(U(X_*)=0\), \(V(X_*)=1/5+i/40\), and
\[
 \det \frac{\partial(\Re U,\Im U)}{\partial(x,y)}(X_*)=-3/40\ne0 .
\]
The bright split zero is therefore transverse, with \((\Re U,\Im U,z)\) valid local real coordinates; the companion is regular. The exact compact source reconstruction, after applying the physically labeled angular polynomials, gives numerator \(P+Q\Phi(T)\), with
\[
 \begin{aligned}
 P={}&-\frac{3639748065560622199}{236165529600000000000000000000}
       + i\,\frac{325323632127306413}{16868966400000000000000000000},\\
 Q={}& \frac{680197280465049827}{19680460800000000000000000000}
       -i\,\frac{1572769113041782819}{78721843200000000000000000000}.
 \end{aligned}
\]
Its nonvanishing is exact and uses no numerical angle evaluation or transcendence theorem. Direct rational arithmetic gives \(Q\ne0,\ \Im(-P/Q)<0\), whereas on the physical angular branch
\[
 \Phi(T)=\int_0^1 \frac{T}{T+s^2}\,ds,\qquad
 \Im\Phi(T)=\int_0^1\frac{s^2\Im T}{|T+s^2|^2}\,ds>0 .
\]
Thus \(P+Q\Phi(T)\ne0\). The common angular normalization \(\sqrt T[(1+a)(1+b)]^{7/2}\) is nonzero here. In the source replay only the terms with zero remaining bright-star power survive at \(U=0\); the companion powers and all signed angular coefficients are retained. The rational-complex values above are from the whole signed source, not a chosen single monomial.

## Absolute and localized cutoff divergence

On a fixed local branch at \(U\ne0\), the compact integrand has the form \(w^{-11/2}A(w,\bar w,z)\,d(\Re w)\,d(\Im w)\,dz\), with \(w=U\), \(A\) smooth and \(A(0,0,z_*)\ne0\) after multiplication by the coordinate Jacobian and the remaining regular factors. Its absolute integral in any local neighborhood diverges because the transverse radial element is \(r\,dr\). More strongly, choose a smooth localized real test factor supported close enough to \(X_*\) that the integral \(c=\int A(0,0,z)\,dz\) after that test is nonzero (continuity gives a common complex half-plane on a sufficiently short ray interval). For the principal local power and a transverse radial cutoff \(|w|>\varepsilon\), the constant transverse germ contributes
\[
 \left[\int_{-\pi}^{\pi}e^{-11i\phi/2}d\phi\right]
 \left[\int_\varepsilon^{\rho}r^{-9/2}dr\right]c
 =-\frac{8}{77}\,c\,\varepsilon^{-7/2}+O(1).
\]
The error from the smooth first-order transverse remainder is \(O(\varepsilon^{-5/2})\). Thus even the localized signed principal-branch cutoff diverges; it is not merely a failed absolute upper. The same obstruction persists on an open complex parameter neighborhood by transverse implicit continuation of the split zero at fixed \(z_*\) and nonvanishing of the regular factor. A different branch-cut orientation changes the leading angular constant by a phase, not by zero.

This does **not** assert that global unsubtracted dark/bright or ray contributions cannot cancel, nor that the properly deformed or distributionally continued period is singular at these outer parameters. It is a verified obstruction to the original real absolute split representation, with the explicit leading localized divergence. The source-from-scratch rational-complex companion replay is independent of any numerical quadrature.

The exact imaginary numerator comparison is \(\Im(-P/Q)=-719956662445278751/3199358778830191239\); this and the transverse Jacobian were also checked independently from the reconstructed coefficient output using only Gaussian rationals. The source reconstruction of all three initial off-cut witnesses was EXIT0; the minimal replay focuses on the stated witness and asserts these rational values explicitly.
