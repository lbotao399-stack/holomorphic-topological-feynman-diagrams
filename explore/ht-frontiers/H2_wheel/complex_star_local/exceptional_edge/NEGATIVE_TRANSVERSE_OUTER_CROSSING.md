# A true transverse complex outer patch with uncanceled inverse-square edge approach

Take the immersed real two-surface
\[
 a=i+u,\qquad T=-\epsilon a(1+iu),\qquad b=(T-a)/(1+a)
 \quad (u\in\mathbb R,\ \epsilon>0)
\]
near \(u=0\) and small \(\epsilon\). Its holomorphic Jacobian is \(da\wedge db=-a(1+iu)/(1+a)\,du\wedge d\epsilon\), nonzero. The exceptional locus is met **transversely** at \(u=0\): \(T/a\) is negative real only there. This is not the [previous surface contained in the exceptional locus](NEGATIVE_EXCEPTIONAL_OUTER_PATCH.md). Orient by \(du\wedge d\epsilon\). The result below is for this explicit local surface, not a statement that every possible deformation of the physical contour must cross this way.

## Frozen angular crossing and its full leading constant

Fix \(\epsilon>0\) first, set \(y_0=\epsilon/(1+\epsilon)\), \(X=x+z\), \(t=(z-x)/X\), \(Y=y-y_0=Xv\), and \(d=\epsilon u/(1+\epsilon)\). The exact perturbation of the dark star at the old edge point is \(V(0,y_0,0)=-i\epsilon a u/(1+\epsilon)=d(1-iu)\). The limiting normalized bright factor at \(u=X=Y=0\) is \(\epsilon B_0\) with \(B_0=-(t+i)/2\). The linear dark expression is \(d+X D_\epsilon\), \(D_\epsilon=t/2+i[(1+\epsilon)v-1/2]\). The leading full physical source at fixed \(\epsilon\) has the sixth-degree term \(X^6 N_{6,\epsilon}(t)\), independent of \(v\): row pair degree \(i+k+p\ge5\), total pair-plus-dark degree at least six, and equality only with \(q=0\). Terms of degree at least seven do not enter the leading \(|u|^{-2}\) coefficient. The common factor \(N_{6,\epsilon}\) is the Euler-normalized physical numerator, not the stripped rational angular numerator.

Put \(p=11/2\) after analytic continuation from the relevant convergent strips. The \(v\)-pushforward gives
\[
 -\frac{4}{9(1+\epsilon)}(Xw/2-d)_+^{-9/2},\qquad w=-t,
\]
in its principal homogeneous sense. For the remaining \(X^{3/2}dX\) and angular \(w\) integration, introduce Mellin exponent \(A-1\) in \(X\). In the common ordinary strip \(0<A<1,\ A+1<p<2\) the double integral can be exchanged after longitudinal pushforward. At \(d>0\), only \(w>0\) contributes; its beta factor is \(B(2-p,p-A-1)\). At \(d<0\), the positive \(w\) half has factor \(B(A,p-A-1)\) and the negative half has \(B(A,2-p)\). The corresponding moments are over \(|w|^{-A}\). At \(A=5/2,p=11/2\), the three beta values are \(4/35,4/35,0\), respectively. The transverse and endpoint finite parts are the continued values, not ordinary iterated integrals at the final exponents.

Thus both sides have the same leading coefficient \(\mathcal C_\epsilon/u^2\). Let
\[
 M_\epsilon=\mathrm{FP}\int_0^1
 N_{6,\epsilon}(-w)w^{-3/2}(w-i)^{-11/2}\,dw .
\]
Keeping the positive cube Jacobian and replacing \(d^2\) by \(\epsilon^2u^2/(1+\epsilon)^2\) yields
\[
 \mathcal C_\epsilon
 =-\frac{2(1+\epsilon)}9\,2^{8}\frac4{35}\,
      \epsilon^{-15/2} M_\epsilon .
\]
The exact fixed-to-double-scale Euler match gives \(N_{6,\epsilon}=\epsilon^{21/2}e^{-9i\pi/4}(A_6+o(1))\) coefficientwise; \(A_6\) is the signed first radial polynomial from the earlier order-three reconstruction. The exact complete angular moment with \(A_6(-w)\) in place of \(N_{6,\epsilon}\) is \(8(25-38i)/(135135\sqrt{1-i})\), using \(h^2=w/(w-i)\) so the primitive has no log. Hence
\[
 \mathcal C_\epsilon=\epsilon^3(C+o(1)),\qquad
 C=-\frac{16384\,2^{-1/4}e^{-i\pi/8}(25-38i)}{42567525}\ne0 .
\]
The standalone replay verifies both beta sides, this exact angular moment, the normalization and the two-form Jacobian.

## Why the actual transverse cap has this leading coefficient at fixed ε

Take a smooth local physical cap, one near the joint edge, supported in \(X\) and \(|Y|\) sufficiently small for this fixed positive \(\epsilon\); reflect it for the other edge. For \(u\ne0\) use the ordinary isolated-star principal finite parts (including single-face crossings), without a joint-edge subtraction. Set \(\rho=X/|d|\). On compact \(\rho\) bands and bounded \(v\), the exact normalized stars and numerator converge in smooth local charts to the frozen expressions, and all error coefficients converge, since \(\epsilon\) is fixed here. The bright companion stays uniformly offcut and nonzero after division by its positive \(X\) scale. At the limiting projected face crossing \(\rho=2\), the dark zero hits \(t=-1\) for \(d>0\) and \(t=+1\) for \(d<0\); the real derivative with respect to \(\rho\) at the crossing is \(t/2=\mp1/2\), and the imaginary \(v\) derivative is nonzero. Use \((\Re V,\Im V,t)\) as coordinates there (after positive normalization). The physical angular face is the fixed boundary \(t=\pm1\), so integration in this remaining coordinate gives a smooth transverse test. This proves convergence in the canonical face chart and justifies the continued projected value; treating the projected \(\rho=2\) singularity as an ordinary iterated integral would be incorrect.

The following uniform-in-small-\(u\) tails at this fixed \(\epsilon\) justify removing the auxiliary blown-up compacts after multiplying by \(d^2\).

* For \(\rho\ge L\) and \(X\) still in the cap, \(d/X\) is small. The exact angular dark pole is interior with uniformly regular charts; the normalized bright power is off cut. The tested angular density is bounded by \(C_\epsilon X^{-3}\). On \(|v|\gg1\) this bound uses the physical exact row estimates: if \(d_{\rm b}=i+k+p\), then \(d_{\rm b}\ge5,\ d_{\rm b}+q\ge6\), and
  \(X^{d_{\rm b}+q-6}|v|^{q-p}\le C_\epsilon |v|^{1/2-d_{\rm b}}\)
  because \(|Xv|=|Y|\) stays in the cap. Both stars are regular there, with \(|U|\asymp_\epsilon X,\ |V|\asymp X|v|\). The large-\(\rho\) contribution after the \(d^2\) weighting is at most \(C_\epsilon L^{-2}\).
* On any compact \(\rho\) band with positive lower endpoint, the same \(|v|^{-9/2}\) majorant applies as soon as \(|v|\) exceeds a sufficiently large band-dependent number (the shift \(d/X\) is then bounded). Thus the angular cutoff can be removed uniformly before or after taking the scaled limit.
* For \(X\le\eta_1 |d|\) with \(\eta_1\) small, choose the physical \(|Y|\) cap radius sufficiently small relative to \(\epsilon\). The real part of \(V\) then has the sign of \(d\) and magnitude comparable to \(|d|\), uniformly: its \(uY\) correction is dominated by the leading displacement and its \(X\) correction is \(O(\eta_1|d|)\). Also \(|V|\asymp_\epsilon |d|+|Y|\) and \(|U|\asymp_\epsilon X\). There is no pole in this joint small-\(\rho\), arbitrarily large-\(v\) range. For \(q\le4\), integrating \((|d|+|Y|)^{q-p}\) over \(Y\) gives \(O_\epsilon(|d|^{q-p+1})\). Including \(X^{d_{\rm b}}\), the inverse bright star and positive measure \(X\,dX\,dt\,dY/2\) bounds the contribution after \(d^2\) weighting by \(C_\epsilon\eta_1^{d_{\rm b}-7/2}|d|^{d_{\rm b}+q-6}\), at most \(C_\epsilon\eta_1^{3/2}\). Terms \(q\ge5\) have bounded \(Y\)-integral and are negligible in the weighted limit. This is a joint tail bound, not an exchange of the \(v\to\infty\) and \(\rho\to0\) limits.

At \(u=0\) the only joint zeros at fixed \(\epsilon\) are the two known reflected edges. Away from these caps, the bright/dark rays have nonzero, off-cut companions; ordinary axis collars have the exact pair margin and regular companions; the pure vertices have their usual isolated bright or dark quadratic pole. These facts persist on the compact complement for small \(u\). The face crossings created as \(u\) changes sign are precisely those inside the caps already addressed. Thus no other \(u^{-2}\) piece is omitted by the local scales. Exact signed source reflection with positive split volume makes the opposite cap's coefficient identical, so the full fixed-\(\epsilon\) fibre on this transverse approach has leading \(2\mathcal C_\epsilon/u^2\).

## Consequence and limits of the transverse obstruction

The actual two-form multiplier on the chosen surface is \(W(a,b)[-a(1+iu)/(1+a)]\,du\wedge d\epsilon\). At \(u=0\) its leading factor is \(-\sqrt2(1+i)\epsilon^{-9/2}/32\), nonzero. It multiplies both \(u\) signs with the same limiting orientation and phase, and the two edge coefficients add. Hence ordinary signed integration and absolute integration across \(u=0\) fail; even symmetric principal value does not remove an even nonzero \(u^{-2}\) term. The assertion also holds on a genuine two-dimensional patch with \(\epsilon\) in a sufficiently small fixed compact positive interval, since estimates at fixed \(\epsilon\) are uniform on such an interval and its leading phase can be confined to a common half-plane. Removing this leading piece would require a **second-order distributional Hadamard finite part** in \(u\) (and possible subleading subtractions), not a principal value or the existing common-X subtraction at the single exceptional point. No existence or uniqueness of that additional outer prescription is claimed.

For orientation on the logarithm: in the *frozen Taylor model* through radial degree two, the overlap \(R\gg |u|\) gives the tested/all-angle term \(-\Gamma_{\rm edge}\log|u|\), with the [previously computed full edge coefficient](COMPLETE_NEGATIVE_EDGE_LOG_COEFFICIENT.md). A logarithm alone is locally integrable in \(u\). The actual leading transverse obstruction above is the even power pole, so a claim about joint integration of the log cannot bypass it. The complete nonlinear subleading transverse log, and a contour homologous to the physical positive domain that avoids or pairs these singularities, are not determined here.

Replay: the standalone script checks the exact whole-angular frozen residue, its two beta continuations, the fixed sign and the real two-surface Jacobian. The analytic compact/tail comparison is proved above, not inferred from the replay.

Independent cold symbolic replay reproduced equal lateral beta residues, the exact signed whole-angle coefficient, and the transverse orientation.
