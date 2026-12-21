# Complete angular common-X logarithmic coefficient of the negative edge

For the fixed negative family \(a=i\), \(T=-i\epsilon\), \(b=(T-i)/(1+i)\), use the prescribed common physical radial variable \(X=x+z\) at the exceptional edge and its reflected \(X\) at the opposite edge. Let \(G_{2,\epsilon}^{\mathrm{edge}}\) be the coefficient of \(-\log\delta\) in the local radial subtraction for the *complete actual edge*, with a physical localization equal to one near that edge. Unlike the earlier tested angular witness, its angular pairing is over the whole \(t\in[-1,1]\), \(v\in\mathbb R\) blowup, with no angular test suppressing any sign. Then
\[
 G_{2,\epsilon}^{\mathrm{edge}}
   =\epsilon^3(\Gamma_{\mathrm{edge}}+o(1)),\qquad
 \Gamma_{\mathrm{edge}}=
 \frac{512\,2^{-1/4}e^{-i\pi/8}(337915+4166i)}{42567525}\ne0 .
\]
This is one edge. The reflected radial prescription has the same coefficient exactly, so the sum of the two actual edge logarithmic coefficients is asymptotically twice this value. No assertion follows about the complete fibre's other subleading \(\epsilon\)-terms, or about a two-dimensional complex outer integration.

## Why the angular integral is the actual complete source coefficient

The [previously proved compact common-X matching](NEGATIVE_DOUBLE_SCALE_COMMON_X_MATCH.md) gives \(\epsilon^{-3}G_{2,\epsilon}(t,v)\to\gamma_2(t,v)\) as angular distributions on bounded \(v\) sets. Here \(\gamma_2=\frac12 e^{-9i\pi/4} B_0^{-p}D_0^{-p} C_8\), \(p=11/2\), \(B_0=-(t+i)/2\), \(D_0=t/2+i(v-1/2)\). The Gaussian polynomial \(C_8=A_8-p(Q_0/B_0)A_7+\frac{p(p+1)}2(Q_0/B_0)^2A_6\) is formed from the full signed order-three polynomial \(P_3\), using the exact Euler E=2 cancellation; \(Q_0=-(t+i)v/2+i(1-t^2)/4\). The replay reconstructs \(P_3\), not merely a single local witness.

The [scaled common-X growing-overlap proof](COMPLETE_NEGATIVE_COMMON_X_PHASE.md) in the \(y\)-superdominant chart gives the uniform ordinary bound \(|\epsilon^{-3}G_{2,\epsilon}(t,v)|\le C|v|^{-5/2}\) for large \(|v|\), uniformly on the full closed \(t\)-strip. This is the order-two \(R\)-derivative of the scaled family after dividing by \(\epsilon^3\), not a fixed-detuning bound with a hidden \(\epsilon\)-dependent constant. Specifically, each scaled row is \(R^m H_\epsilon\) with \(m=i+k+p+q-6\), \(i+k+p\ge5\), and the lowest \(\epsilon^2\) terms are subtracted by their exact shared polynomial cancellation before factoring \(\epsilon^3\). The \(\epsilon\) divided difference does not change the \(v\) derivative powers, since the scaled dark derivative and its magnitude are both of order \(|v|\) on that tail. Thus the compact-limit error and the full tail can be controlled separately, proving convergence of the full angular coefficient to \(\int\gamma_2\,dt\,dv\). Smooth physical localizations equal to one near the edge have identical radial Taylor jets for every finite angular point; the uniform tail excludes an additional coefficient from \(v\) infinity. The absolute axis/end-strip estimates permit retaining \(t=\pm1\); the dark normal pole is interior in \(t\).

## Exact signed integration of the full limiting logarithmic coefficient

For \(t=-u<0\) put \(z=D_0=-u/2+i(v-1/2)\). Substitute \(v=1/2-iu/2-iz\) into \(C_8(-u,v)\), obtaining a degree-two polynomial \(\sum_{m=0}^2 H_m(u)z^m\), with exact Gaussian polynomials \(H_m\). In the complete \(v\)-pairing, a \(z^m\) insertion changes the dark exponent to \(\ell=p-m\). The principal primitive on each side of the cut gives zero for \(\Re D_0>0\), and the analytically continued angular distribution
\[
 -\frac{2\sin(\pi\ell)}{1-\ell}\left(\frac{u}{2}\right)^{1-\ell}
 \quad\text{on }u>0
\]
(with its homogeneous finite part at zero). To justify the projected identity rather than assume an illicit Fubini interchange, take each \(m\) term in its own absolute strip \(1<\Re\ell<2\). Then the \(v\) tails and joint local pole are both integrable. Meromorphic continuation in this single exponent gives the original principal angular finite part at \(\ell=11/2-m\). Each term has such a strip; the argument does not require a simultaneous absolute strip for all three polynomial degrees of the original source. Near the bounded \(t\)-endpoints only ordinary piecewise smooth cuts remain.

The other star is \(B_0=(u-i)/2\), off cut for \(u\in[0,1]\). For a monomial \(u^j\) in \(H_m\), with \(d=j+m\le8\), substitute \(h^2=u/(u-i)\) in the remaining signed moment. The differential before constants is exactly
\[
 2(-i)^{d-9}h^{2d-8}(1-h^2)^{8-d}\, dh.
\]
Only even powers of \(h\) occur. No logarithm appears in this primitive, and its zero homogeneous finite constant at \(u=0\) means evaluation only at \(h_1=1/\sqrt{1-i}\) with the branch coming from positive \(u\). The full exact polynomial sum, before the outer normal phase and the angular Jacobian half, is \(1024(337915+4166i)/(42567525\sqrt{1-i})\). Multiplying by \(e^{-9i\pi/4}/2\) yields the claimed \(\Gamma_{\rm edge}\).

## Scope of the noncancellation

The exact edge sum is nonzero for all sufficiently small positive \(\epsilon\) in this fixed negative family. Cube reflection preserves the physical positive measure, angular labels and signed source, so two reflected edges add. In particular the coefficient of their common \(-\log\delta\) radial subtraction, pulled back as the conditional b-density (obtained by contracting the physical outer two-form with the transverse vector, not by pulling the two-form back to a line) at \(a=i\), has a nonzero \(\epsilon^{-3/2}\) asymptotic after the released outer weight. This is a full **edge-counterterm** claim rather than a compact-test witness. Constant radial rescaling near the two edges can therefore produce the same leading weighted obstruction in a scheme difference. It still does not compute a full renormalized fibre subleading \(\epsilon^3\log\epsilon\) coefficient: other longitudinal ranges of an already finite \(\epsilon\)-family are not included in this edge coefficient. The literal pullback of the outer two-form to a one-dimensional slice is zero and genuine contour comparisons remain open.

Replay: use the previously validated exact compact Rows pickle. The companion re-derives the actual source, exact \(C_8\), all longitudinal monomial primitives and the complete signed sum; it gives no numerical integration or compact-patch assumption in the angular constant.

A cold replay on independently reconstructed compact source rows passed the source cancellation, overlap counterterms, and full angular coefficient checks.
