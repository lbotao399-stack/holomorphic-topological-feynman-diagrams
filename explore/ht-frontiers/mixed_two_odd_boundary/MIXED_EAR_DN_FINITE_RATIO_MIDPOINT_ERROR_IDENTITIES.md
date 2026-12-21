# Validated finite-ratio midpoint identities for the separated physical kernel

These estimates support an efficient total finite-ratio quadrature in the two variables \(b\) and \(q=\sqrt L\) of MIXED_EAR_DN_FINITE_RATIO_SEPARATED_KERNEL.md. They replace first-order natural interval dependency in the outer variables by second-order midpoint errors. No sign conclusion is built into them.

## Ear derivatives in \(q\), without marker derivative blowup

For fixed split \(\theta\), fixed physical mean \(p\) and \(q>0\), a convolved \(g\) has the form \(E[g(p+\sqrt{\theta(1-\theta)}Y/q)]\), with \(|g|\le M\) and \(Y\) of density \(e^{-y^2}/\sqrt\pi\). Differentiate the scaled **Gaussian density**, not the marker. The first and second density scores are \((1-2Y^2)/q\) and \((4Y^4-6Y^2)/q^2\). Thus both convolved tanh and its derivative have absolute derivative bounds
\[
M(1,\,2/q,\,6/q^2)
\]
for orders \(0,1,2\). For the minus ear phase \(\phi=e^{-4w q^2}\), bounds on \((\phi,\phi',\phi'')\) over \([q_\ell,q_h]\) are
\[
e^{-4wq_\ell^2}\left(1,8wq_h,8w+64w^2q_h^2\right)
\]
at fixed w. These control \(D_w,P_w\) and their derivatives using the exact source moments \(\int F^4\) and \(a\int F^3\).

For \(G(q)=b^4/(b+wq^2)^5\) and \(d=b+wq^2\),
\[
G'/G=-10wq/d,\qquad G''/G=-10w/d+120w^2q^2/d^2 .
\]
The radial damping \(E=e^{-\alpha(q^2+b/w)}\), \(\alpha=(w-1)^2\), satisfies \(E'/E=-2\alpha q,\ E''/E=-2\alpha+4\alpha^2q^2\). The same formulas with \(\alpha=1\) apply to the exact leading cusp subtraction. For \(R=D-(q^2+b/w)P\), use \(R'=D'-tP'-2qP\) and \(R''=D''-tP''-4qP'-2P\). The midpoint remainder on a q cell of width h is \(h^3\max|[2GER]''|/24\), with the factor 2 from \(dL/\sqrt L=2\,dq\). These statements apply with the mixed shape exact or interval-enclosed at the fixed b, without using its sign.

## Shape and radial derivatives in \(b\)

The normalized active/passive shape has the exact exponential form
\[
\mathcal B_w(b)=\tfrac12 E_E[e^{-4bQ}+e^{-4b(1-Q)}]
 -\tfrac12 E_P[(1-2wb/z)\{e^{-b(4V+w/z)}+e^{-b(4(1-V)+w/z)}\}].
\]
Here \(Q\) is the active Beta variable and the mixed joint \(V,z\) is the native one. A mixed summand is \((1-2\rho u)e^{-u}\) with \(u=b\lambda\ge0\), \(0\le\rho\le1\). Direct differentiation and \(\sup_{u\ge0}u^j e^{-u}=(j/e)^j\) give the uniform bounds
\[
|\mathcal B_w|\le2,\qquad |\partial_b\mathcal B_w|\le(13/5)b^{-1},\qquad
|\partial_b^2\mathcal B_w|\le(61/10)b^{-2}
\]
on \(b>0\). In detail, the mixed first derivative after multiplication by b is \([-(1+2\rho)u+2\rho u^2]e^{-u}\), and the second after multiplication by \(b^2\) is \([(1+4\rho)u^2-2\rho u^3]e^{-u}\). Add the active maxima. The cusp root factor \(k\sqrt{wb}\) has relative derivative magnitudes \(1/(2b),1/(4b^2)\).

For fixed \(L\), \(|G'_b/G|\le4/b,\ |G''_b/G|\le25/b^2\), with \(G=b^4/(b+wL)^5\). The radix \(E=e^{-\alpha(L+b/w)}\) has relative derivatives \(\alpha/w,(\alpha/w)^2\) in magnitude. The future ear factor is affine in b, \(R=D-(L+b/w)P\), so \(R'_b=-P/w,\ R''_b=0\). These give an independent \(b\)-midpoint bound \(h^3\max|(G E\mathcal B_w R)''|/24\), and the analogous pin bound after replacing the shape factor and damping by the exact square-root pin and \(\alpha=1\). To combine, first approximate the q integral at fixed b with errors integrated over b cells, then approximate the resulting finite q-node sum in b. This order adds the two one-variable errors without any uncontrolled mixed derivative.

## Exact finite/pin separation inside the ear

When \(0<w<1,\Delta=1\), set \(A=\tanh p,\ B=\tanh(w\theta)\) for the unshifted Gaussian sample \(p=1-\theta+\sqrt{\theta(1-\theta)}Y/q\). Then \(H=1-A^2,\ h_-=(A-B)/(1-AB),\ H_-=H(1-B^2)/(1-AB)^2\). The pair identities
\[
\tfrac12(H_++H_-)-H
=-\frac{B^2 H[1-3A^2+A^2B^2(1+A^2)]}{(1-A^2B^2)^2},
\]
\[
(1-w)h_++(1+w)h_--2h=
-\frac{2H(AB^2+wB)}{1-A^2B^2}
\]
follow by differentiating or subtracting the tanh addition formulas. Add the exact \((e^{-4wL}-1)\) minus-ray correction to form \(D_w-D_0\) and \(P_w-P_0\). Thus the finite response minus its exact leading cusp integral can be enclosed as a common shape difference times the pin ear plus the true finite shape times the ear difference; this retains both cancellations before quadrature. Together with the monotone pin deficit in the erfcx scalar note, it is an exact cancellation device, not a fitted subtraction.
