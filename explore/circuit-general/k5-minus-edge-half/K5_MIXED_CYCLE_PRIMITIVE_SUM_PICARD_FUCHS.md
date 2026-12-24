# Explicit local Picard–Fuchs equation for the physical even fiber

Use the exact symmetric shape \(a=(1+t)/2,\ b=(1-t)/2,\rho=\sigma=1\) and \(\delta=t^2\) from the physical monodromy note. The coincident anchor perimeter has square
\[
 h=s^2=\frac{\delta+5+\sqrt{\delta^2+6\delta+25}}2,\qquad
 \delta=d=\frac{h(h-5)}{h-1};\qquad h(0)=5.
\]
Set \(u=r^2\) and \(v^2=p(u)=u(u-d)(u-d-4)\). The two equal-anchor even angular terms become, up to a fixed phase of modulus one, the open integral of \(s\,\omega\), where
\[
 \omega=\frac{(u-d)(u-d-4)}{(u-h)v}\,du .
\]
The physical \([d,d+4]\) open fiber is one half of a closed branch-cycle integral; factors independent of h do not affect its equation. Put
\[
 \omega_0=\frac{du}{v},\quad \omega_1=\frac{u\,du}{v},\quad
 \omega_2=\frac{\lambda\,du}{(u-h)v},\qquad
 \lambda=\frac{4h}{h-1}.
\]
As \(p(h)=\lambda^2\), \(\omega_2\) has constant residues ±1. Polynomial division gives the residue-normalized output
\[
 \Omega=\frac{h-1}{4}\omega
       =\omega_2+\frac{-h^2+5h+4}{4}\omega_0+\frac{h-1}{4}\omega_1.
\]
Thus the scalar solved for below is \(Y(h)=(h-1)E_{\rm sum}(h)/(4\sqrt h)\), up to the constant cycle phase/normalization.

## Exact differential reduction

Write \(D=h^2-h-4\), and
\[
 K=\frac{h^2-2h+5}{2(h-1)^2},\quad
 L=-\frac{h^2-2h+5}{2h(h-5)D},\quad
 r_0=\frac1{2(h-1)},\quad
 q_0=\frac{9-h}{2(h-5)D}.
\]
In algebraic de Rham cohomology away from the poles,
\[
 \omega_0'=L\omega_1,\qquad
 \omega_1'=K\omega_0,\qquad
 \omega_2'=r_0\omega_0+q_0\omega_1
\]
(prime is \(d/dh\)). A short verification avoids integration: for an integrand \(F/v\), its h derivative is \((F_h-Fp_h/(2p))/v\). Subtract the exact \(u\)-derivative of \(R/v\). Choose \(R\) of degree at most two at infinity and interpolate \(R(e_i)=-e_i'F(e_i)\) at the three roots \(e_i=0,d,d+4\); this cancels the simple poles at the roots. For \(F=\lambda/(u-h)\), first prescribe the simple part \(-\lambda/(u-h)\) in R, canceling the double pole of \(F_h\); its remaining simple pole vanishes by \(\lambda'= (p_h+p_u)|_{u=h}/(2\lambda)\). Add the degree-two interpolation polynomial to satisfy the same root values. The remaining numerator is at most linear in u. For \(F=1\) the polynomial R has quadratic coefficient \(d'/[d(d+4)]\) and linear coefficient \(-(2d+4)d'/[d(d+4)]\). For \(F=u\) it is just \(-d'u\). For \(F=\lambda/(u-h)\) the polynomial part has quadratic coefficient \(h(h-9)/(d(d+4)(h-1)^2)\), and the sum of its linear coefficient plus \((2d+4)\) times its quadratic coefficient is \(1/(h-1)\). Substitution gives the displayed three reductions.

## Explicit monic scalar operator

Define the rational functions
\[
 a=\frac{-3h^2+12h-1}{8(h-1)},\qquad b=\frac{3h-1}{8h},\qquad
 c=a'+bK,\quad f=b'+aL,\quad k=c'+fK,\quad \ell=f'+cL .
\]
Thus \(\Omega'=a\omega_0+b\omega_1\), \(\Omega''=c\omega_0+f\omega_1\), \(\Omega'''=k\omega_0+\ell\omega_1\). Exact determinant simplification gives
\[
 \Delta=af-bc
 =\frac{3h^4-28h^3+72h^2-112h-15}
        {32h^2(h-5)(h^2-h-4)} .
\]
The order-three operator is explicitly
\[
 \left[
 \partial_h^3-\frac{\Delta'}{\Delta}\partial_h^2
 -\frac{k f-\ell c}{\Delta}\partial_h
 \right]Y=0.
\]
The derivative-only form records constant periods in the full system: \(\Omega\) has constant residue, and its derivative is a period in the elliptic rank-two block. The coefficient of \(\partial_h^2\) uses \(a\ell-bk=\Delta'\), the trace-zero identity for that block. This is an upper-order statement for the particular physical solution, not a scalar minimality proof. It pulls back to order at most three over \(\mathbb Q(t,h)\), replacing \(\partial_h\) by \((dh/dt)^{-1}\partial_t\) on unramified local shape charts, followed by the displayed normalization factor. If rational coefficients in t alone are demanded, restriction of scalars supplies an order bound six; no scalar apparent-singularity census for that order-six descent is claimed.

## Apparent singularities and subtraction

The four roots of \(N(h)=3h^4-28h^3+72h^2-112h-15\) are simple and disjoint from \(0,1,5\), the roots of D, and infinity. Squarefreeness follows already modulo 7: \(N=3h^4+2h^2+6\), \(N'=h(5h^2+4)\) have no common root. The remainder mod D is \(-153h+221\), which has no common zero with D. At every root of N the first-order period system is ordinary, so the scalar poles there are apparent. The cyclic evaluation rows \(\Omega,\Omega'\) remain independent because the former has residue coefficient one and a,b never vanish together. The cyclic Wronskian has a simple zero by \(\Delta\), so the three local scalar exponents are \(0,1,3\): two solutions can be chosen of orders 0 and 1, and the third analytic solution has order determined by the Wronskian. Actual family degenerations are supported at \(h=0,1,5\), roots of D and infinity: \(d\) hits \(0,-4,\infty\) there and the cubic family \(j=16(d^2+4d+16)^3/[d^2(d+4)^2]\) has poles. On the algebraic t cover no extra apparent loci arise from an ordinary unramified h patch. At \(h=1\pm2i\), d′ vanishes and the projection to t ramifies, so h rather than t is an ordinary local coordinate there.

The shared radial subtraction is identically zero along the specified local physical deformation because both anchor radii remain inside its fixed cutoffs. It therefore does not change the even-fiber equation or its leading logs locally; this does not extend to arbitrary piecewise-cutoff charts. The original even-minus-odd positive expression subtracts an algebraic elementary shape function, not the same cyclic observable. No PF claim about the fully integrated constant follows.
