# Uniform integrated neighborhood expansion at the coalescing quartic axis

This gives a local integrated shape expansion for the finite primitive-sum remainder, not a full one-cosine antiderivative or a global arithmetic result. Use the four-shape chart and conventions of K5_MIXED_CYCLE_PRIMITIVE_SUM_RADIAL_STRUCTURE.md and its shared subtraction. For the axial coordinates a,b and transverse radii ρ,σ put
\[
 m=(a+b)/2,\qquad R=(\rho+\sigma)/2,\qquad
 \xi=a-b,\qquad \eta=\rho-\sigma,\qquad \delta=\xi^2+\eta^2 .
\]
The Jacobian of this change is one. Restrict centers to
\(\mathcal C=[2/5,3/5]\times[9/10,11/10]\) and take small contrast disks \(\delta<\epsilon^2\). The two quartic parameters are exactly \(A^2=\delta\), \(B^2=4R^2+\xi^2\). Both anchor perimeters \(s_\alpha\) exceed B uniformly on a sufficiently small neighborhood of this compact center box: at zero contrast they are \(2\sqrt{D_\alpha}\), with \(D_0=m^2+R^2\), \(D_1=(m-1)^2+R^2\), and \(m\) stays away from both anchors. All four anchor radii stay strictly between 1/2 and 2, so the common radial subtraction is identically zero on this tube. The odd elementary fiber is analytic there since all its nondegenerate square-root arguments remain bounded away from zero.

## Uniform expansion of one even angular term

For fixed parameters \(s>B>0\) and \(c=\sqrt{s^2-B^2}\), set
\[
 f(r^2)=\frac{s\sqrt{B^2-r^2}}{s^2-r^2},\qquad
 E(\delta;B,s)=\int_{\sqrt\delta}^{B}\sqrt{r^2-\delta}\, f(r^2)\,dr .
\]
Use the local log expansion proved in K5_MIXED_CYCLE_PRIMITIVE_SUM_PHYSICAL_MONODROMY.md, now uniformly over compact B,s with a positive gap, or subtract \(f(0)\) in a fixed small segment and expand its regular remainder. The expansion begins
\[
 E=E_0+\delta\!\left[\frac{B}{4s}\log\delta+D(B,s)\right]
   +O(\delta^2|\log\delta|),
\]
where
\[
 E_0=s[B-c\arctan(B/c)],\qquad
 D(B,s)=-\frac{B}{4s}-\frac{B}{2s}\log(4B)
           +\frac{c}{2s}\arctan(B/c).
\]
For the regular first derivative, subtract f(0)=B/s from the whole integrand. The constant piece gives \(-B/(4s)-(B/(2s))\log(2B)\) plus the logarithmic term. The remaining derivative is \(-\frac12\int_0^B[f(r^2)-f(0)]\,dr/r\). This last integral is exactly
\[
 \frac Bs\log2-\frac cs\arctan(B/c),
\]
by substituting \(y=\sqrt{B^2-r^2}\); the integrand then reduces to \(B/[s(B+y)]-c^2/[s(c^2+y^2)]\). This also proves the stated expressions without differentiating divergent terms under the integral. The odd angular part has
\[
 O(\delta;B,s)=\tfrac\pi2\left[s^2-\tfrac12(\delta+B^2)
               -\sqrt{(s^2-\delta)(s^2-B^2)}\right],
 \quad O_0=\tfrac\pi2(s^2-B^2/2-sc),\quad
 O_\delta=\tfrac\pi4(c/s-1).
\]

## Integrated contrast disk and exact nonzero coefficient

Let \(W=(4/\sqrt\pi)\rho\sigma/(|x|^2|x-e_1|^2|z|^2|z-e_1|^4)\) be the outer shape density. For the finite even remainder on this tube write the integrand as \(G+\delta h\log\delta\), with G,h analytic jointly in the contrasts and uniform in the center box. For the physical angular sum use G with the analytic odd term subtracted and the same h. Its leading log coefficient is
\[
 h_0(m,R)=\frac{R^3(D_0^{-1/2}+D_1^{-1/2})}{\sqrt\pi\,D_0^2D_1^3}>0 .
\]
At the central slice \(m=1/2,R=1\) this is \(4096/(3125\sqrt{5\pi})\), providing a direct exact normalization control. In the tube, integrating both contrasts and the center box yields
\[
 \begin{split}
 \int_{\mathcal C}\int_{\xi^2+\eta^2<\epsilon^2}
         (G+\delta h\log\delta)\,d\xi\,d\eta\,dm\,dR
  ={}&\pi\epsilon^2\!\int_{\mathcal C}G_0
     +\frac{\pi\epsilon^4}{2}\log(\epsilon^2)\!\int_{\mathcal C}h_0\\
    &+\epsilon^4\left[
        \frac{\pi}{8}\!\int_{\mathcal C}\Delta_{\xi,\eta}G|_0
         -\frac{\pi}{4}\!\int_{\mathcal C}h_0\right]
      +O(\epsilon^6|\log\epsilon|).
 \end{split}
\]
Taylor odd terms vanish on the disk; the estimates are uniform before the center integration. The contrast moments used are area \(\pi\epsilon^2\), second moment \(\pi\epsilon^4/4\) per direction, and \(\int\delta\log\delta=(\pi\epsilon^4/2)\log(\epsilon^2)-\pi\epsilon^4/4\). Thus the logarithm survives nontrivial shape integration, with an exact strictly positive coefficient integral.

For clarity, every displayed \(\epsilon^4\) coefficient is elementary as a function of the center variables. At contrast zero,
\[
 \Delta B=1/(2R),\quad
 \Delta s_\alpha=1/(2\sqrt{D_\alpha}),\quad
 \Delta W/W_0=1/D_1-1/(2R^2).
\]
Both B and \(s_\alpha\) have zero first contrast derivatives. The W identity follows because logs of the squared planar distances are harmonic away from their anchor, leaving only the radial \(\log\rho+\log\sigma\) Laplacian, and \(\nabla\log W=((m-1),R)/D_1\) there. For the even remainder set \(U=E_0\), \(V=D\); for the physical sum set \(U=E_0-O_0\), \(V=D-O_\delta\). Then
\[
 \begin{aligned}
 G_0&=W_0\sum_{\alpha=0}^1 U(2R,2\sqrt{D_\alpha}),\\
 \Delta G|_0&=
 (\Delta W)_0\sum_\alpha U+
 W_0\sum_\alpha
       \left[\frac{\partial_B U}{2R}+\frac{\partial_s U}{2\sqrt{D_\alpha}}+4V\right],
 \end{aligned}
\]
all evaluated at the displayed same center parameters. This does not claim an explicit polar-cosine antiderivative for the full finite remainder. It controls a compact two-parameter tube across the elliptic degeneration, not its complement or the arithmetic of the global period.

