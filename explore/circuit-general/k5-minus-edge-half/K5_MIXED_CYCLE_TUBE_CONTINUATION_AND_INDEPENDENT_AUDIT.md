# Independent coefficient audit and exact monodromy of the integrated finite tube

This verifies the logarithm in K5_MIXED_CYCLE_PRIMITIVE_SUM_INTEGRATED_AXIS_TUBE.md and the finite odd constant in K5_MIXED_CYCLE_PRIMITIVE_SUM_FINITE_PARITY_SUBTRACTION.md by different calculations. It then gives a complex continuation of the genuinely integrated compact tube, distinguishing it from a global-period claim.

## Audit of the radial log and analytic coefficient

Fix s>B>0 and \(f(u)=s\sqrt{B^2-u}/(s^2-u)\). Differentiate \(E(\delta)=\int_{\sqrt\delta}^B\sqrt{r^2-\delta}f(r^2)dr\) for positive δ; the moving endpoint has zero density and the derivative is locally integrable. Directly,
\[
 E'(\delta)=-\tfrac12 f(0)\operatorname{arcosh}(B/\sqrt\delta)
            -\tfrac12\int_{\sqrt\delta}^B
           \frac{f(r^2)-f(0)}{\sqrt{r^2-\delta}}\,dr.
\]
In the second term the interval \([\sqrt\delta,2\sqrt\delta]\) contributes \(O(\delta)\) since the numerator is \(O(r^2)\), while above it ordinary domination applies. Therefore the second term tends to the convergent \(-\frac12\int_0^B(f(r^2)-f(0))\,dr/r\). The first term expands as \((f(0)/4)\log\delta-(f(0)/2)\log(2B)+O(\delta)\). Integrating back in δ inserts the additional analytic term \(-f(0)\delta/4\). Since the remaining integral equals \((B/s)\log2-(c/s)\arctan(B/c)\) for \(c^2=s^2-B^2\), this yields independently \(H_0=B/(4s)\) and \(D=-B/(4s)-(B/2s)\log(4B)+(c/2s)\arctan(B/c)\). The elementary radical identity for the odd fiber is analytic across this small δ neighborhood. No radial analytic coefficient is altered when passing from the finite even residual to the original parity difference except subtracting the stated analytic odd part.

## Audit of the finite odd subtraction constant without the Green-kernel ODE

Let \(L(v)=F(v)+\frac12 d(\Phi(v)/k(v))/dv\), with \(F(v)=\ell+v\Phi(v)/k(v)\), \(\ell=\log2\), \(k(v)=\sqrt{1-v^2}\), \(\Phi(v)=\pi/2+\arcsin v\). Direct elementary primitives are
\[
 \begin{aligned}
 M_0(v)&=(\ell+1)v-\Phi(v)k(v)+\Phi(v)/(2k(v)), &M_0'&=L,\\
 M_1(v)&=(\ell/2+1/4)v^2-1/8+v^3\Phi(v)/(2k(v)), &M_1'&=vL.
 \end{aligned}
\]
Using \(K(u,v)=(1+u)(1+v)\) for \(v<-u\) and \((1-u)(1-v)\) above that point, combine the boundary evaluations before taking the limits. The two finite endpoint limits are \((M_0+M_1)(-1)=-\ell/2-7/8\), \((M_0-M_1)(1)=\ell/2+7/8\); the cross-point contributes \(2uM_0(-u)+2M_1(-u)\). The sum gives
\[
 \int_{-1}^1K(u,v)L(v)\,dv=(\ell+3/2)(1-u^2)-u k(u)\Phi(-u).
\]
With \(\theta=\Phi(u)\) this is exactly the integrand factor from the prior audit, and the remaining elementary trigonometric integral gives \(4\sqrt\pi[(4/3)\ell^2+(26/9)\ell-10/27]\). In particular no omitted endpoint term arises from the singular derivative of the \(B_0\) primitive.

## Complex continuation of the integrated tube radius

In the compact center box \(\mathcal C\) and two contrasts \((\xi,\eta)\), the subtracted density has the jointly analytic-log form \(G(m,R,\xi,\eta)+\delta h(m,R,\xi,\eta)\log\delta\), \(\delta=\xi^2+\eta^2\), with joint analytic germs in the contrast variables of uniform radius on the real compact center. Modifying G by the analytic elementary odd fiber gives the same form for the physical positive sum. Define \(\bar G(z)\) and \(\bar h(z)\) by average over the circle \((\xi,\eta)=\sqrt z(\cos\theta,\sin\theta)\), followed by integration over \(\mathcal C\) in \(dm\,dR\). Uniformly convergent Taylor series and the vanishing of all odd total degree circle moments show that these are well-defined holomorphic germs in z independent of a square-root branch. In particular \(\bar h(0)=\int_\mathcal C h_0\,dm\,dR>0\).

For a real disk radius parameter \(\Lambda=\epsilon^2\), the actual tube integral is therefore
\[
 T(\Lambda)=\pi\int_0^\Lambda\bigl[\bar G(z)+z\bar h(z)\log z\bigr]\,dz.
\]
This formula gives an exact analytic continuation to the universal cover of a sufficiently small punctured Λ disk by termwise integration; no complex spatial domain is required. More explicitly, if \(b_n\) are the power-series coefficients of \(\bar h\), then the log part of T is
\[
 \pi\sum_{n\ge0}b_n\Lambda^{n+2}
 \left(\frac{\log\Lambda}{n+2}-\frac1{(n+2)^2}\right).
\]
The jump on one counterclockwise loop in Λ is
\[
 \Delta T(\Lambda)=2\pi^2i\int_0^\Lambda z\bar h(z)\,dz
   =\pi^2i\,\bar h(0)\Lambda^2+O(\Lambda^3)\ne0
\]
as a germ. One loop in ε winds Λ twice. This is an exact statement for an integrated family, not only a fixed-shape residue. However Λ is the imposed tube boundary: the real complement equals the finite whole period minus T on the positive interval, and therefore has the opposite monodromy when analytically continued by that identity. The uncut constant has no Λ parameter. These facts forbid inferring nontrivial monodromy of the full period in Λ or an arithmetic obstruction from this cutoff family alone.

