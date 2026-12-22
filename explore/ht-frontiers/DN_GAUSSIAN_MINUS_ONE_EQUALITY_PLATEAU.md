# Exact equality minus-ray plateau and the finite-slope jump for the physical Gaussian a=−1

**Result.** In the actual unsubtracted normalization \(\mathcal A=(96\sqrt\pi/5)xF_H\), for the same compensated Gaussian and fixed signed source a=−1, its genuine reflected minus-ray plateau is
\[
 P_\infty=-U_0^-(1)
 =\frac{605\pi}{4096}\operatorname{erf}(1)
    +\frac{1811\sqrt\pi}{6144e}
    -\frac{149\pi}{768}\operatorname{erfc}(1).
\]
This scalar is positive and about .4873611147. By the exact slope normalization in the published [finite-slope normalization](mixed_two_odd_boundary/gaussian_radius_covariance/MIXED_EAR_DN_GAUSSIAN_J_FINITE_CONSTANTS_AND_CUBE_ROOT_RATE.md), the actual finite-slope jump is \(C_+-C_-=(16/5)P_\infty\), now in closed form. This calculation does not determine the cutoff-convention finite part J.

## Physical plateau reduction

Use the actual signs and angular definitions from the equality finite-slope and second-tail packets in the [equality source packet](mixed_two_odd_boundary/gaussian_radius_covariance/). Set \(d=\theta(1-\theta)\), \(F=1/2+\theta\), \(h(x)=\int_0^x e^{-r^2}dr\). At equality
\[
 U_0^-(1)=2\int_0^\infty \frac{e^{-4L}}{\sqrt L}
       \int_0^1 F^3h\!\left((1-2\theta)\sqrt{L/(L+d)}\right)\,d\theta\,dL .
\]
Reflect \(\theta\leftrightarrow1-\theta\) and write \(m=|2\theta-1|\). Since h is odd, the difference of angular weights is \((1+m/2)^3-(1-m/2)^3=3m+m^3/4\), and the angular Jacobian \(1/2\) cancels the leading factor 2. Thus the positive \(P_\infty\) is the integral of this difference times \(h(m\sqrt{L/(L+(1-m^2)/4)})\). For fixed \(L>0\), swap the positive primitive integral: the condition on its variable \(0\le r\le1\) becomes \(m^2\ge r^2(4L+1)/(4L+r^2)\). Set \(y=4L\) and \(B=y(1-r^2)/(y+r^2)\). Integrating \(3m+m^3/4\) on the admitted interval gives \((13/8)B-B^2/16\). Hence
\[
 P_\infty=\tfrac12\int_0^1 e^{-r^2}\int_0^\infty
 e^{-y}y^{-1/2}\big[(13/8)B-B^2/16\big]\,dy\,dr .
\]
There is no signed quadrature, and Tonelli applies since \(0\le B\le1\).

## Resolvent and endpoint calculation

For \(r>0\), let \(E=e^{r^2}\operatorname{erfc}(r)\) and use the elementary Gamma resolvent
\(\int e^{-y}y^{-1/2}/(y+r^2)\,dy=\pi E/r\), where all y-integrals run from zero to infinity. It follows by one Laplace parameter or the Gaussian resolvent. Differentiating with respect to \(r^2\) gives the square resolvent; this yields
\[
\begin{split}
 \int e^{-y}y^{-1/2}\frac{y}{y+r^2}\,dy
   &=\sqrt\pi-\pi r E,\\
 \int e^{-y}y^{-1/2}\frac{y^2}{(y+r^2)^2}\,dy
   &=\sqrt\pi(1+r^2)-\pi(3r/2+r^3)E .
\end{split}
\]
Both extend continuously at zero. Substitution gives
\[
 P_\infty=\frac{\sqrt\pi}{32}\int_0^1
 (25-25r^2+r^4-r^6)e^{-r^2}dr+
 \frac{\pi}{64}\int_0^1(-49r+48r^3-r^5+2r^7)\operatorname{erfc}(r)\,dr .
\]
For the erfc term integrate by parts using
\(V=-49r^2/2+12r^4-r^6/6+r^8/4\), \(V(1)=-149/12\). The remaining Gaussian polynomial becomes \(25-(99/2)r^2+13r^4-(7/6)r^6+r^8/4\). With \(I_n=\int_0^1r^{2n}e^{-r^2}dr\), the recurrence is \(I_n=(2n-1)I_{n-1}/2-1/(2e)\); the combination equals \((605/64)I_0+1811/(192e)\) and \(I_0=\sqrt\pi\,\operatorname{erf}(1)/2\). This gives the stated closed form; the rational recurrence reductions were separately checked exactly.

## Local physical consequence

The exact stronger equality collar gives the original value form
\[
 \mathcal A(1+\delta)=\mathcal A(1)-2k\delta\log(1/|\delta|)
     +(\overline C-2k)\delta+\frac85 P_\infty|\delta|
     +O(\delta^2[1+\log(1/|\delta|)]),
\quad \overline C=(C_++C_-)/2.
\]
The coefficient of the **even** absolute-value cusp is therefore exact without evaluation of J. In particular the symmetric second difference kills the odd logarithmic and linear terms:
\[
 \mathcal A(1+s)+\mathcal A(1-s)-2\mathcal A(1)
     =\frac{16}{5}P_\infty s+O(s^2[1+\log(1/s)]).
\]
This is an equality-sector statement, not a far or small width asymptotic. It supplies a rigorous positive symmetric cusp coefficient for the actual observable. The result is analytic; it does not depend on numerical quadrature.
