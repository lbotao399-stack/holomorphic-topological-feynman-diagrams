# Two-site B: explicit regulator-free near-collision batch

Scope: actual positive two-site spare coefficient of fixed canonical
mixed K5 label 2244343341. With the corrected half edge yu its
coefficient is \(8\pi\sqrt\pi B\), where
\[
 B=\iint e^{-d(p,q)}\rho(p)\rho(q)\,dA(p)dA(q),\qquad
 \rho=(2/\pi)(P_0P_3)^{3/2}P_5
\]
on hyperbolic two-space. This gives a rigorous small effort,
explicit inner distance batch, not a completely new B enclosure or
any whole-period number; the distance complement must be charged
on its own support.

Put \(B_{<\delta}=\iint_{d<\delta}e^{-d}\rho(p)\rho(q)\,dA_p dA_q\).
The exact L² norm \(\|\rho\|_2^2=15/(1024\pi)\) has the following independent arithmetic check. Its upper-half-plane expression is
\(1/(16\pi^2)\int y^6/[(x^2+y^2)^3((x+1)^2+y^2)^2]\,dx\,dy\).
Combining the two denominators with \(12t^2(1-t)\), shift x by
\(1-t\); the upper-half-plane polar angular moment is
\(\int_0^\pi\sin^6\theta\,d\theta=5\pi/16\), the radial integral
\(\int_0^\infty r^7/(r^2+t(1-t))^5dr=1/[8t(1-t)]\).
Multiply and integrate \(12t^2(1-t)\) to recover the stated norm.

For any nonnegative bounded radial kernel \(k\) with
\(K=\int k(d(p,q))\,dA_q<\infty\) constant in p, we have the exact
symmetric energy identity
\[
 \iint k\,\rho(p)\rho(q)\,dA_p dA_q
 =K\|\rho\|_2^2-\tfrac12\iint k(\rho(p)-\rho(q))^2\,dA_p dA_q.
\]
The two first square terms each integrate to \(K\|\rho\|_2^2\);
Fubini is justified by the positive \(L^2\) bound. There is no
sign assumption on the difference in its square.

The logarithm of \(\rho\) is 4-Lipschitz, since the logs of individual
Poisson kernels are 1-Lipschitz and powers sum to 4. For positive
numbers \(a,b\),
\[
 (a-b)^2/(a^2+b^2)=1-\operatorname{sech}(\log(a/b))
 \le \tfrac12\log^2(a/b).
\]
For \(|t|<\sqrt2\), \(\cosh t\le(1-t^2/2)^{-1}\) follows
coefficientwise from \((2j)!\ge2^j\); for larger t the conclusion
is immediate. Therefore the energy correction is bounded above
by \(8\|\rho\|_2^2\int k(d)d^2\,dA\).
For \(k=e^{-d}\mathbf1_{d<\delta}\), \(e^{-r}\sinh r\le r\)
and the radial area is \(2\pi\sinh r\,dr\).
An explicit entirely global bound is
\[
 C_\delta-\frac{15}{256}\delta^4
 \ \le B_{<\delta}\le C_\delta,\qquad
 C_\delta=\frac{15}{512}\left(\frac{\delta}{2}
                       +\frac{e^{-2\delta}-1}{4}\right).
\]
In particular the uncertainty drops quartically even though the
positive close mass itself is quadratic. The same method works
with a positive radial taper (replace the two explicit radial
moments); it is not specific to a sharp cut.

The exact Python standard-library replay
[radial enclosure checker](ht_mixed_K5_B_radial_collision_charge_20261221.py),
SHA 9448105a6f6e5660bca740aecda3efa3d25a895a561184df0e5c39d94f0d0679,
run with no arguments using Python 3, uses rational alternating
exponential bounds and prints outward grid endpoints:
\[
\begin{array}{c|c|c}
\delta & \text{lower} & \text{upper}\\
1/8&.000196638120640&.000210943235387\\
1/16&.000054014884805&.000054908954478\\
1/32&.000013955811173&.000014011690529
\end{array}
\]
Widths include all rounding. At delta 1/16 the error is below
\(9.0\,10^{-7}\), while treating the whole close region as
omitted costs above \(5.4\,10^{-5}\). The complement can be
represented as exact distance chambers or with a complementary
radial taper. Standard box guards alone cannot subtract this
whole known ball mass from an overlapping, previously omitted
irregular union. For a complete new B value, use disjoint
support or a partition of unity and separately control
transition cells; no such replay is asserted here.
