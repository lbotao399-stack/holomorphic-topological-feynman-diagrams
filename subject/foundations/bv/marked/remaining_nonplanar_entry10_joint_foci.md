# Entry 10: explicit absolute enclosures for all four joint focal corners

Use the exact Cartesian amplitude \(1/(512\pi^2)\int d^3u\,d^3v\, H/|u-v|\) with the [simultaneous orientation average](remaining_nonplanar_entry10_four_variable.md). Let \(r_u,r_v\) be radii in balls centered independently at \(0\) or unit \(p\), with limits \(a,b\le1/4\). The bounds here are uniform in orientation and do not rely on averaging a full \(v\)-sphere before subtracting. They apply also to arbitrary trims of the indicated corners. The complementary outer and compact domains have not yet been enclosed.

From the earlier lower and upper Taylor estimates, everywhere in those real balls,
\[
 |U(u;p)|\le M_U/r_u,\quad
 |V(v;p)|\le M_0/r_v^2\quad(v\text{ near }0),\qquad
 |V(v;p)|\le M_p/r_v\quad(v\text{ near }p),
\]
with \(M_U=2(340)(65)=44200,\ M_0=1020,\ M_p=4000/3\). The \(U\) bound at either focus needs the exact same-center reflection: \(U(p-w;p)=-U(w;p)\), since the term \(z_pS_0\) vanishes in its determinant. Finiteness at coincidence uses \(|u_{\rm top}-v_{\rm top}|/|u-v|\le1\) before averaging, not a bound on a separate Coulomb factor.

The source is \(|z_u z_p(z_u+z_v)|\). Bound it in the four cases by \(r_u(r_u+r_v)\), \(r_u(1+r_u+r_v)\), \((1+r_u)(1+r_u+r_v)\), \((1+r_u)(2+r_u+r_v)\), respectively. Integrating the two volume measures explicitly gives the following absolute bounds, with row order \((u\textrm{ focus},v\textrm{ focus})\):
\[
\begin{array}{c|c}
(0,0)&\frac{M_U M_0}{32}(a^4 b/4+a^3b^2/6)\\
(0,p)&\frac{M_U M_p}{32}(1+a+b)a^3b^2/6\\
(p,0)&\frac{M_U M_0}{32}(1+a)(1+a+b)a^2b/2\\
(p,p)&\frac{M_U M_p}{32}(1+a)(2+a+b)a^2b^2/4 .
\end{array}
\]
The common \(1/32\) includes both unnormalized radial sphere areas times the Cartesian normalization. For \(a=b=1/4096\) the sum of all four bounds is less than \(1.03\cdot10^{-5}\). This corner budget is analytic. It does not cover separated focal strips or any compact retained-region cubature error; the two Taylor schemes can cover portions of the strips with adapted radii, but their moving boundary and the still-missing large-radius enclosure must be handled before any sign claim.

[Exact rational budget replay](remaining_nonplanar_entry10_joint_foci.py).
