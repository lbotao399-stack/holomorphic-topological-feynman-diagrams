# Exact second small-corner mass and no logarithmic term in the full weak marginal
For the normalized phase-stripped physical wheel, put \(G(a)=\int_0^\infty H(a,b)\,db\). The exact first two terms are
\[
 G(a)=\left(\frac{17327}{727650}\pi^2-\frac{73}{7920}\pi^3\right)\sqrt a
 +\pi^2\left[-\frac{1592372}{14189175}+\frac{942512}{4729725}\log2\right]a
 +o(a).
\]
The second coefficient is strictly positive; there is no \(a\log a\) term. The small simplex mass has
\[
 \int_{a+b\le\delta}H(a,b)\,da\,db
 =-\frac{2047}{15482880}\pi^3\delta^{3/2}
 +\frac{7681112}{16388497125}\pi^2\delta^2+O(\delta^{5/2}).
\]
These are complete split and outer marginal coefficients, not the whole-domain integral.

## Uniform next joint-small coefficient
Normalize \(\alpha+\beta=1\), put \(r=a+b\), and use \(h=\alpha x+\beta y\), \(d=\alpha\beta xy/h\). The first star is \(r h(z+r d)\), \(0\le d\le1\). In the z→0 half, a true order-\(r^{5/2}\) layer has \(k+l+M+n_z=8,\ m_x+m_y\le4,\ k+l\le4\). Marginal r² bulk rows with \(m_x+m_y=5\) occur under the same equation but contribute the subtracted beta with second argument \(-1/2\). Reflect for the opposite half. The exact support inventory has 216 true endpoint terms and 160 marginal subtractions. In all cases the rational signed geometric coefficient is \(c_e B(6-m_z,9/2-m_x-m_y)\) times the leading angular channel (a rational multiple of \(\pi\)). The remaining Euler weight is
\[
\frac{(\alpha x)^{m_y+1/2}(\beta y)^{m_x+1/2}
 (\alpha(1-x))^{5-n_x}(\beta(1-y))^{5-n_y}}
 {h^{6-m_z}(1-h)^{21/2-N}}.
\]
Keep the same sign and absolute geometry as in the previous small-corner proof.

In the leading bulk, on a half interval the smooth companion factor differs from its endpoint value by \(O(z+r)\); the O(z) part restores integrability of the derivative against the primary shift, so it costs O(r). The pure marginal difference is computed exactly by the subtracted Beta and its omitted \(z\ge1/2\) tail costs O(r). Non-marginal leading z exponents are at least \(+1/2\) and have integrable first derivative. The true new layer \(z=r d Z\) has beta tail bounded by \(O(Z^{-3/2})\) and loses only O(\(\sqrt r\)) to its truncation and companion changes, uniformly since \(d\le1\). Angular variation on leading k+l≤3 rows costs O(r); on true next rows with k+l≤4 it costs at most O(\(\sqrt r\)) by the positive Euler bound. All other rows have at least r³ in the previous unsigned estimates, uniform in the ratio. Thus
\[
 F(a,b)=r^2 L_s(\alpha,\beta)+r^{5/2}U_s(\alpha,\beta)+O(r^3)
\]
uniformly up to arbitrarily unequal ratios. Reflect to assume \(\beta\ge1/2\) when applying the nested weak shape bounds. For a row in \(U_s\), the active lower-y deficit leaves exponent \(M-4+5-n_x\) in \(\alpha\), the upper-y deficit leaves at least \(m_y+n_y+1\), and the ordinary branch at least \(1/2\). There is **no** eligible row with \(M=4,n_x=5\), by exact support; hence \(U_s(\alpha,\beta)=O(\sqrt\alpha)\) near \(\alpha=0\) and the reflected statement holds near \(\beta=0\). This removes the apparent logarithm.

## Matched integration, including the outer contribution
The ordinary physical density is \(H=h_0+h_1+O(\alpha\beta\sqrt r)\), where \(h_0=\alpha\beta L_s/(8\sqrt r)\), \(h_1=\alpha\beta U_s/8\). Their full b integrals are exactly \(D\sqrt a\) and \(aE_1\), with
\[
 E_1=\tfrac18\int_0^1\frac{1-\alpha}{\alpha}U_s(\alpha,1-\alpha)\,d\alpha.
\]
The \(h_1\) integral converges because of the preceding square-root endpoint suppression. Near both-small, \(|H-h_0-h_1|/a\le K b^{-1/2}\). Away from b=0 the uniform weak-face bounds and the already checked absolute strong-ray estimates give an integrable common envelope; the explicit homogeneous subtractions decay at least as \(b^{-3/2}\). Thus the remaining linear coefficient is given by dominated convergence,
\[
 E_2=\int_0^\infty\left[\frac{L_w(b)}{8 b^{7/2}(1+b)^{3/2}}-\frac{L_s(0,1)}{8b^{3/2}}\right]\,db.
\]
Pointwise \(h_1/a\to0\); it cannot simply be omitted before integration, because its separate inner integral is \(aE_1\). The exact all-ratio shape expression gives \(L_s(0,1)=-27\pi^3/3080\). In E2 put b=t², substitute the previously verified weak-face formula, and integrate by parts against \(\arctan(1/t)\); the small endpoint terms must be combined with the leading subtraction before taking the limit. The two elementary boundary changes are 14784 (bulk rational primitive with prefactor \(\pi^2/720720\)) and \(-5\pi/4\) (layer with prefactor \(32\pi/19845\)). Consequently \(E_2/\pi^2=4772/257985\).

For E1 use the scalar simplex master of the strong second-coefficient proof. After \(X=\alpha x,Y=\beta y,X'=\alpha-X,Y'=\beta-Y\), its extra denominator is \(\alpha^2=(X+X')^2\), using the integer kernel power two in that theorem. The one-dimensional rational density has denominator \(4729725(1+z)^6\); its integral gives \(E_1/\pi^2=-264976/2027025+(942512/4729725)\log2\). Thus \(E_1+E_2\) equals the coefficient displayed. For the small simplex coefficient, the physical shape weight \(\alpha\beta\) cancels the simplex Jacobian, leaving three separate Beta factors (bright pair \(B(m_y+3/2,m_x+3/2)\), dark pair \(B(6-n_x,6-n_y)\), and pair-total \(B(M-3,n_z+3/2)\)). The r integral gives the factor \(1/16\). All coefficients have exact rational replay `ht-contact-H2-wheel-integrated-weak-corner-second-coefficients-matched-2026-12-21-replay.py`; the standalone run reconstructs the source exactly.
