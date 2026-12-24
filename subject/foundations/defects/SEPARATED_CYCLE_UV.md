# Separated UV-face integrals of two-path cycles

This extends [the separated path formula](SEPARATED_PATH_UV.md) to a genuinely one-loop family. All upper and lower boundaries below refer to the Schwinger box and **not** to the full time-volume amplitudes. The proof uses the repository's normalized [fixed-vertex heat forms](DEFECT.md), including their ordered signs.

## Family and statement

In \(\mathbb C^H\), take two paths from \(A\) to \(B\), internally disjoint, with \(N\) total edges. Orient the two paths forward, choosing their edge orders once. In \(d\) complex directions fix both endpoints; in the other \(H-d\) directions fix only \(A\) (and thus integrate \(B\) as well as the internal vertices). Fix all endpoint differentials to zero, assume the same two anchored graph vertices in all the doubly fixed directions, and assume
\[
1\le d\le H,\qquad H+d=N-1,\qquad
\rho=\sum_{\text{doubly fixed }c}|A^c-B^c|^2>0.
\]
The degree condition counts two relative rows per doubly fixed direction and one per singly fixed direction. Allow arbitrary holomorphic exponential sources at integrated positions, and any finite word in the original holomorphic edge currents. Use the union of lower faces of \([\varepsilon,L]^N\), with the opposite of the outward orientation. Then:

1. The UV limit at fixed \(L\) exists and is obtained by setting the vanishing time to zero on each face. The two remaining scale integrations reduce to finite combinations of incomplete gamma functions with integer indices. The remaining integrations are over angular facets of a product of simplices.
2. The subsequent \(L\to\infty\) limit has **no unevaluated scale integration**: each scale moment is factorial times beta, and the angular integrations are polynomial-exponential simplex integrals (finite derivatives of exponential divided differences). This evaluates the full stated one-loop family, not only a fixed marking degree. The statement excludes coincident anchored data, real directions, and contact terms.

## Derivation of the scale reduction

Denote the total times on the two paths by \(s,u\), and their respective increments on the unit simplices by \(r,p\). In every doubly fixed direction the two independent bulk Gaussians give precisely the individual path factors of the previous note. The exponential depending on scales is \(\exp(-\rho/s-\rho/u)\) after multiplying all such directions. The other exponential comes from the linear interpolation of endpoint positions, so is exponential of an affine function of angular coordinates. The two one-forms per doubly fixed direction have the schematic form
\[
\bar\Delta^c\,ds/s^2-\ell_A^c(r),\qquad
\bar\Delta^c\,du/u^2-\ell_B^c(p),
\]
where \(\ell_A^c,\ell_B^c\) have constant coefficients in cumulative angular coordinates. The original currents in those directions have a term \(\bar\Delta^c/s\) or \(\bar\Delta^c/u\) and an affine angular term, as in the path formula.

In a singly fixed direction translate \(A\) to zero; at a nonzero \(A\) retain the resulting constant source phase. Write \(Z=\lambda_B+\sum_{\rm interiors}\lambda_i\). The two branch currents start at \(Y\) and \(-Y-Z\); each subsequent edge adds the prefix sum of the interior sources, by the vertex incidence equation. Let \(P_{A,i},P_{B,i}\) be the prefix sums on the two branches (zero on their first edges), and put \(F_A=\sum_i r_i P_{A,i},\ F_B=Z-\sum_i p_i P_{B,i}\). The one cycle equation gives
\[
Y=-\frac{sF_A+uF_B}{s+u}.
\]
The rooted cycle determinant is \(s+u\). Differentiate its cycle equation \(\sum_e C_e t_e J_e=0\) with \(C=+1\) on the first branch and \(-1\) on the second. Because the derivative of any current is \(\pm dY\), the cycle row \(-\sum_e C_e J_e\,dt_e\) is \((s+u)dY\). Dividing by the heat determinant leaves \(dY\), with the fixed incidence sign of the repository conventions. Consequently the possibly radial differential of any rooted row is a multiple of \(d(s/(s+u))\); the wedge of two radial parts of rooted rows is zero. Its original currents are affine combinations of \(F_A,F_B\), with weights \(s/(s+u),u/(s+u)\), plus constant prefix sources.

On a limiting lower face, exactly one of the angular simplex coordinates on one branch is zero. The angular dimension is \(N-3\), so a nonzero top form requires two radial directions. The only possible radial weights, up to angular polynomials and bounded scale-ratio factors, are
\[
\frac{ds\,du}{s^2u^2},\qquad
\frac{ds\,du}{s(s+u)^2},\qquad
\frac{ds\,du}{u(s+u)^2}.
\]
The first arises from two anchored rows, the other two from one anchored row and one rooted row. Before taking the UV limit the coefficients in the original times have polynomial bounds in \(1/s,1/u\) times \(\exp(-\rho/s-\rho/u)\); angle derivatives introduce \(1/s\) or \(1/u\) but no pole in an individual ratio. At finite \(L\) this is a uniform integrable bound, allowing each UV face to move to time zero.

Set \(x=\rho/s,\ y=\rho/u\); the three weights become \(dx\,dy/\rho^2,\ x\,dx\,dy/[\rho(x+y)^2],\ y\,dx\,dy/[\rho(x+y)^2]\), respectively. Every current word is a finite expansion of powers of \(x,y,x/(x+y),y/(x+y)\) with polynomial angular coefficients. Upper bounds on \(s,u\) in the limiting Schwinger cube are \(L/\max r,L/\max p\). Thus a scale integral is of the form
\[
\int_{x\ge a,y\ge b}e^{-x-y}x^i y^j (x+y)^{-k}\,dx\,dy,\qquad
a=\rho\,\max r/L,\ b=\rho\,\max p/L.
\]
For finite \(L\), put \(z=x+y\), expand \((z-x)^j\), integrate \(x\) from \(a\) to \(z-b\), then integrate each Laurent power of \(z\) against \(e^{-z}\) from \(a+b\) to infinity. This gives integer-index incomplete gammas, including \(E_1\). At infinite \(L\), put \(x=zw,y=z(1-w)\). The exact integral is \(\Gamma(i+j-k+2)B(i+1,j+1)\). Each monomial has \(i+j-k\ge-1\) by the three basic weights (a single factor \(x+y\) accompanied by its numerator represents a bounded ratio); hence this limit is justified termwise by an integrable scale majorant. At \(L=\infty\) only the angular polynomials and an exponential linear in angles remain, integrated over products of simplices, with one simplex replaced by its chosen facet. The usual simplex moment formula, or divided-difference differentiation, evaluates these exactly.

## Explicit four-edge diamond

Use vertices \(A,v,w,B\) and edge order \((Av,vB,Aw,wB)\), with \(H=2,d=1\). In the anchored direction let \(A=1,B=0\) and put source \(1\) at each interior vertex. In the rooted direction let \(A=0\) and use only source \(1\) at \(B\). Let \(r,p\) now denote the first fractions of the two paths. The normalized integrand is the wedge of the two anchored factors followed by \(dY\), with positive overall incidence sign (the per-direction Schwinger signs are each \(-1\)). Put \(Y=-u/(s+u)=-x/(x+y)\). For the face \(r=0,1\), the coefficient of the angular \(dp\) is proportional to \(e^{2-r-p}\), with radial moment \(x/(x+y)^2\); the \(p=0,1\) faces have the corresponding \(y/(x+y)^2\) weight. For both boundaries subtract the endpoint-zero value from endpoint one, with the common minus sign from the form. The two moments are \(1/2\) at infinite upper cutoff. In the anchored direction the current on \(Av\) is \(x+r-1\), and in the rooted direction the current on \(Av\) is \(Y\). Applying the beta moments gives the three exact values
\[
K_{\rm bare}=(e-1)^2,\qquad
K_{J^{1}_{Av}}=-(e-1),\qquad
K_{J^{2}_{Av}}=-\tfrac12(e-1)^2.
\]
In a more general diamond source channel both anchored row factors may be radial and \(dY\) then contributes angularly. This gives the first scale weight above and must not be dropped. The second replay case is chosen to exercise that term.

## Replay

Run: OPENBLAS_NUM_THREADS=1 python -B subject/foundations/defects/check_separated_cycle_uv.py

The independent route uses dense complex Gaussian elimination and literal incidence cofactors on all four lower faces, with quadrature in the original times. It compares against the finite upper cutoff scale reduction for a generic source and for each exact-control channel.
