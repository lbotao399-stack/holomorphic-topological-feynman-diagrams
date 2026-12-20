# Exact all-pole balancing on the K5 symmetric-tip family

For \(m\ge3\) let \(n=2m+1\), \(q=n/2\), and use lexicographic edge order on the original vertices \(0,\ldots,4\). Let
\[
 A_p=(2,2,m-1,m-1,m-1,p,m+1-p,m-p,p+1,m),
 \qquad 1\le p\le m-1.
\]
Obtain \(B_p\) by replacing the entries on \(03,04\) by \(m,m-2\). Write \(I(A_p),I(B_p)\) for the original projective scalar periods. Then
\[
 \boxed{I(B_p)=\frac{m-1}{m-2}I(A_p).}
\]
No extrapolation beyond this index family is made. In particular the known distinct asymmetric and reverse-balancing examples do not satisfy this formula.

[Index move and three-star factorization](../../../figures/k5-symmetric-tip-bessel-exchange.svg).

## Strict geometry and conventions

The source and target deficits \(\sum_{e\ni i}\alpha_e-n\) are \((1,1,1,m-2,m)\) and \((1,1,1,m-1,m-1)\). Each edge has \(0<\alpha_e<q\); all ten triangles have sum at least \(m+1>q\) by substitution; any induced \(K_4\) has sum \(2n-d_i>3q\). These verify all proper Schwinger cuts: deleting any edge from a complete graph on the same vertex set increases its margin \(\sum\alpha-q h\) by \(q-\alpha_e>0\) when the remaining graph is connected, with \(h\) its cycle rank. For disconnected cuts add the connected margins; a proper connected spanning cut deletes at least one edge from the full \(K_5\), which has zero margin. The complete graph on two vertices already has positive margin. Thus no boundary regularization is used below.

In the standard completed-position representation, an original edge carries power \(\beta=q-\alpha\) of squared distance in the denominator. Complete by the extra vertex 5, joined with powers \(d_i\) to every original vertex; the added powers sum to \(n\). The position measure is the usual dimension-\(n\) Euclidean one, modulo the common dilation (and translation/rotation), and the original conversion factor contains \(\prod_e\Gamma(\beta_e)\). Equivalently one first fixes an original vertex at zero in the Gaussian representation and obtains the completion by ordinary conformal inversion with its Jacobian. Constants common to A and B cancel. Set high vertex \(4\) at infinity and high vertex \(3\) at zero, and set the magnitude of low vertex \(2\) to one to fix dilation. Denote low vertices \(0,1,2\) by \(x,y,w\), and the completion vertex 5 by \(z\).

For the change of gauge, first fix vertex 3 at zero and vertex 4 at a unit vector \(e\) in the uncompleted position integral. Schwinger-parametrize the ten powers \(\beta_e\), integrate the three free Euclidean vertices by a Gaussian, and separate a common scale of the Schwinger variables. If \(D_0\) is the Laplacian determinant with both fixed vertices omitted and \(D\) the rooted tree determinant, the partial Gaussian gives \(D_0^{-q}\exp(-D/D_0)\) at unit separation; the common-scale integral gives \(\Gamma(q)(D/D_0)^{-q}\). Inverting all Schwinger parameters then identifies the fixed position integral with the original period times \(\pi^{3q}\Gamma(q)/\prod_e\Gamma(q-\alpha_e)\). Conformal inversion about \(e\), followed by translation, sends vertex 4 to infinity, keeps vertex 3 at zero, and places the auxiliary vertex \(z\) at a unit vector. Inversion contributes exactly the powers \(d_i=2q-\sum_{e\ni i}\beta_e\) on the new \(z\)-edges, including unit fixed distances. The remaining density on the four free vectors before fixing scale is homogeneous of degree \(-4n\). Its logarithmic radial residue is the same in the gauges \(|z|=1\) and \(|w|=1\): along every common-scale ray the measure is \(d\lambda/\lambda\), and replacing the radial gauge multiplies its coordinate by a positive shape factor only. Rotation covariance converts each unit-sphere gauge to its fixed unit vector with the same sphere-area factor. Thus \(z\) is integrated in the gauge used below; the two normalizations are not being identified by assumption.

## Inverse star–triangle

Put \(b=q-2\). The triangle \(x,z,y\) has powers \(1,1,b\), with sum \(q\), in both A and B. Replace it by one integration over a point \(R\) with powers
\[
 xR=q-1,\qquad zR=2,\qquad yR=q-1.
\]
With measure \(d^nR/\pi^q\), the multiplication factor is \(\Gamma(q-1)^2\Gamma(2)/[\Gamma(b)\Gamma(1)^2]\) because the ordinary unique star formula multiplies its triangle by the reciprocal factor. This identity at fixed distinct \(x,z,y\) follows from the Riesz convolution and inversion, or from the standard unique three-point star formula. The new integrand is positive, so rearranging the integrations is justified by Tonelli. After the triangle is removed, \(x,z,y\) have no mutual links. In terminal order \((0,w,R)\) they give three independent stars:
\[
\begin{array}{c|ccc}
& x & z & y\\ \hline
A & (3/2,b,q-1)&(m-2,1,2)&(q-p,3/2,q-1)\\
B & (1/2,b,q-1)&(m-1,1,2)&(q-p,3/2,q-1)
\end{array}
\]
There is also the unchanged direct terminal link \(0w\), power \(p+1/2\). All star powers lie in \((0,q)\); each star sum is \(>q\) and \(<n\) for the specified \(m,p\), so star integrations are strictly convergent in position space.

## Exact exchange of the two star shapes

For a star with terminal weights \(\beta_i\), put \(D_\beta=n-\sum_i\beta_i\), \(\nu_i=\sum_j\beta_j-\beta_i-q\), and denote the length opposite terminal \(i\) by \(s_i\). A raw star (measure \(d^nu/\pi^q\) with no Gamma factors on the edges) has the form
\[
 C(q)\,
 \frac{\prod_i s_i^{-\nu_i}}
      {\Gamma(D_\beta)\prod_i\Gamma(\beta_i)}
 \int_0^\infty t^{q-1}\prod_i K_{\nu_i}(t s_i)\,dt.
\]
For the stated normalized Euclidean measure, \(C(q)=2^{4-q}\). To see this directly, start with positive Schwinger variables \(t_i\), set \(u_i=t_jt_k/(t_0+t_1+t_2)\), and put \(S=u_0u_1+u_1u_2+u_2u_0\). The inverse is \(t_i=S/u_i\) and the absolute Jacobian is \(S^3/(u_0u_1u_2)^2\). Extracting \(u_0u_1u_2\) from \(S\) leaves \((\sum_i u_i^{-1})^{-D_\beta}\). Its Gamma representation separates the three \(u_i\) integrals. The residual parameter has exponent \(D_\beta-1+\tfrac12\sum_i\nu_i=q/2-1\); replacing that parameter by \(t^2/4\) gives the stated radial integral. For these half-integer Bessel orders this is also seen directly from the exact three-point kernel: the coefficient of the term indexed by \(k_i\in[0,|\nu_i|-1/2]\) is, before the Gamma denominator,
\[
 2^{5/2-q-\sum_i k_i}(q-5/2-\sum_i k_i)!
 \prod_i\frac{(|\nu_i|-1/2+k_i)!}
 {k_i!(|\nu_i|-1/2-k_i)!},
\]
multiplying the monomial \(\prod_i s_i^{-\nu_i-1/2-k_i}(\sum_i s_i)^{-(q-3/2-\sum_i k_i)}\), up to the common convention-dependent powers of \(\pi\). In the product of the two stars those powers agree between A and B (one all-half star and one all-integer star). The maximal sums of the three \(k_i\), from the rows below, are \(m-3\) for \(x_A,z_B\) and \(m-2\) for \(x_B,z_A\). Hence \(q-3/2-\sum k_i\ge1\) for each term. This avoids any analytic continuation of the Bessel integral.

The relevant vectors are
\[
\begin{array}{c|ccc|c}
 &\nu_0&\nu_w&\nu_R&D_\beta\\ \hline
 x_A & m-5/2& 1/2&-1/2&3/2\\
 z_B &-(m-5/2)& 1/2&-1/2&m-1\\
 x_B & m-5/2&-1/2&-3/2&5/2\\
 z_A &-(m-5/2)&-1/2&-3/2&m
\end{array}
\]
Using \(K_\nu=K_{-\nu}\), the Bessel integral of \(x_A\) is exactly that of \(z_B\), and that of \(x_B\) is exactly that of \(z_A\). The prefactors \(\prod_i s_i^{-\nu_i}\) multiply to the same monomial for \(x_Az_A\) and \(x_Bz_B\). The ratio B/A of the **raw** two-star products is therefore independent of the terminal positions and equals
\[
 \frac{\Gamma(3/2)\Gamma(m)}{\Gamma(5/2)\Gamma(m-1)}
 \frac{\Gamma(3/2)\Gamma(m-2)}
      {\Gamma(1/2)\Gamma(m-1)}
 =\frac{m-1}{3(m-2)}.
\]
The third star, the terminal link and the inverse-star factor are identical. Finally the original position-conversion Gamma factor changes by \(\Gamma(1/2)\Gamma(5/2)/\Gamma(3/2)^2=3\). This proves the stated projective ratio for every \(m,p\).

The new representation also evaluates each period individually by the existing three-terminal rational triangle quadrature, with three stars instead of two. In the repository convention the compensating Gamma factor is
\[
 \frac{\prod_{e\in K_5}\Gamma(q-\alpha_e)\,\Gamma(q-1)^2\Gamma(2)}
 {\left(\prod_{\text{stars }S}\prod_{u\in S}\Gamma(u)\right)\Gamma(p+1/2)\,\Gamma(q-2)\Gamma(1)^2}.
\]
The zero terminal exponents are omitted, and the square-root-of-\(\pi\) exponent of this factor is exactly four. This is an arithmetic consequence of the exact representation, not an interpolation from the previously computed ratio or sums.
[Exact rational triangle replay](k5_gamma_balancing_uniform_exact.py) reproduces all 19 canonical pairs through doubled pole 19, including the original-row q15 and q19 values. A separate direct three-Bessel quadrature verifies the raw product ratio at 18 terminal triangles through m=25. The symbolic exchange, rather than either finite test, proves the uniform identity.
