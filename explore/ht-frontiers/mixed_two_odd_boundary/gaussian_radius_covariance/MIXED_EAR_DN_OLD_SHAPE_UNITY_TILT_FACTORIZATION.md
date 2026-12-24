# Exact independent coordinates from the old-shape inverse-conductance tilt

The \(E U^{-1}=2\) calculation for [the remote drift](MIXED_EAR_DN_REMOTE_EQUALITY_CUSP_LINEAR_DRIFT.md) supplies a simple independent-coordinate representation of the entire old-shape joint law. It retains \(U,Z,V,z\) correlation and can be used for deterministic integration of the remaining equality VALUE. This note does not certify its sign.

Use \(c,d,e,f\) for the four positive old conductances, \(D_0=c+e+ce\), \(P_{\rm poly}=d(c+e+f)+ef\), \(\tau_0=d[D_0+(1+c)f]+fD_0\), \(U=P_{\rm poly}/\tau_0\), \(Z=\tau_0/(4ce)\). Under the native mixed law, \(Y\sim{\rm Beta}(7/2,3/2)\) independently, \(V=YU,z=Z/Y\). Change measure by \(1/(2U)\), which is normalized since \(E_{\rm native}U^{-1}=2\).

Under this tilted law the following variables are independent:
\[
C\sim{\rm BetaPrime}(1,1),\quad A\sim{\rm BetaPrime}(3/2,1/2),\quad
B\sim{\rm BetaPrime}(1/2,1),\quad D\sim{\rm BetaPrime}(3/2,1),\quad
Y\sim{\rm Beta}(7/2,3/2).
\]
Recover the physical conductances by
\[
c=C,\quad e=\frac{c}{1+c}A,\quad f=\frac{D_0}{1+c}B,\quad
d=\frac{fD_0}{D_0+(1+c)f}D.
\]
For any integrable joint test \(g\), \(E_{\rm native}g=2 E_{\rm tilt}[U g]\). Proof: inserting \(1/U\) into the native \(P_{\rm poly}(cdef)^{3/2}\tau_0^{-7/2}\) cancels \(P_{\rm poly}\); making the displayed substitutions in reverse conditioning order produces the four elementary independent densities. The Beta factors \(2/3,2,\pi/2,1\) multiply the \(3/\pi\) normalized coefficient to 2, so no hidden stochastic approximation is used.

Three shape coordinates can be sampled or transformed from elementary bounded laws without a special-function inverse: \(C/(1+C)\) is uniform; \(r=\sqrt{B/(1+B)}\) is uniform; \(D/(1+D)=s^{2/3}\) with independent uniform \(s\). The remaining \(A/(1+A)\) and \(Y\) have explicit half-integer Beta densities, so deterministic product quadrature can use exact positive CDF intervals. In the exact equality-value expectation keep the extra \(2U\) weight; omitting it would change the value. For the purpose of planning a certificate only, a nondirected moment check in these coordinates found a positive candidate residual about \(0.13\) for the expectation before its outside factor \(35/1024\); this estimate is not proof and is not intended for publication until a complete tail encloser exists.

A useful further simplification of thresholds: set \(x=c/(1+c)\), \(q=B/(1+B)\), \(j=D/(1+D)\), and \(A=p/(1-p)\). Then \(D_0=c(1+A)\), \(\tau_0=[c^2(1+A)^2/(1+c)]\,q/[(1-q)(1-j)]\), and
\[
\frac1Z=4p(1-p)\frac{(1-q)(1-j)}{q}.
\]
Thus the potentially heavy \(u=Y/Z\) is independent of the uniform \(x\) under the tilted law, although \(V\) is not. The exact \(V=Y U\) dependence in that one uniform variable is affine, because
\[
U=(1-j)p(1-x)+j[(1-q)(1-xp)+q(1-x)] .
\]
Accordingly, for the remote equality value, the \(x\) integration of the tilted, \(2U\)-weighted log-plus-rational test can be done in elementary functions, reducing the native integral from five dimensions to four without discarding either ray or any tail. The nondegenerate interval can be integrated with \(\log\) and reciprocal antiderivatives; a continuous limiting value at a zero affine slope avoids spurious denominator singularities.


## Only a three-dimensional exterior quadrature remains

Fix \(p,q,j\), set \(A=1/Z\) independent of \(x\), and let \(U\) be uniform on \([U_L,U_H]\) with \(U_L=j(1-q)(1-p)\), \(U_H=(1-j)p+j\). Incorporating the tilt weight \(2U\) and the fair rays means integrating \(U(F_++F_-)\) against this uniform law and the independent Y law. Here
\[
u=YA,\quad s_+=Y(A+4U),\quad s_-=4+Y(A-4U),\quad
F(s,u)=\log s+(4/3+2u)/s-8u/(3s^2).
\]
For the plus ray first integrate \(Y\): the \(U\)-integrand before its \(U\) weight is
\[
E\log Y+\log(A+4U)+\frac{(4/3)E(1/Y)+2A}{A+4U}
-\frac{(8A/3)E(1/Y)}{(A+4U)^2}.
\]
Its uniform \(U\) integral is elementary. For the minus ray first integrate \(U\), setting \(B_0=4+YA\), \(s=B_0-4YU\). An antiderivative in \(s\) of \((B_0-s)F(s,YA)\) is
\[
B_0(s\log s-s)-\tfrac12s^2\log s+\tfrac14s^2
+(4/3+2YA)(B_0\log s-s)+\tfrac{8YA}{3}(B_0/s+\log s).
\]
Take its endpoint difference with factor \(1/[16Y^2(U_H-U_L)]\) and the appropriate increasing \(s\) endpoint order. The remaining \(Y^{-2}\) weight tilts \({\rm Beta}(7/2,3/2)\) to \({\rm Beta}(3/2,3/2)\) with common factor \(16/5\). Every term is a polynomial of degree at most two in \(Y\) times \(1,\log(4+(A-4U_i)Y)\), or its reciprocal at the fixed endpoint \(U_i\). The tilted Beta is arcsine times polynomial \(8Y(1-Y)\). Therefore the logarithm's first four explicit Fourier coefficients and their first \(m\)-derivative, with \(m=4+(A-4U_i)/2\), \(n=(A-4U_i)/2\), integrate the \(Y\) coordinate exactly. This leaves only \(p,q,j\), with their independent compact Beta laws. The formula is not sold as horizontally well conditioned near coincident \(U\) endpoints; divided-difference limits or positive interval quadrature in \(U\) may be preferable there.

There is a simple rigorous exterior *lower* tail bound for any omitted subset of the \((p,q,j)\) domain: conditional after the exact \(x,Y\) expectation the integrand is at least \(-28/5\) pointwise in the exterior variables. Indeed \(F(s,u)\ge\log s-4/(3s)\ge-7/(3s)\). On the plus ray \(U/s_+\le1/(4Y)\), and on the minus ray \(U/s_-\le1/[4(1-Y)]\); their \(Y\) means are \(2/5\) and 2 respectively. Since the tilt weight and ray averaging combine into exactly \(U(F_++F_-)\), no extra factor is omitted. Thus dropping an exterior set of product probability \(\eta\) costs at most \(28\eta/5\), with no multidimensional power-decay estimates. This makes a future compact integral lower certificate feasible but is not itself a sign result.
