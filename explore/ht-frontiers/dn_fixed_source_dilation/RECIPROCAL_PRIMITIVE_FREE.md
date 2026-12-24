# Exact elimination of right angular primitive interiors

Physical fixed reflected Gaussian \(a=-1\), \(H=e^{-p^2}\), original \(\mathcal A=(96\sqrt\pi/5)xF_H\), \(I(t)=t^{-2}\mathcal A(1/t)\) for \(0<t<1\). This is an exact new reciprocal compression: all interior primitive evaluations and their t derivatives disappear, leaving an explicit angular-boundary term and one paired Gaussian residual. The physical pin shape \(M(t,z)=e^{-(1+t^2)z}\sum_{j\ge0}(2tz)^{2j}R_j(z)/(2j)!\) and its count derivative are unchanged. No right sign or stationary count asserted; no numerical kernel calculation.

In published reciprocal chart \(b=tz,L=t^2y\) set \(K_D=z^4/(z+y)^5,\ K_P=z^4/(z+y)^4,\ d=\theta(1-\theta),\ D=d+t^2y,\ F_\theta=1/2+\theta\). For \(\sigma=\pm1\) set \(u_\sigma=\sigma-t,\ m_\sigma=t+u_\sigma\theta\), and \(\mathfrak h_\sigma=D^{-1/2}\int_0^{m_\sigma}e^{-ys^2/D}\,ds,\ G_\sigma=D^{-1/2}e^{-ym_\sigma^2/D}\). The actual active-integrated ray density is
\[
 e^{-u_\sigma^2y}\Big[\tfrac12 K_D F_\theta^4G_\sigma-K_Pu_\sigma F_\theta^3\mathfrak h_\sigma\Big].
\]
Indeed t−1 and t+1 in the true added primitive are respectively \(-u_+,-u_-\), and the true ray damping uses their squares.

At fixed positive y,t,
\[
 \partial_\theta\mathfrak h_\sigma=G_\sigma[u_\sigma-m_\sigma d'/(2D)],\quad
 \partial_yG_\sigma=G_\sigma[-t^2/(2D)-m_\sigma^2d/D^2].
\]
Integrate \(F_\theta^3\mathfrak h_\sigma=(F_\theta^4)'\mathfrak h_\sigma/4\) by parts in \(\theta\). Independently use \(K_D=-\partial_y K_P/4\) on the Gaussian, integrating by parts in y. Its y=0 boundary after both rays is the constant \(C_D=\tfrac14\int F_\theta^4/\sqrt d\,d\theta=227\pi/512\), which remains multiplied by the outer shape integral \(\int M\,dz\). For fixed t>0 endpoint integrations are legitimate: angular measure is regular for y>0, the y=0 D boundary is dominated by the integrable \(d^{-1/2}\), and \(\int_\theta D^{-3/2}=O((t\sqrt y)^{-1})\) controls the y derivative at 0. At infinity the physical positive rate \((1-t)^2\) controls both rays. All remaining signed pieces are absolutely integrable at fixed t in (0,1) using kernel masses and outer damping.

The combined Gaussian interior after integrations by parts is \(K_P e^{-u_\sigma^2y}F_\theta^4G_\sigma/8\) times
\[
 u_\sigma^2-(u_\sigma m_\sigma d'+t^2/2)/D-m_\sigma^2d/D^2
 =[-\sigma t+t^2(u_\sigma^2 y-1/2+m_\sigma^2 y/D)]/D,
\]
using the exact polynomial cancellation \(u_\sigma^2d-u_\sigma m_\sigma d'-m_\sigma^2=-\sigma t\). After pairing \(\sigma=\pm1\) put
\[
 R=(y\theta^2+t^2y(1-\theta)^2)/D,\quad V=2t^3y^2/D,\quad A=(1+t^2)y-\tfrac12+R.
\]
The paired interior is exactly \(K_P \mathcal G\), with
\[
 \mathcal G(t,y,\theta)=\frac{F_\theta^4 e^{-(1+t^2)y-R}}{4D^{3/2}}
 \left[t^2 A\cosh V-t(1+tV)\sinh V\right].
\]
No primitive integral survives here. In particular the terms linear in signed \(\sigma t\) occur only through \(\sinh V\), not a difference of large raw signed ray values.

Write \(\Phi(u)=\int_0^u e^{-s^2}ds\). At θ=0 the primitive endpoint equals \(\Phi(1)/\sqrt y\) for either ray; at θ=1 it is \(\sigma\Phi(1/t)/\sqrt y\). The exact other boundary contribution is \(K_P \mathcal P_\partial\), where
\[
 \mathcal P_\partial(t,y)=-\frac{
81\Phi(1/t)[(1-t)e^{-(1-t)^2y}+(1+t)e^{-(1+t)^2y}]
-\Phi(1)[(1-t)e^{-(1-t)^2y}-(1+t)e^{-(1+t)^2y}]
 }{64\sqrt y}.
\]
Hence
\[
 I(t)=\int_0^\infty M(t,z)\left[C_D+\int_0^\infty K_P(z,y)\left(\mathcal P_\partial(t,y)+\int_0^1\mathcal G(t,y,\theta)d\theta\right)dy\right]dz.
\]

As t→0 the interior angular residual is \(O(t(1+y)^2e^{-y/2}/\sqrt y)\): bound bracket by \(Ct^2(1+y)^2e^{2ty}\) after multiplying e^-R using \(V\le2ty,\ |\sinh V|\le Ve^V\), and bound angular \(\int D^{-3/2}\le8/(t\sqrt y)\). This is joint-integrable with K_P and M. Boundary scalar reduces to \(-81\sqrt\pi\,e^{-y}/(64\sqrt y)\), recovering exactly the earlier leading far coefficient construction. For t at finite positive widths, derivative uses only the two scalar endpoints and explicitly paired exponentials, not numerical differentiation: let \(\rho=t^2y/D,\ R_1=2\rho[(1-\theta)^2-R],\ V_1=(3-2\rho)V,\ A_1=2t^2 y+R_1\). They are the t-Euler derivatives. Derivative of the bracket \(W=t^2A\cosh V-t(1+tV)\sinh V\) is
\[
 tW'=t^2(2A+A_1)\cosh V+t^2 A V_1\sinh V
 -t(1+2tV+tV_1)\sinh V-t(1+tV)V_1\cosh V .
\]
Multiply common factor with log-Euler slope \(-2t^2y-R_1-3\rho\). Boundary \(\Phi(1/t)\) has derivative \(-e^{-1/t^2}/t^2\). These expressions allow a different, primitive-free finite-width interval enclosure; no such sign run is claimed here.

Structural caveat: paired residual has no common sign in y. At fixed interior θ and t∈(0,1), W<0 for sufficiently small y because \(A\to-1/2,\ V\to0\); for large y, \(\tanh V\to1\) and \(W/\cosh V\) has leading \(t^2(1-t)^2y>0\). The analytic reduction removes the primitive obstruction but does not prove stationary monotonicity by dropping a sign.

Exact low-degree integer identity check (72 distinct rational anchor combinations):

```javascript
for(const sig of [-1n,1n])for(const T of [1n,2n,5n,9n])for(const v of [1n,3n,7n])for(const Y of [1n,2n,7n]){
 // Common rational denominator H for t, theta; check polynomial identity exactly.
 const H=11n, U=sig*H-T, m=T*H+U*v, d=v*(H-v), dp=H-2n*v;
 if(U*U*d-U*m*dp-m*m!==-sig*T*H**3n)throw Error('u²d-u m dθ-m²');
 // Clear all denominators in the residual identity with D=(d+T²Y)/H².
 const e=T*T*Y,D0=d+e;
 const orig=2n*U*U*D0*D0-(2n*U*m*dp+T*T*H*H)*D0-2n*m*m*d;
 const fresh=(-2n*sig*T*H**3n+2n*U*U*e-T*T*H*H)*D0+2n*m*m*e;
 if(orig!==fresh)throw Error('residual polynomial cancellation');
}
text(72);
```
