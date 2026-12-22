# Fixed physical Gaussian a=−1: signed carrier has two opposite extrema and a log-elasticity pole

## Statement and exact source

Keep the **actual** compensated Gaussian DN observable with the signed physical source fixed at a=−1, \(H(p)=e^{-p^2}\), \(\mathcal A(w)=(96\sqrt\pi/5)xF_H\). Do not change or free any of its shape weights. The accepted exact result in [the full positive-width root certificate](../../certificates/ht-dn-minus-one-full-positive-width-root/README.md) proves one simple downward zero \(w_*\in(.94,.988)\), positivity before it and negativity after it. The derivative packet [the directed derivative certificate](../../certificates/ht-dn-minus-one-unique-root/README.md) verifies \(\mathcal A'(w_*)<-.65\). The far compactification packet proves \(\mathcal A(w)<-.09w^{-2}\) for \(w\ge2\). The actual signed value is continuous across equality by the existing equality collar (right-gap packet cites the explicit log-Lipschitz collar). No smoothness at equality is assumed here.

**New analytic endpoint and shape consequence.** There are constants \(c_L>0\) and \(c_R\le-.09\) in exactly this normalization with
\[
 \lim_{w\downarrow0}\mathcal A(w)/w
 =\lim_{w\downarrow0}\mathcal A'(w)=c_L,\qquad
 \lim_{w\to\infty}w^2\mathcal A(w)=c_R,\qquad
 \lim_{w\to\infty}w^3\mathcal A'(w)=-2c_R.
\]
Consequently the signed amplitude has at least one positive interior maximum before the zero and at least one negative interior minimum after it. The positive maximizer is stationary (smooth away from equality); the negative minimizer is stationary if it is not at equality. No uniqueness or location of those extrema is claimed. The actual log-absolute elasticity \(\mathcal E(w)=w\mathcal A'(w)/\mathcal A(w)\) tends to 1 and −2 at the two outer endpoints and has a forced simple pole at \(w_*\), rather than an everywhere-defined positive one-peak profile. This is a concrete physical obstruction, not an arbitrary signed-mixture example.

## Small width: positive leading coefficient and derivative

Use the published actual double integral and set \(b=wz\), retaining the active variable \(L\). In the notation of the source packet,
\[
 \mathcal A(w)=\int_0^\infty e^{-(1-w)^2z} B_w(wz) U_w(z)\,dz,
\quad
 U_w(z)=\int_0^\infty e^{-(1-w)^2L}(K_DD_s-K_PP_s)\,dL
\]
where \(K_D=z^4/(z+L)^5\), \(K_P=z^4/(z+L)^4\). The normalization uses exactly \(B_w(b)=\sum_j\gamma_{2j}(2b)R_j(wb)\), \(\gamma_{2j}(\lambda)=e^{-\lambda}\lambda^{2j}/(2j)!\), with the same pin and deficits as the published linked scalar package. Now \(\lambda=2wz\), \(p=w^2z\). For j=0 the deficit is zero and
\[
 \rho_0(X)=\tfrac{12}{5}(1-X)^2(1+X),\quad
 \int_0^1\sqrt X\,\rho_0(X)dX=\tfrac{256}{525}.
\]
The exact BetaPrime pin A and \(G=pA'\) satisfy \(A(p)/\sqrt p\to4/\sqrt\pi,\ G(p)/\sqrt p\to2/\sqrt\pi\), with global upper bounds by those same constants times \(\sqrt p\). Hence the j0 term gives
\[
 B_w(wz)/w\longrightarrow \eta \sqrt z,\qquad
 (w\,d_w B_w(wz))/w\longrightarrow \eta\sqrt z,\qquad
 \eta=1024/(525\sqrt\pi).
\]
For full domination, \(R_j\le c_{A,j}\le1\), \(0\le Q_j=\int G(pX)\rho_j\,dX\le1\); the higher weights sum is at most \(\mathbb P(N\ge2)\le\lambda^2/2\) for ordinary Poisson N. The Euler derivative of each summand is \(\gamma_{2j}[(2j-\lambda)R_j+2Q_j]\). The sum of \(2j\gamma_{2j}\) for \(j\ge1\) is at most \(\mathbb E[N;N\ge2]\le\lambda^2\). Dividing by w, both the original series and its derivative have a bound by a fixed polynomial in \(z,\sqrt z\) on \(0<w\le1/2\); their higher-mode contributions vanish pointwise as \(w\to0\).

At w=0 the angular phase becomes \(\mu_+=\mu_-=1-\theta>0\) and \(e^{-4wL}=1\), with \(d=\theta(1-\theta)\), \(F=1/2+\theta\), \(Q=L/(L+d)\). The D contribution is strictly positive, and the P contribution is strictly negative because \(h(\mu)=\int_0^\mu e^{-Q s^2}\,ds>0\) for \(\mu>0\). Both enter with positive sign in \(K_DD_s-K_PP_s\), so \(U_0(z)>0\) for all \(z>0\).

For domination on \(0<w\le1/2\), use \(1/\sqrt{L+d}\le1/\sqrt d\), \(|\mu_\pm|\le1\), \(Q\le1\), and \(|h|\le1\). Euler derivatives have uniform angular bounds after the same \(d^{-1/2}\) factor: for \(e^{-4wL}\) use \(4wL e^{-4wL}\le1\), the phase derivatives satisfy \(|w\mu_\pm'|\le1\), and \(\partial_\mu h=e^{-Q\mu^2}\). The derivative of the separate active attenuation is bounded by a constant times \(L e^{-L/4}\). Keep half that damping or use boundedness of \(L e^{-L/4}\) together with the finite L kernel masses \(1/4,z/3\). Thus \(|U_w|+|w\partial_w U_w|\le C(1+z)\), \(U_w(z)\to U_0(z)\), and \(w\partial_w U_w(z)\to0\) pointwise. The outer attenuation and its Euler derivative are dominated by a polynomial times \(e^{-z/4}\).

Dominated convergence of the value and its Euler derivative therefore gives
\[
 c_L=\eta\int_0^\infty e^{-z}\sqrt z\,U_0(z)\,dz>0,\qquad
 w\,d_w[\mathcal A(w)/w]\to0.
\]
This proves both claimed left limits. No expansion at numerical sample widths is used.

## Large width: actual reciprocal compactification, not physical inversion

Use exactly the published [far compactification](../../certificates/ht-dn-minus-one-full-positive-width-root/FAR_COMPACTIFICATION.md) formula with \(t=1/w\), \(b=tz,\ L=t^2y\). It gives \(\mathcal A(1/t)=t^2 I(t)\), with passive and active damping \(e^{-(1-t)^2(z+y)}\), shape \(B=\sum_j\gamma_{2j}(2tz)R_j(z)\), and rational kernels \(z^4/(z+y)^5,z^4/(z+y)^4\). The angular terms, after the \(d\theta/\sqrt{d+t^2y}\) factor, are those of the source: set \(m_\pm=t(1-\theta)\pm\theta,\ q=y/(d+t^2y)\), \(g(m)=e^{-qm^2}\) and \(h(m)=\int_0^m e^{-qs^2}ds\); the D term is \(F^4[g(m_+)+e^{-4ty}g(m_-)]/2\), and the term added with the other rational kernel is \(F^3[(t-1)h(m_+)+(t+1)e^{-4ty}h(m_-)]\). No other t factor is taken out of this latter term.

For \(0<t\le1/2\), the integrand and its t-Euler derivative have integrable bounds. In the delicate angular Gaussian, \(|tq_t|\le2q\) and \(t\sqrt q\le1\), so with \(x=qm^2\), the derivative is bounded by \(2x e^{-x}+2\sqrt x e^{-x}\). The signed h derivative is bounded by \(|t m'|+2\int_0^{|m|}qs^2e^{-qs^2}ds\), uniformly finite. The measure Euler derivative has relative magnitude at most 1 and the angular dominating weight is \(d^{-1/2}\). The phase \(e^{-4ty}\) derivative is bounded; the common damping derivative supplies at most a polynomial in y,z times \(e^{-(y+z)/4}\). The shape satisfies \(0\le B\le1\), \( |t\partial_t B|\le\sum_j(2j+2tz)\gamma_{2j}\le4tz\). Thus the y kernel masses \(1/4,z/3\) and the exponential damping dominate the exterior z integral including \(z=0\). For each \(0<\theta<1\), fixed \(z,y>0\), all t-Euler differentiated factors tend to zero as \(t\to0\); the shape tends to \(R_0(z)\).

This proves continuous \(I(0)=c_R\) and \(t I'(t)\to0\), including the asserted derivative law \(w^3\mathcal A'(w)=-2I(t)-tI'(t)\to-2c_R\). The existing exact bound \(I(t)<-.09\) implies \(c_R\le-.09\). No positivity property of the scalar pin proves the far sign; the sign is furnished by the actual signed packet.

## Pole and extrema

A simple physical zero implies \(\mathcal A(w)=(w-w_*)D(w)\) for smooth nonvanishing \(D\) near \(w_*\) (the ear is smooth there as \(w_*\ne1\)). Consequently
\[
 \mathcal E(w)=\frac{w_*}{w-w_*}+1+wD'(w)/D(w),
\]
with divergence to −∞ on the left and +∞ on the right, and \(\mathcal E'(w)=-w_* /(w-w_*)^2+O(1)\) on both sides. If taking a real logarithm of the signed value without absolute value, it is not even defined on the negative branch. Finally the signed value is positive between its left zero limit and its unique zero, and negative between that zero and its right zero limit. Continuity (including the equality collar) attains a positive and a negative interior extremum on the respective branches. The endpoint derivative limits additionally show eventual strictly increasing amplitude at both outer ends. These statements do not assert that a separately renormalized signed finite part, or any other source, has the same shape.

This analytic endpoint argument complements, rather than extends, the [positive linked scalar theorem](../../certificates/ht-dn-linked-native-source-all/README.md).
