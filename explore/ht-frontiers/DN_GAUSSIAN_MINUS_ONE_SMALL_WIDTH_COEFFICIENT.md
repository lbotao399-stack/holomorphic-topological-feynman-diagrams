# Actual fixed Gaussian a=−1: positive compact-angular representation and rigorous bounds for c_L

**Result.** For the actual unsubtracted fixed-source Gaussian DN normalization \({\cal A}=(96\sqrt\pi/5)xF_H,\ a=-1\), the small-width coefficient \(c_L=\lim_{w\downarrow0}{\cal A}(w)/w=\lim_{w\downarrow0}{\cal A}'(w)\) has the positive two-dimensional representation below, with elementary exact bounds
\[
                  0.6355<c_L<1.253.
\]
No assertion of an elementary closed scalar constant is made. The exact representation has angular variable on the unit interval and a single decaying radial variable. It is not an equality-collar or far-width calculation.

## 1. Small-width normalized primitive

Use the actual signed \(a=-1\) phases in the [below-equality packet](../../certificates/ht-dn-minus-one-full-positive-width-root/BELOW_EQUALITY.md) and the small-width limit justified in the appendix: \(b=wz\), \(p=w^2z\), and \(B_w(wz)/w\to\eta\sqrt z\), where \(\eta=1024/(525\sqrt\pi)\) follows from the exact zero-mode moment \(\int_0^1\sqrt X\rho_0=256/525\). At w=0, let \(\mu=1-\theta,\ d=\theta(1-\theta),\ F=1/2+\theta,\ D=L+d\). The two phases coincide and the **added** primitive term is positive. Thus
\[
 c_L=\eta\int_0^\infty\!\int_0^\infty e^{-z-L}\sqrt z
        \left[K_D(z,L) A_D(L)+K_P(z,L) A_P(L)\right]dL\,dz,
\]
where \(K_D=z^4/(z+L)^5,\ K_P=z^4/(z+L)^4\), and
\[
 A_D(L)=\int_0^1F^4 e^{-r_L(\theta)^2}D^{-1/2}d\theta,\qquad
 A_P(L)=\frac{2}{\sqrt L}\int_0^1F^3\int_0^{r_L(\theta)}e^{-r^2}dr\,d\theta,\qquad
 r_L(\theta)=\mu\sqrt{L/(L+d)}.
\]
These formulas keep the physical sign, rather than replacing the signed observable by an artificial positive mixture; positivity arises specifically from the collapsed actual \(a=-1,w=0\) phases. All integral rearrangements below apply to nonnegative integrands.

## 2. Exact primitive elimination and low-dimensional double integral

For each \(L>0\), \(r_L(\theta)\) is strictly decreasing from 1 to 0. Its derivative is \(-\sqrt L(L+\mu/2)/(L+d)^{3/2}\); the simplification uses \(d+\mu d'/2=\mu/2\). The inverse is explicit on \(r\in[0,1]\):
\[
 \mu(L,r)=\frac{r^2+r\sqrt{r^2+4L(L+r^2)}}{2(L+r^2)},\qquad
 \theta(L,r)=1-\mu(L,r),\quad F(L,r)=3/2-\mu(L,r).
\]
Changing variable in the D piece and swapping the angular primitive in P gives, with all \(F,\mu,d\) evaluated at \((L,r)\),
\[
 A_D(L)=\int_0^1 e^{-r^2}F^4\frac{L+d}{\sqrt L(L+\mu/2)}\,dr,\qquad
 A_P(L)=\frac1{2\sqrt L}\int_0^1 e^{-r^2}(F^4-1/16)\,dr .
\]
The second cancellation is the exact identity \(\int_0^{\theta(L,r)}F^3d\theta=[F(L,r)^4-(1/2)^4]/4\). Unlike the far case, the extra Jacobian in D is not the P-kernel derivative coefficient, so it has not been dropped.

For \(k=5,4\), integrate \(z\) first:
\[
 T_k(L)=\int_0^\infty \frac{e^{-z}z^{9/2}}{(z+L)^k}dz
 =\Gamma(11/2)L^{11/2-k}U(11/2,13/2-k,L),
\]
where \(U(a,b,L)\) denotes the positive Tricomi integral \(U=\Gamma(a)^{-1}\int_0^\infty e^{-Lu}u^{a-1}(1+u)^{b-a-1}du\). Equivalently no special function implementation is required:
\[
 T_k(L)=\frac{\Gamma(11/2)}{\Gamma(k)}
 \sum_{j=0}^{k-1}(-1)^{k-1-j}\binom{k-1}{j}
         e^{L}L^{9/2-j}\Gamma(j-9/2,L).
\]
The second expression uses the elementary incomplete-Gamma recurrence to reduce its half-integer parameters to erfc, but the positive integral is better for directed bounds. Combining gives the promised two-dimensional expression
\[
 c_L=\eta\int_0^\infty\!\!\int_0^1
 e^{-L-r^2}\left[
 T_5(L)F^4\frac{L+d}{\sqrt L(L+\mu/2)}
 +T_4(L)\frac{F^4-1/16}{2\sqrt L}\right]\,dr\,dL .
\]
No source or width mesh is needed for this equality.

## 3. Elementary exact enclosure

Before the angular change, normalize separately the positive z,L measures \(e^{-z-L}\sqrt z K_D\,dz\,dL\) and \(e^{-z-L}\sqrt z K_P\,dz\,dL\). In both measures the sum \(Z=z+L\) is independent of \(v=L/Z\sim\mathrm{Beta}(1,11/2)\). In the D and P measures respectively, \(Z\sim\mathrm{Gamma}(3/2)\) and \(Z\sim\mathrm{Gamma}(5/2)\). This follows by the exact Jacobian \(dz\,dL=Z\,dZ\,dv\); the normalizing masses are \(\sqrt\pi/11\) and \(3\sqrt\pi/22\). In particular the first moments of L are \(3/13, 5/13\), and the second moments \(2/13,14/39\).

**Lower bound.** Use the cubic alternating exponential lower bound on \([0,1]\), decreasing there, and \(L/(L+d)\le1\). Thus replace the D angular numerator by \(F^4(1-\mu^2+\mu^4/2-\mu^6/6)\); for P use the original unit-ray primitive, giving \(2F^3\mu(1-\mu^2/3+\mu^4/10-\mu^6/42)\). The two positive angular polynomial weights have masses \(a_D=152881/110880,\ a_P=147733/221760\) and means of \(d\) equal to \(d_D=2194313/15899624,\ d_P=5579033/28807935\), respectively. These are integrals of polynomials in \(\mu\), no quadrature. Joint Jensen for \((L+d)^{-1/2}\) in each independent radial-and-angular law yields
\[
 c_L\ge \frac{1024}{525}
 \left[\frac{a_D}{11\sqrt{3/13+d_D}}
       +\frac{3a_P}{22\sqrt{5/13+d_P}}\right] >0.6355.
\]
For a purely rational last comparison use \(\sqrt{3/13+d_D}<6073/10000\) and \(\sqrt{5/13+d_P}<7605/10000\), by squaring and cross multiplication.

**Upper bound.** Drop the Gaussian phase inside D and the unit ray inside P. Because \(d\le1/4\), \(D^{-1/2}\le d^{-1/2}(1+4L)^{-1/2}\). The angular masses \(\int F^4/\sqrt d\,d\theta=227\pi/128\) and \(\int2F^3\mu/\sqrt d\,d\theta=37\pi/64\) follow from the cosine-even moments (take \(\theta=\sin^2 v\)). Writing \(Y=4L\), Jensen of the square root and Cauchy–Schwarz give
\[
 \mathbb E(1+Y)^{-1/2}\le
 \sqrt{1-\mathbb E[Y/(1+Y)]}
 \le\sqrt{1-\frac{(\mathbb EY)^2}{\mathbb EY+\mathbb EY^2}}.
\]
The exact D and P factors on the right are \(\sqrt{107/143}<866/1000\) and \(\sqrt{623/923}<822/1000\). Consequently
\[
 c_L<
 \frac{1024\pi}{525\cdot1408}\left(227\frac{866}{1000}+111\frac{822}{1000}\right)<1.253,
\]
using \(\pi<355/113\) in the final rational comparison. All bounds are on the actual collapsed signed Gaussian amplitude in the original normalization, not on averaged elasticities.


## Appendix: the endpoint limit and derivative use the physical signed amplitude

In the actual width integral set \(b=wz\) and leave the active radial variable \(L\) unchanged. The passive attenuation becomes \(e^{-(1-w)^2z}\); the active attenuation is \(e^{-(1-w)^2L}\). The native [Poisson-linked passive factor](../../certificates/ht-dn-analytic-positive-deficit-all-native-modes/ht-dn-Poisson-linked-source-pins-and-small-source.md) is
\[
 B_w(wz)=\sum_{j\ge0}\gamma_{2j}(2wz)R_j(w^2z),\qquad \gamma_n(\lambda)=e^{-\lambda}\lambda^n/n!.
\]
Here \(R_j(p)=\Delta_j+\int_0^1 A(pX)\rho_j(X)dX\), with nonnegative \(\Delta_j,\rho_j\) and \(R_j\le1\), \(\int\rho_j\le1\). For \(j=0\), \(\Delta_0=0\) and \(\rho_0(X)=\frac{12}{5}(1-X)^2(1+X)\); termwise integration gives \(\int_0^1\sqrt X\rho_0(X)dX=256/525\). From the [fixed scalar pin](../../certificates/ht-dn-pin-elasticity-three-nonzero-modes/SCALAR_PIN.md) with density \(2\sqrt{t}/[\pi(1+t)^2]\), substitution \(u=pt\) gives \(A(p)/\sqrt p\to4/\sqrt\pi\) and \(pA'(p)/\sqrt p\to2/\sqrt\pi\), each bounded globally above by those same constants. Indeed the respective positive kernels after substitution are \(2(1-e^{-u})\sqrt u/[\pi(p+u)^2]\) and \(2e^{-u}u^{3/2}/[\pi(p+u)^2]\); their \(p=0\) integrals give both values. Thus \(B_w(wz)/w\) and \(\partial_w B_w(wz)\) have the same pointwise limit \(\eta\sqrt z\), where the derivative is total at fixed \(z\). To see this for the positive higher modes, their mass is bounded by \(\lambda^2/2\) for \(\lambda=2wz\) (ordinary Poisson factorial moment). In the Euler width derivative, the Poisson score contributes \(2j-\lambda\), while the pin derivative contributes twice its Euler derivative, bounded by \(2\) in each mode. Also \(\sum_{j\ge1}2j\gamma_{2j}(\lambda)\le\lambda^2\). Division by \(w\) therefore still makes higher modes vanish pointwise and gives a polynomial majorant in \(z,\sqrt z\) for \(0<w\le1/2\).

For the remaining active integral, the original angular phases are \(\mu_\pm=1-(1\mp w)\theta\), with Gaussian factors and their signed unit-ray primitives, and only the minus phase has the relative factor \(e^{-4wL}\). For \(0<w\le1/2\), the phases and primitives are bounded by one in absolute value. Their Euler derivatives, including the relative factor, are bounded by constants since \(4wL e^{-4wL}\le1\) and \(L/(L+d)\le1\); the derivative of the primitive with respect to its endpoint is \(e^{-L\mu_\pm^2/(L+d)}\). The angular measure is bounded by \(d^{-1/2}\), which is integrable. The derivative of active attenuation costs only \(O(L)e^{-L/4}\), and the full \(L\)-kernel masses for \(K_D,K_P\) are \(1/4,z/3\). The active factors are thus dominated by \(C(1+z)\) after integration, including after one Euler derivative, which tends pointwise to zero. The passive attenuation and its derivative provide an integrable polynomial times \(e^{-z/4}\). These bounds justify dominated convergence both in \(\mathcal A(w)/w\) and in \(\mathcal A'(w)\) by the product rule. At \(w=0\) the two angular Gaussian phases coincide, and the signed primitive enters with the plus sign in Section 1. No interchangeable scalar-amplitude or equality-width assumption enters this limit.
