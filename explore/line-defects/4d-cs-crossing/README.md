# Two straight Wilson lines in four-dimensional Chern–Simons theory

**Quantum defining lines.** The [jet recursion](fourth/variation/higher.md) and [two translated bends](bending/README.md) now determine the ordered quantum crossing to every order, including its scalar normalization. The [first six orders and scalar recurrence](bending/crossing.json) use the same geometric spectral parameter as the ordinary calculations below. The two prescriptions already differ at order three.

On $\mathbb R^2\times\mathbb C$, let the first oriented line run along $(s,0)$ at $z_1$ and the second along $(t\cos\theta,t\sin\theta)$ at $z_2$, with $0<\theta<\pi$ and $z=z_1-z_2\ne0$. We compute the vacuum-normalized crossing at these geometric spectral parameters in the flat gauge of Costello, Witten and Yamazaki. The Wilson couplings are the ordinary path-ordered exponentials. A finite line counterterm translating a spectral parameter would translate the formulas too. [Source, §§3.6, 4 and eq. (8.26)](https://arxiv.org/pdf/1709.09993)

At cubic order, all six exchange chambers, both ordered two-vertex chambers and every remaining ordinary bulk topology have now been evaluated with their complete color operators. Their sum gives the ordinary path-ordered crossing. The determinant vertex instead fixes a quantum crossing under the Yang–Baxter and determinant-intertwiner assumptions. The two matrices have the same full trace but differ at cubic order by the nonzero, angle-independent term

$$
z^3[\hbar^3](R-R_{\rm bare})=
\left(\frac{N^2}{36}+\frac{N^2}{12\pi^2}+\frac16\right)
\left(P-\frac IN\right).
$$

Here $P$ exchanges the two defining representations and $I$ is their identity. The [complete ordinary calculation](individual-bulk/README.md) proves this distinction without inferring any individual graph from fusion. The independent derivation of the quantum line's higher holomorphic-derivative couplings remains open. [Original cubic trace](cubic-trace.md) · [Conditional quantum determinant calculation](fusion.md) · [CWY I, §§8.1–8.2.1](https://arxiv.org/pdf/1709.09993)

The [fourth-order matrix](fourth/assembly.md) includes all 57 ordinary chambers and the derivative terms for two identical [quantum lines](quantum-line/README.md). Its [independent checks](../../../notes/reviews/2026-12-13-crossing-assembly.md) give strict bounds on both coefficients at a right angle and a zero swap coefficient at rank two. The comparison with determinant fusion leaves two scalar identities at that angle for general rank.

For an [arbitrary irreducible line](representations/README.md), the ordered two-loop contact fixes the first jet up to translation and a twofold choice for nonrectangular diagrams. The [defining probe](representations/crossing.md) gives the full matrix and tests when its scalar is rational.

## Powers and individual ordered integrals

The [symmetric and exterior crossings](powers/README.md) give the
ordered quantum answer for both types of lines, including their
return factors. The [ordered chambers](chambers/README.md) compute
individual derivative words as series with truncation bounds. For
the [two-vertex case](chambers/pair.md) every word is elementary
at arbitrary transverse angle. The [connection coefficients](chambers/links.md)
have a separate link expansion with a vanishing theorem for every
two-slot graph. The first exact term for a fifth-order path is a
partial sum. The complete fourth-order connection coefficient is
still unevaluated.

## One exchange, including topological Fourier momentum

In eqs. (4.4)–(4.6) the component coupling the two tangents, with the color and $\hbar$ stripped, gives the measure

$$
\frac{\bar z\sin\theta}{\pi}
\frac{ds\,dt}{(s^2-2st\cos\theta+t^2+|z|^2)^2}.
$$

Set $(x,y)=(s-t\cos\theta,-t\sin\theta)$. Its absolute Jacobian is $\sin\theta$. The color operator $c_{\rho,\rho'}$ is the inverse invariant form acting in the two line representations, as in (4.12). Radial integration gives (4.13) for every transverse crossing angle,

$$
I_1=\hbar c_{\rho,\rho'}\,2\bar z
\int_0^\infty\frac{r\,dr}{(r^2+|z|^2)^2}
=\frac{\hbar c_{\rho,\rho'}}{z}.
$$

Fourier-transform the same exchange density against $\exp(i k s+i\ell t)$, where $k,\ell$ are the real momenta along the two lines. The squared momentum in the $(x,y)$ plane is

$$
|p|^2=k^2+\frac{(k\cos\theta+\ell)^2}{\sin^2\theta}.
$$

Insert $(r^2+|z|^2)^{-2}=\int_0^\infty u\,e^{-u(r^2+|z|^2)}du$ and perform both Gaussian integrals. For $|p|>0$ the result is

$$
\hbar c_{\rho,\rho'}\,\bar z\int_0^\infty
 e^{-|z|^2u-|p|^2/(4u)}du
=\frac{\hbar c_{\rho,\rho'}}{z}\,|z|\,|p|\,K_1(|z|\,|p|),
$$

where $K_1$ is the modified Bessel function of the second kind. At $p=0$ the integral gives $I_1$ directly. This transform measures a single exchange with momentum-resolved endpoints.

## The two orderings

Multiplication of the single-exchange measure by $z$ gives the probability density $|z|^2/\{\pi(x^2+y^2+|z|^2)^2\}$ in the relative plane. Take two independent copies. Their difference is rotation invariant. Fix $s_2>s_1$ by ordering the endpoints on the first line. For $t_2>t_1$ the difference lies in the cone spanned by $(1,0)$ and $(-\cos\theta,-\sin\theta)$, of opening $\pi-\theta$. For $t_2<t_1$ the opening is $\theta$. Thus the two ordered scalar integrals, including both propagators, are

$$
\frac{\pi-\theta}{2\pi z^2},\qquad \frac{\theta}{2\pi z^2}.
$$

One can also do the radial integral before imposing either ordering. For the length $r$ of the difference, combining the two squared denominators with the Feynman parameter $u$ gives the density per unit area

$$
\frac{2|z|^4}{\pi}\int_0^1
\frac{u(1-u)\,du}{[|z|^2+u(1-u)r^2]^3}.
$$

Indeed the integration over the translated common point contributes $\pi/(3[|z|^2+u(1-u)r^2]^3)$. Integrating the displayed density against $r\,dr$ gives $1/(2\pi)$ for each angular direction. All scalar ordering integrals are absolutely convergent.

Write $t_{A,\rho}$ and $t^A_{\rho'}$ for trace-dual generator insertions when the invariant form is the trace, or dual with respect to the supplied form in general. Choose the same multiplication convention along both oriented lines. The complete order-$\hbar^2$ coefficient in this prescription is

$$
[\hbar^2]R=
\frac{1}{2\pi z^2}
\left[
(\pi-\theta)\,t_{A,\rho}t_{B,\rho}\otimes t^A_{\rho'}t^B_{\rho'}
+\theta\,t_{A,\rho}t_{B,\rho}\otimes t^B_{\rho'}t^A_{\rho'}
\right].
$$

To exhaust the diagrams, write $m$ for the number of line endpoints and $v$ for the number of cubic bulk vertices. Contractions have $(m+3v)/2$ propagators and order $\hbar^{(m+v)/2}$. A crossing needs an endpoint on each line. At order two the possibilities are $(m,v)=(4,0),(3,1),(2,2)$.

* For $(4,0)$, same-line exchange vanishes on two parallel tangents. The two Wick pairings connecting the lines are exactly the two ordered integrals above. Path ordering already fixes the simplex on each line.
* For $(3,1)$, two endpoints on the same straight line attach to the cubic vertex. Move that line to the $x$-axis at $z_1$. Contracting (4.5) with its tangent gives the same bulk one-form $-y\,d\bar z+2(\bar z_{\rm bulk}-\bar z_1)\,dy$ for both legs, up to scalar denominators and a common orientation convention. Its exterior square vanishes.
* For $(2,2)$, the connected graph without tadpoles has two edges between the same bulk vertices. In the differential-form Feynman rule (8.26) their product is $\pm P\wedge P=0$ because $P$ lies in the exterior algebra of the three difference one-forms $dx,dy,d\bar z$. A tadpole contracts the antisymmetric cubic color tensor with the symmetric inverse form and vanishes. Vacuum components cancel in the normalized crossing.

The two exterior zeros persist for every smooth radial cutoff multiplying the propagator numerator. The displayed coefficients refer to separated straight lines, before any optional finite spectral translation.

## Color and an all-order check

For $\mathfrak{sl}_N$ in the defining representation with the trace pairing, $c_{\rho,\rho'}$ is the permutation of the tensor factors minus $1/N$ times the identity. The matrix-unit multiplication law gives

$$
t_A t_B\otimes (t^B t^A-t^A t^B)=N c_{\rho,\rho'},
\qquad
[\hbar^2]R=
\frac{c_{\rho,\rho'}^2}{2z^2}
+\frac{N\theta}{2\pi z^2}c_{\rho,\rho'} .
$$

In fact, for $\mathfrak{gl}_N$ the trace-dual of $E_{ij}$ is $E_{ji}$. Equal orders yield the identity and opposite orders yield $N$ times the permutation. Removing the scalar generator subtracts the same two single-trace contributions from both products, giving the displayed $\mathfrak{sl}_N$ difference. The coefficient of $\theta$ therefore has the dual Coxeter number of $\mathfrak{sl}_N$ in the normalization of §3.6.

For an abelian gauge algebra the bulk action is Gaussian. At order $n$, sorting the $s$ endpoints divides the unrestricted product integral by $n!$. The $n!$ pairings on the other line partition all its relative orders; each has the same color operator. Every self-contraction vanishes. Consequently the normalized abelian crossing at zero Fourier momentum is

$$
[\hbar^n]R=\frac{c_{\rho,\rho'}^n}{n!\,z^n},
\qquad
R=\exp\!\left(\frac{\hbar c_{\rho,\rho'}}{z}\right).
$$

The replay checks the angular weights by a conditional Gaussian integral, the Fourier transform, the two exterior cancellations and the ordered color tensors in independent trace-dual bases. Run from the repository root with SymPy installed.

~~~sh
python3 explore/line-defects/4d-cs-crossing/verify.py
~~~

## Complete individual cubic exchanges

The [arbitrary-angle calculation](angular-exchanges.md) evaluates each of the six original three-exchange ordering chambers for every transverse angle, with its complete color tensor. It includes the closed source-measure derivation, independent exact series enclosures, and the earlier perpendicular case. Run `python3 explore/line-defects/4d-cs-crossing/angular_exchanges.py` from the repository root. The [individual interacting calculation](individual-bulk/two_vertex.md) now completes both two-vertex chambers; the [remaining-topology proof](individual-bulk/remaining_topologies.md) includes the full gauge/ghost cancellations and assembles the ordinary cubic matrix.
