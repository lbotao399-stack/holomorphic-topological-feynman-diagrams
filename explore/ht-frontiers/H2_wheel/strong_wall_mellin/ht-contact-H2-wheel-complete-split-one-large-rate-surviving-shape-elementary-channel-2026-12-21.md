# Full surviving-shape elementary channel and a provably new angle at a=2
For the fixed physical wheel Euler fibre, let \(L(a)=\lim_{b\to\infty}b^{-3}F(a,b)<0\). Earlier work isolated all 816 negative bulk rows. Every one of these rows is elementary in the same surviving shape parameter; in particular
\[
\frac{L(a)}{\pi}\in \sqrt a\,\mathbb Q(a)+\pi\,\mathbb Q(a)+\arctan(\sqrt a)\,\mathbb Q(a).
\]
This is a leading coefficient, not the entire integrated wheel or a property of its arithmetic.

For a row let \(U,V\) be its two half-integer inverse star powers and \(A,Z,B,C\) its four nonnegative powers in \(x,z,1-x,1-z\). The exact y integral is a rational multiple of \(\pi\); its two-opposite-spoke factor is rational in \(a\). In the remaining square put \(u=ax+z\), with \(dx\,dz=dx\,du\). For fixed u, integrate the polynomial \(x^A(1-x)^B(u-ax)^Z(1-u+ax)^C\) on
\[
 \max(0,(u-1)/a)\le x\le\min(1,u/a).
\]
It is a polynomial in u on each of the three intervals cut by \(\min(a,1),\max(a,1)\). Its outer measure is \(u^{-U}(a+1-u)^{-V}du\). Under \(w=\sqrt{u/(a+1-u)}\), the integrand is an even rational function in w with coefficients rational in a, with finite poles only at \(0,\pm i\). Such a primitive consists of an odd rational part and a multiple of \(\arctan w\): partial fractions in \(w^2\) give the result by the usual recurrence for \((1+w^2)^{-j}\); Laurent monomials have no logarithmic \(dw/w\) term. Actual integrated endpoint limits of each combined piece are finite. The odd rational part then vanishes at 0 or infinity when the endpoint is present. Interior endpoints are \(\sqrt a,1/\sqrt a\), yielding \(\sqrt a\,\mathbb Q(a)\) for the rational part and \(\arctan(1/\sqrt a)=\pi/2-\arctan(\sqrt a)\) for the angle. This gives the claimed form on either side of a=1 (at which the degenerate middle segment is omitted).

The exact three-segment replay gives
\[
 L(2)=\pi\left[-\frac{253184}{40425}\pi
 +\frac{365056}{67375}\sqrt2
 +\frac{507392}{40425}\arctan\sqrt2\right].
\]
It symbolically differentiates all three normalized primitives back to the exact respective rational densities before evaluating the endpoints. The fast exact Q-cache replay exited 0; the standalone physical source and coefficient reconstruction is staged as the same stem with -a2-replay.py.

This coefficient is not in \(\pi\,\overline{\mathbb Q}+\mathbb Q\pi^2\). Otherwise \(\theta-q\pi\) would be algebraic for \(\theta=\arctan\sqrt2\) and rational \(q\). Its doubled imaginary exponential is algebraic (\(e^{2i\theta}=(1+i\sqrt2)/(1-i\sqrt2)\) and \(e^{2iq\pi}\) is a root of unity), so Hermite–Lindemann forces \(\theta-q\pi=0\). But then \(2\cos(2\theta)=-2/3\) would be a rational algebraic integer, impossible. Thus the angle contribution cannot be hidden in the balanced unit ray's rational π/π² channel. This proves no irrationality statement concerning \(\zeta(5)\) or the whole-wheel period.

## Full closed shape function (generic symbolic extraction passed)
Put \(P(a)=2355a^4+4905a^3+2865a^2+315a\) and \(R(a)=2355a^{7/2}+4120a^{5/2}+1701a^{3/2}-160\sqrt a-120/\sqrt a\). The three exact rational primitives with symbolic positive \(a>1\), not just the \(a=2\) specialization, give
\[
L(a)=\frac{256\pi}{1819125}\left[R(a)+\left(P(a)+120(1+a^{-1})\right)\arctan\sqrt a-\frac{\pi}{2}P(a)\right].
\]
The original integrands for the 816 bulk rows are real analytic in \(a>0\): at each positive centre the relative change of \(ax+z\) and \(a(1-x)+1-z\) is bounded uniformly by the relative change of a, and their binomial series are uniformly absolutely dominated by the integrable centre-row weights. The expression displayed is real analytic on the same interval. Continuation therefore proves it also for \(0<a\le1\) without assuming a third-terminal symmetry. The standalone all-shape reader reconstructs Q and each of three primitives, verifies by differentiation, and checks the previously obtained a=1 and a=2 values.

In this \(\lim_{b\to\infty}\) coefficient, \( L(a)/\sqrt a \to -20480\pi/1819125\) as \(a\downarrow0\), and \(L(a)/\sqrt a\to -294912\pi/12733875\) as \(a\to\infty\). For the latter use \(\arctan\sqrt a-\pi/2=-\arctan(1/\sqrt a)\); the \(a^{7/2},a^{5/2},a^{3/2}\) powers cancel exactly and the surviving coefficient inside the bracket is \(-1152/7\). These are iterated limits of the cubic coefficient and must not be substituted for the independent simultaneous \((a,b)=(\alpha s,\beta s)\) limit. Replays: the a=2 exact specialization was checked; the symbolic Q-cache check hard exited zero and the [from-scratch generic checker](ht-contact-H2-wheel-complete-split-one-large-rate-surviving-shape-elementary-channel-2026-12-21-all-shape-replay.py) reconstructed the physical numerator, verified all three primitives by differentiation, and exited successfully.