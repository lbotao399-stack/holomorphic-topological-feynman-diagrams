# Polynomial angular insertions on two-ground trees

There is also an all-order calculation at **either parity**, allowing an unbounded cycle rank in one block. Use the [same harmonic forms and orientation](../README.md#original-integrals-and-graph-coverage). A root \(q\) sends to 0 and 1. Every other aerial vertex \(w\) sends first to a ground \(u\), then to its parent \(p\) toward \(q\). Each subtree attached directly to the root uses one ground throughout. Different subtrees may choose either ground.

We integrate arbitrary polynomials in the following real angle lifts. At a ground use \(\arg(w-u)/\pi\) in \((0,1)\). On \(w\to p\), lift
\[
 \Phi=\frac{1}{2\pi}\arg\frac{p-w}{p-\bar w}
\]
continuously from zero as the radius of \(w-u\) increases from zero at its fixed angle. The coincident-direction locus has measure zero. Each lift is bounded. These are scalar insertions multiplying the exterior integrand, without differentiating any branch jump. They use the original propagator angles and do not assert convergence for arbitrary spatial derivatives of the singular propagators.

## A polynomial per branch

Write \(w=u+r e^{i\pi s}\), \(p=u+R e^{i\pi t}\), where \(s,t\in(0,1)\). As the radius goes from zero to infinity, the numerator argument changes by \(\pi(s-t)-\pi\operatorname{sgn}(s-t)\). Indeed \(1-x e^{i\alpha}\) for increasing positive \(x\) approaches argument \(\alpha-\pi\) for \(0<\alpha<2\pi\) and \(\alpha+\pi\) for \(-2\pi<\alpha<0\). The corresponding denominator change is \(\pi(1-s-t)\). Hence
\[
 \Phi(0)=0,\qquad \Phi(\infty)=s-\mathbf 1_{s>t}.
\]
Integrate descendants first. Their result at \(w\) is a polynomial \(f(s)\) by induction. Only the vertical part of \(ds\wedge d\Phi\) can saturate the two coordinates of \(w\), whose orientation is \(dr\wedge ds\). Thus the monomial \(s^a\Phi^b\) acts by
\[
 K_{a,b} f(t)
 =-\frac1{b+1}\left(
  \int_0^t s^a f(s)s^{b+1}\,ds
  +\int_t^1 s^a f(s)(s-1)^{b+1}\,ds\right).
\]
The upper endpoint computation is independent of \(R\), so products of child polynomials are valid at the next vertex. The [absolute convergence argument](../README.md#original-integrals-and-graph-coverage) applies after multiplication by any bounded polynomial of these lifts. At \(q\) multiply the left children into \(P(s)\) and the right children into \(Q(t)\), including the corresponding powers of the two root angles. The integral is
\[
 \int_0^1 Q(t)\left(\int_0^t P(s)\,ds\right)dt .
\]
All steps use only rational polynomial arithmetic for rational input.

This gives a uniform nonvanishing test. Give every non-root parent edge an odd positive exponent, with arbitrary nonnegative ground exponents. Each branch integral then multiplies the fixed sign from its children by \(-1\), strictly at every interior angle. The final answer has sign \((-1)^{n-1}\) at \(n\) vertices. For example the uninserted 010212 vanishes. Inserting one power on each parent edge gives
\[
  K_{0,1}1(t)=-\frac{t^3+(1-t)^3}{6},
  \qquad I_{\rm inserted}=\frac12\left(-\frac1{12}\right)^2
  =\frac1{288}.
\]

## Two uninserted families

For the rest write \(K=K_{0,0}\). Its kernel is \(\mathbf 1_{s>t}-s\), so \((Kf)'=-f\) and \(\int_0^1Kf=0\). In particular \(K1(t)=1/2-t\).

If \(a,b\) count left and right leaves attached directly to the root and \(n=a+b+1\), put \(M_j=0\) for odd \(j\) and \(M_j=2^{-j}/(j+1)\) for even \(j\). Integrating the two powers of \(1/2-t\) gives
\[
 I=\frac{2^{-(a+1)}M_b-M_n}{a+1}.
\]
For \(b=0\) the \(a\) triangles sharing the same ground edge in the physical graph form a single block of rank \(a\) when \(a\ge1\). The value is nonzero for every \(a\).

Instead take a left path of length \(a\) and a right path of length \(b\), allowing either path to be empty. With the Bernoulli polynomials characterized by \(B_0=1,\ B_j'=jB_{j-1}\) and zero mean for \(j>0\), one has \(K^j1=(-1)^j B_j/j!\). Thus for \(n\ge2\)
\[
 I=\frac{(-1)^{a+b}}{(a+1)!b!}
       \int_0^1(B_{a+1}(t)-B_{a+1}(0)) B_b(t)\,dt
   =(-1)^b\,\frac{B_n(0)}{n!}.
\]
For \(b>0\), transfer derivatives by parts from the first polynomial until it is linear. The endpoint terms vanish until then because \(B_j(0)=B_j(1)\) for \(j>1\), leaving the stated endpoint value. For \(b=0\) use the mean and \(B_n(1-t)=(-1)^n B_n(t)\), immediate from the defining recursion. The one-vertex case is \(1/2\).

## Exact checks

[angles.py](angles.py) compares all 27 eligible representatives through fifth order with the independently integrated table. For two insertion patterns on each it also orders every angle variable directly, with the two root angles in increasing order. The parent indicators then become constants, and the integral of the monomial in increasing order with exponents \(d_1,\ldots,d_h\) is
\[
 \prod_{j=1}^h \frac1{j+\sum_{i=1}^j d_i}.
\]
This gives 54 independent whole-domain checks in addition to 342 uninserted path and star checks through 18 vertices. [Receipt](angles.json).

~~~sh
python3 -B angles.py
~~~
