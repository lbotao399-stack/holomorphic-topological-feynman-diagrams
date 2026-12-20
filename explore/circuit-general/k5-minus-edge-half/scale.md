# Two elliptic scale masters for the generic fractional spoke

For the \(K_5-e\) order and normalization in [the main note](README.md),
let the unique strictly half-integral index be on a spoke, and scale
the three edges incident to its trivalent vertex together:
\[
(t_0,t_1,t_2)=(s,us,vs)
\]
after relabelling if necessary. Hold the positive shape ratios \(u,v\)
and all remaining edge parameters fixed (one of the latter fixes the
projective gauge). The logarithmic measure includes \(ds/s\) with
unit Jacobian. The cotree polynomial has the form
\[
P(s)=A+Bs+Cs^2,\qquad A,B,C>0.
\]
A spanning tree can include all three spokes, or exactly one of them;
it cannot include none. This gives the degree and nonzero constant and
leading coefficients. It can also include exactly two spokes.
Let \(r\) be the sum of the three spoke indices. Proper-subset power
counting gives \(0<r<2q\): positivity gives the first inequality
and the complementary \(K_4\), which has three loops, gives the
second. The scale integral, after extracting the shape monomial,
is
\[
I_{\mathrm{scale}}=\int_0^\infty \frac{s^{r-1}}{P(s)^q}\,ds .
\]

## Exact reduction at a nonsingular shape

The roots of \(P\) are real and negative. Indeed the cotree polynomial
is \(\det(M+sN)\), using the cycle matrix of the graph, with \(M,N\)
positive semidefinite. The positive constant term makes \(M\)
positive definite. Conjugating by \(M^{-1/2}\) shows that the degree
two is the rank of the positive semidefinite second matrix, proving
the root assertion. Write \(P=C(s+a)(s+b)\), where \(a\ge b>0\).

Assume \(a>b\). Let \(f=s^{r-1/2}/P^{q-1/2}\), a rational
function since both \(q,r\) are strictly half-integral. Put
\(F=sP\) and \(y^2=F\). Thus the scale differential is \(f\,ds/y\).
It is regular at both ends of the positive path; its only poles
are at the two negative branch points. The rational reduction
\[
f=A_0+A_1s+D(R),\qquad
D(R)=F R'+\tfrac12 F'R
\tag{1}
\]
is constructive. At a root \(\rho\) of \(P\), the leading pole
at order \(j\) of \(D(c/(s-\rho)^j)\) is
\((1/2-j)F'(\rho)c/(s-\rho)^j\). Cancel successive principal
parts at the two roots, from the highest order down to one.
The sum \(R\) of these principal parts is rational over the
coefficient field by conjugation, and \(R=O(1/s)\).
The remainder is polynomial of degree at most one: \(f=O(1)\)
at infinity, and \(D(R)=O(s)\). This proves (1) with no integration
by parts at a singular boundary.

For a convergent second master, put \(\rho=-a,\ \sigma=-b\).
The identity
\[
D\bigl((s-\rho)^{-1}\bigr)
 =\tfrac C2(s-\rho)-\frac{C\rho(\rho-\sigma)}{2(s-\rho)}
\]
rewrites \(s\) as a sum of \(1\), \((s-\rho)^{-1}\), and an
exact derivative. In the resulting decomposition the total exact
primitive is \((R+2A_1/[C(s-\rho)])y\). It tends to zero at
both endpoints: at zero the rational prefactor is finite, and
at infinity its \(1/s\) term cancels because the updated exact
differential's coefficient, \(D(R+2A_1/[C(s-\rho)])\), has
no term linear in \(s\).

The two convergent masters are explicit. Write \(m=1-b/a\)
and use complete elliptic integrals with **parameter** \(m\):
\[
K(m)=\int_0^{\pi/2}(1-m\sin^2\theta)^{-1/2}d\theta,\qquad
E(m)=\int_0^{\pi/2}(1-m\sin^2\theta)^{1/2}d\theta.
\]
Substituting \(s=b\tan^2\theta\) gives
\[
\int_0^\infty\frac{ds}{y}=\frac{2K(m)}{\sqrt{Ca}},\qquad
\int_0^\infty\frac{ds}{(s+a)y}
  =\frac{2(K(m)-E(m))}{a m\sqrt{Ca}} .
\]
The second formula follows by differentiating the first integral
for \(K(m)\), or integrating the derivative of
\(\sin\theta\cos\theta/\sqrt{1-m\sin^2\theta}\).
Substitution of these masters in (1) now yields the scale answer
\[
\boxed{I_{\mathrm{scale}}
      =\frac{2}{\sqrt{Ca}}\bigl(A_0 K(m)-a A_1 E(m)\bigr).}
\]
For a repeated negative root \(a=b\) do not use the simple-root
recursion. Directly,
\[
I_{\mathrm{scale}}=C^{-q}a^{r-2q}\mathrm B(r,2q-r).
\]
These formulae remove the scale variable for every convergent
input in this spoke sector. They neither evaluate the remaining
shape variables nor specify their numerical period span.

## A genuine two-dimensional check on an admissible shape

Take the spoke shape \((1,2,3)\), all six other parameters equal
to 1, and \(q=5/2\). The cotree sum gives
\[
P(s)=3+48s+176s^2,\qquad B^2-4AC=192.
\]
The two convergent input vectors
\[
(\tfrac12,1,2,1,1,1,2,2,2),\qquad
(\tfrac12,2,2,1,1,1,1,2,2)
\]
have \(r=q+1\) and \(r=q+2\), so \(f\) is \(s^3/P^2\) and
\(s^4/P^2\) respectively. Their two reduction rows in the ordered
forms \((ds/y,s\,ds/y)\) are
\[
(-1/96,-5/64),\quad(43/33792,5/528),\qquad
\det=5/6488064.
\]
In both cases \(R=N/P^2\); the four coefficients of \(N\),
from constant through cubic, are
\[
(1/16,143/96,34/3,55/2),\quad
(-43/5632,-2/11,-1459/1056,-10/3).
\]
The polynomial identities in (1) can be checked by multiplying
by \(P^2\). The two classes are genuinely independent *on this
algebraic scale curve*: a rational primitive of a combination
could have only a simple pole at infinity, since the differential
has at most a double pole there and no poles elsewhere. A
genus-one curve has no nonconstant function with only a single
simple pole (Riemann–Roch). Hence only the zero combination is
exact. This statement does not assert algebraic independence
of the definite integrals; it also does not rule out cancellations
or further reduction after integrating the remaining shape
variables. The [uniqueness subfamily](spoke.md) is one example in
which doing the integrations in a different order gives elementary
\(\pi^2,\pi^4\) values despite a general elliptic scale representation.

Run `python3 explore/circuit-general/k5-minus-edge-half/scale.py`
to reconstruct the three cotree coefficients, replay both exact
Hermite reductions and verify the stated convergence margins.
