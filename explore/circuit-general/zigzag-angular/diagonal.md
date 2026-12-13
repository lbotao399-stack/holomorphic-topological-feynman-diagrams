# Why the diagonal reduction terminates

Consider a convergent scalar graph in [multiply.py](multiply.py) or
[paired.py](paired.py) in dimension \(2q\). The argument below works at
each integer level admitting the stated triangle and path forms. It uses
the common open Mellin strip of [the spectral calculation](spectrum.md).
The final edge factors involving only the external points have no poles
on the open diagonal. Put \(b=\bar z,\ W=z-b,\ X=\log(zb)\) and
\(Y=\log((1-z)(1-b))\). The [word conventions](boundary_words.md) give
\(F=P_{01}-P_{10},\ G=P_{010},\ K=P_{0100}-P_{0010}\).
Use \(g=G(1-z), k=K(1-z)\) for the reflected path.

## An angular identity at arbitrary level

Set \(d=q-2\). For two Mellin poles \(p,r\), the integer difference
\(h=p-r\) satisfies \(|h|\le d\). The term with no Taylor derivative
in the angular sum has the polynomial

\[
 \begin{aligned}
 C_h &=
 \sum_{j=0}^d(-1)^j\binom{d+j}{j} b^j W^{d-j}
 \frac{d!}{(d-j)!}h\prod_{m=j+1}^d(h-m)\\
 &=(-1)^d d!h\,[s^d]\frac{(1+Ws)^{d-h}}{(1-bs)^{d+1}}\\
 &=(-1)^d d!h\sum_{j=0}^d
    \binom{d-h}{j}\binom{d+h}{d-j} z^j b^{d-j}.
 \end{aligned}
\]

For the last equality expand \(1+Ws=(1-bs)+zs\).
Matching the monomials after shifting \(j\) by \(h\) gives
\(z^h C_h+b^h C_{-h}=0\) for \(0\le h\le d\), including \(C_0=0\).

The three overlapping pole intervals have multiplicities at most three.
For partial fraction orders \(i,j\) and a logarithm power \(m\),
the polylogarithm before the Taylor derivatives has order \(i+j-1-m\).
Only \(i=j=3\) can give total weight five. For each \(m=0,1,2\)
the multiplier of the two leading partial fraction coefficients
contains the common factor
\((-1)^m\binom{4-m}{2}/m!\), independent of which pole leads.
The two powers of the radial variables differ by \(h\). Thus switching
the poles cancels this entire weight by the angular identity. Higher
Taylor derivatives decrease weight and rational terms carry at most
two logarithms. Every path has weight at most four.

After the triangular basis change in [multiply.path](multiply.py),
a path is linear in \(Y,F,G,K\) with rational functions of \(z,b\)
and polynomial coefficients in \(X\). Its diagonal denominator divides
\(W^{2q-3}\). For the \(F,G,K\) coefficients the remaining denominator
divides \((zb)^{q-2}\). The reflected path exchanges the hubs.
The [triangle coefficient bound](../../../notes/reviews/2026-12-13-diagonal.md)
gives the same diagonal order for each star, with polynomial numerator
and no extra hub denominator on its \(F\) term.

## Independent values on the open diagonal

The shuffle identities and the last-letter derivative yield

\[
 \begin{aligned}
 \partial_z F&=X/(z-1)-Y/z,\\
 \partial_z G&=(XY+F)/(2z),&
 \partial_z K&=(3G/2-X(F+XY)/4)/z,\\
 \partial_z g&=(XY-F)/(2(z-1)),&
 \partial_z k&=(3g/2-Y(XY-F)/4)/(z-1).
 \end{aligned}
\]

Under exchanging \(z,b\) the odd functions are \(F,K,k\).
They vanish on \(z=b=x\), \(0<x<1\). The even functions \(G,g\) obey
\(G'(x)=XY/x,\ g'(x)=XY/(x-1)\), with \(X=2\log x\) and
\(Y=2\log(1-x)\).

The four diagonal values \(X,Y,G,g\) are algebraically independent
as functions over \(\mathbb C(x)\). For a proof, let \(A,B\) continue
their germs around zero and one counterclockwise, respectively.
Put \(c=4\pi i,\ L=2\operatorname{Li}_2(x)\) and
\(M=2\operatorname{Li}_2(1-x)\). In the following table each of
\(u,v,r,s\) is a constant. The last two rows follow by integrating
the preceding derivative identities.

| Germ | \(A\) | \(B\) |
| --- | --- | --- |
| \(X\) | \(X+c\) | \(X\) |
| \(Y\) | \(Y\) | \(Y+c\) |
| \(L\) | \(L\) | \(L-cX/2\) |
| \(M\) | \(M-cY/2\) | \(M\) |
| \(G\) | \(G-cL+u\) | \(G+cX^2/4+r\) |
| \(g\) | \(g+cY^2/4+v\) | \(g-cM+s\) |

For \(L,M\) the constants in the shifted branches vanish by taking
the limit at the branch point. Compute \(C=(BA)^{-1}AB\), with
\(AB(f)=A(B(f))\). It fixes \(X,Y\) and translates
\((L,M,G,g)\) by
\((-c^2/2,c^2/2,c^3/4,-c^3/4)\). In particular the two dilogarithms
also change. Taking the next commutators gives

\[
 \begin{aligned}
 (AC)^{-1}CA &: \quad G\longmapsto G+c^3/2,\\
 (BC)^{-1}CB &: \quad g\longmapsto g-c^3/2 .
 \end{aligned}
\]

Each displayed translation fixes the other five entries. A polynomial
relation must therefore vanish on an infinite Cartesian lattice in
\(G,g\) at fixed \(x,X,Y\). Each coefficient vanishes, and continuing
the remaining polynomials in \(X,Y\) around zero and one separately
proves the claim.

Now hold \(b\) fixed and use the \(z\) equations at \(z=b\) with
arbitrary initial values of \(X,Y,G,g\) but zero initial values for
\(F,K,k\). The resulting formal Laurent series of each unshifted path
and triangle is regular. To see this, the physical positive integrals
are locally bounded at separated external points. Finiteness at one
separated configuration follows from convergence and Fubini. Moving the
external point by a smooth change of variables fixing the hubs, supported
away from them, changes every distance and every internal volume element
by bounded factors in a sufficiently small neighbourhood. A finite chain
of such changes reaches any other separated configuration.

If a highest pole were present, setting \(z=x+i y,\ b=x-i y\) and
letting \(y\) tend to zero would force its coefficient on the physical
diagonal to vanish for all \(0<x<1\). The local holomorphic continuation
in the two independent coordinates gives that coefficient as a polynomial
over \(\mathbb C(x)\) in the four diagonal values above. Their independence
forces every coefficient to vanish identically. Descending through the
remaining pole orders proves regularity with arbitrary even initial data.

## The linear residues vanish before simple poles are integrated

In the same \(z\) equations now give \(F,K,k\) three independent initial
values at \(z=b\). Each path or triangle is affine in the three values,
and a linear coefficient has pole order at most \(2q-3\). The angular
measure supplies \(W^{2q-2}\). A term of first degree in the odd initial
values uses a linear coefficient of **one** factor and the regular
unshifted part of every other factor. Consequently it has zero formal
\(z\)-residue.

Partial fractions preserve this statement. Reducing a higher diagonal
pole adds a \(z\) derivative whose formal Laurent residue is zero. Its
physical boundary is computed separately by [Stokes](boundary_words.md).
Terms with no diagonal pole are regular on the open diagonal. Once the
remaining poles are simple, the coefficient of the first degree in the
odd initial values is exactly the collection of terms containing one odd
factor. Each is zero over the rational functions of \(b\) with all even
logarithm and ladder powers independent.

The derivative equations never increase the number of factors from
\(F,G,K,g,k\). A product of two paths, or a path and one triangle, thus
has no remaining odd simple poles. For even parity exchange \(z\) and
\(b\) under the integral. This gives the divided difference
\((R(b)-R(z))/(2W)\) of the rational coefficient, removing the pole.

## The path with two triangles

For the remaining family \(V7_3\) there are at most three factors, and
no reflected path. A cubic odd term can only be \(F^3 X^m\) or
\(F^2 K\), with \(0\le m\le2\). Its rational coefficient before
restriction to the diagonal has only powers of \(z,b,W\) in its
denominator. Indeed both stars must contribute \(F\). To retain three
factors, derivatives may only differentiate rational coefficients,
differentiate \(X\), replace \(G\) by a multiple of \(F/z\), or
replace \(K\) by multiples of \(G/z\) and \(XF/z\). The numerator
weight bound controls \(m\). There is no direct additional edge at
the hub one for this family. The simple-pole coefficients are therefore
Laurent polynomials in \(b\).

For an exponent other than \(-1\) integrate that Laurent monomial
using the tangential derivative \(\partial_z+\partial_b\), which
annihilates \(1/W\). When it acts on the transcendental function it
lowers its weight. For exponent \(-1\) put \(T=F^3\) or \(F^2 K\)
and use the tangential primitive

\[
 \frac{X^{m+1}T}{2(m+1)W}.
\]

Its two Stokes boundaries vanish. At each puncture every factor of
\(F,K\) has zero constant term at degree zero, even allowing local
logarithms. This also follows from antisymmetry and single-valuedness,
since the degree-zero term would be a polynomial in the radial logarithm.
All other powers there have positive radial degree. Differentiating
the explicit logarithm gives

\[
 \frac{X^mT}{2W}\left(\frac1z+\frac1b\right)
 =\frac{X^mT}{bW}-\frac{X^mT}{2zb}.
\]

The second term is ordinary. The derivatives acting on \(T\) become
even simple poles except for the \(XF/z\) term of \(\partial_zK\)
and its reflected counterpart, which give \(F^3X^2\) and can be
handled once more by the same rule. Equivalently \(K+X^2F/8\)
has no odd term in its \(z\) derivative. This proves termination of
the extra branch in [integrate_z5.py](integrate_z5.py), with ordinary
numerators of weight at most eight. In particular no new diagonal
period is required.

## Checks

[check_diagonal.py](check_diagonal.py) tests the angular identity as
a polynomial, all three monodromy commutators with undetermined constants,
and the absence of every negative formal Laurent coefficient for the
path spectra through \(q=7\). It uses \(W=b(b-1)\tau\), solves the
three derivative equations as truncated polynomials and keeps \(b\)
and the initial \(X,Y,G\) independent. Reproduce the
[receipt](diagonal.json) in this directory with

~~~sh
python -B check_diagonal.py | diff - diagonal.json
~~~
