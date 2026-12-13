# Weight seven suffices for the three seven-vertex cores

For every convergent positive integer scalar input in dimension \(2q\)
with edge powers strictly below \(q\), the three periods for
\(V7_0,V7_2,V7_3\) in the [position normalization](spectrum.md) lie in

\[
 \mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)
 +\mathbb Q\zeta(3)^2+\mathbb Q\zeta(7).
\]

For \(V7_0,V7_2\) the [two planar duals](dual.md) prove this at
arbitrary level. Below is an independent exclusion of weight nine
in the paired angular representation and a proof excluding both eight
and nine in the remaining \(V7_3\) family. The claim concerns the
weight bound in this coefficient ring. It requires no conjecture on
arithmetic independence.

## Exponents on one factor

Use \(D=q-2\), \(W=z-b,\ b=\bar z\), \(X=\log(zb)\),
\(Y=\log((1-z)(1-b))\), and the [single-valued functions](boundary_words.md)
\(F,G,K\). For a three-link path let \(s\) be \(3q\) minus its five
position powers. For a two-link path through a single trivalent vertex
let \(s\) be \(2q\) minus its three position powers. In both cases
\(s\) is the upper endpoint of the last pole interval. The first
interval starts at one. Call the integer range
\[
 0\le m\le s+D-1
\]
the range for this factor. The assertions below concern numerator
exponents **after** clearing the diagonal denominator \(W^{2D+1}\).
Hub powers remain in the Laurent monomial.

* In a three-link path the weight-four term is a polynomial times
  \(K\). Both separate polynomial degrees are in range.
  At weight three the possible functions are \(G,XF,X^2Y\).
  Each Laurent monomial has at least one exponent in range.
* For a triangle the weight-two coefficient of \(F\) is polynomial
  with both separate degrees in range. At weight one the coefficient
  of \(Y\) is a Laurent polynomial in \(z,b\) with at least one exponent
  of each monomial in range. For \(X\) use \(1-z,1-b\) instead.

To prove these claims, use the [Mellin expansion](spectrum.md).
For a triangle the same derivation stops after two convolutions. With
link powers \(a,c\) and radial power \(e\), the intervals are
\([1,q-a]\) and \([q-a-e+1,s]\) with \(s=2q-a-c-e\).
The strict bounds \(a,c,e<q,\ a+c+e>q\) give an open strip by comparing
their endpoints. The two gamma ratios and angular sum have exactly
the same form as in the three-link calculation. The maximum pole
multiplicity drops to two.

For a pair of poles \(p,r\) of orders \(i,j\) and Taylor index \(t\)
the total weight at positive polylogarithm order is \(i+j-1-t\).
A monomial in the angular polynomial has degree \(D\), say
\(z^u b^{D-u}\). After including the radial powers the exponents are

\[
 s-r+u,\qquad s-p+D-u,\qquad 0\le u\le D .
\]

Every pole of maximum possible multiplicity lies in **all** intervals,
hence in \([1,s]\). If one of the two poles has maximum multiplicity,
the corresponding exponent is in range. For \(t=0\) the
[angular binomial identity](diagonal.md) strengthens this statement.
With \(h=p-r\) it restricts the support to
\(\max(0,-h)\le u\le\min(D,D-h)\), so both exponents lie between
\(s-\min(p,r)\) and \(s+D-\max(p,r)\). Thus just one pole of
maximum multiplicity puts **both** exponents in range. Moreover
all terms with \(t=0\) and \(i=j\) cancel under exchange of the poles,
by the same identity.

In the path, weight four requires either \(i=j=3,\ t=1\) or
\(\{i,j\}=\{2,3\},\ t=0\). In the first case the multipliers of
\(S_4,XS_3,X^2S_2\) are in the ratio \(6,-3,1/2\) by the residue
binomial formula. In the second, pairing the two orders gives
\(3+3,-(2+1),1/2\). The sign change from interchanging \(i,j\)
cancels the angular sign. This proves the stated \(K\) form and
support. At weight three the only possible case without a triple pole
is \(i=j=2,t=0\), which cancels. The remaining terms are combinations
of \(S_3,XS_2,X^2S_1\), yielding the claimed Laurent support. Terms
of nonpositive polylogarithm order contain at most two logarithms.

For the triangle, weight two has the analogous alternatives
\(i=j=2,t=1\) and \(\{i,j\}=\{1,2\},t=0\), giving coefficients in
the ratio \(2,-1\) on \(S_2,XS_1\). This is \(F\).
At weight one the \(Y=-S_1\) coefficient needs a double pole since
\(i=j=1,t=0\) cancels. The nonpositive polylogarithm orders contribute
only rational terms and powers of \(X\). Interchanging the fixed hubs
gives the \(X\) assertion from the \(Y\) one. These two logarithm
coefficients are unambiguous since \(X,Y\) are independent over the
rational functions, by continuation around their respective punctures.

## Highest input weight

The plane measure supplies \(W^{2D+2}\). In a [paired graph](paired.py)
let the direct edge have power \(d\) and endpoint \(a=0\) or \(1\).
Total position power \(6q\) gives \(s_1+s_2=d\).
The weight-eight rational coefficient therefore has the form

\[
 \frac{P(z,b)}{(z-a)^d(b-a)^d W^{2D}},
 \qquad \deg_zP,\deg_bP\le d+2D-2 .
\]

Reflection of one path preserves these separate degree bounds.
Expand about \(a\). Every exponent after including the hub powers is
at most \(2D-2\). A nonnegative first exponent gives only higher
diagonal poles by binomial expansion. A negative one can also give
an ordinary principal part, but its second exponent is then at most
\((2D-2)-2D=-2\). There is no simple ordinary pole in both variables.
Thus a weight-nine endpoint cannot occur in either paired graph.
The stronger weight-seven result follows independently from [duality](dual.md).

For \(V7_3\) there is one path and two triangles. Now
\(s_1+s_2+s_3=q\) and the common diagonal exponent is
\(R=3(2D+1)-(2D+2)=4q-7\). Its weight-eight integrand is

\[
 \frac{P(z,b)}{W^R} K F^2,\qquad P(z,b)=P(b,z),\qquad
 \deg_zP,\deg_bP\le q+3D-3=R-2 .
\]

Symmetry holds because each leading function and each individual
diagonal denominator are antisymmetric. Expanding \(z=b+W\)
gives only poles of order at least two. The rational part has a
rational \(z\) primitive \(H\) tending to zero at infinity.
Integrating by parts leaves a boundary and
\(-H\partial_z(KF^2)\), of weight seven. The boundary itself has no
weight-eight component. Indeed in a local chart a contribution keeping
the full weight must use only regularized endpoint constants, since
a nonempty iterated-integral word at zero has zero constant term with
the logarithms set to zero. The odd \(F,K\) have vanishing regularized
constants at every puncture.

## Excluding weight eight in the final integral of \(V7_3\)

There are two sources of weight-seven integrands. We exclude ordinary
double simple poles for both, before evaluating their periods.

**The original weight-seven terms.** Exactly one of the three factors
drops by one in weight. Expand in the one hub about which its Laurent
polynomial is written. The two other factors are polynomials, and
their separate degrees are unchanged by translating the hub. Every
term is therefore

\[
 (z-a)^i(b-a)^j W^{-R}
 \quad\text{with at least one of }i,j\text{ in }[0,R-2].
\]

An ordinary double simple pole, or a simple diagonal pole with
coefficient \((b-a)^{-1}\), requires \(i+j=R-2\) by homogeneity.
In this case both exponents are in range. Expanding \(z-a=b-a+W\)
then gives only higher diagonal poles. For all other total degrees,
partial fractions about this same hub preserve homogeneity, as does
reflection of an even simple diagonal term. An ordinary double simple
pole and an exceptional logarithmic tangential primitive are therefore
both excluded.

**The derivative of the top term.** By the [letter equations](diagonal.md)
each coefficient is a multiple of \(H/(z-a)\), \(a=0,1\).
In the corresponding translated coordinates \(x=z-a,\ y=b-a\), write
a monomial of \(P\) as \(x^i y^j\). Its contribution to \(H\) is

\[
 H_{ij}=\sum_{u=0}^{i}\binom iu
 \frac{y^{i+j-u}W^{u-R+1}}{u-R+1}.
\]

It vanishes at infinity in \(z\), so this is the same primitive for
either expansion centre. Once more the only exceptional homogeneous
degree for \(H_{ij}/x\) requires \(i+j=R-2\). For that degree

\[
 H_{ij}(0,y)=
 \frac{(-1)^{R+i}}{y}\frac{i!\,j!}{(R-1)!}.
\]

This follows by expanding the beta integral
\(\int_0^1 t^j(1-t)^i dt\). Since \(R\) is odd, the value changes sign
under \(i\leftrightarrow j\). The symmetric coefficients of \(P\)
cancel the full sum. With common denominator \(W^{R-1}\) the remaining
numerator at this degree is divisible by \(x\). After cancellation
its degree in \(x\) is at most \(R-3\), which again gives only higher
diagonal poles.

Thus weight seven contributes boundaries of weight at most seven and
terms lowered to weight at most six. The linear odd simple diagonal
residues cancel by the [formal residue proof](diagonal.md).
Nonexceptional cubic terms use polynomial or Laurent tangential
primitives and drop by one in weight. At lower weight the logarithmic
tangential step has vanishing boundary and cannot increase the weight
of the integrand. The remaining ordinary simple-pole moments require
at most one new letter, hence weight at most seven. The
[finite coefficient-ring calculation](dual.md) covers all these
letters, their changes of chart and products of the resulting
constants at this bound.

## Direct checks

[check_higher.py](check_higher.py) verifies the separate numerator
bounds directly on the spectral polynomials and on the independent
triangle recurrence. It checks the beta cancellation at every odd
\(R\) from three to 41. Finally it extracts the weight-eight and
weight-seven pieces in every \(V7_3\) scalar row at levels three and
four. After one derivative on the highest terms, the ordinary weight-seven
double simple coefficients and the exceptional simple diagonal coefficients
must vanish separately. These tests use no tabulated target values.
Reproduce the [receipt](higher.json) in this directory with

~~~sh
python -B check_higher.py | diff - higher.json
~~~
