# Hermite splitting and the first conifold coefficients

**[P+C]** Each coefficient of [the product bound](mobile.md)
with $\min(r,n)\le2$ is attained at all $k,h>0$. For instance
the generic number of regular $U(2)_{k+h}\times U(2)_{-k}$
Bethe vacua is

$$
 \boxed{\displaystyle
 \binom{k+h}2\binom{k}2+k(k+2h)+(k+h)|k-h|
 +2hk(k+h)+2h^2+5h.}
 \tag{1}
$$

This includes repeated occupation of a mobile interval.
Assigning exterior powers to all such excitations would
miss $2h$ vacua.

## A stack of identical intervals

Use the orbit and displacement of [the bound](mobile.md).
In the original rows take $d$ copies of a single interval
of $2\ell$ consecutive sites, the first of parity even
for the $f$ family and odd for $g$. Let $\sigma$ be $1$
in the first case and $-1$ in the second. For now require
any other occupied interval to be disjoint and nonadjacent
to it. The leftmost value of each copy is displaced by
$\exp(\delta z_i)$, $\delta^2=\epsilon$. Inside that copy
let each next value divided by the preceding one be
$p\exp(\epsilon w)$, with one variable $w$ per edge.

In each proper prefix equation of a single copy the
internal edge factors cancel up to the last edge.
That edge gives $(w-1)/w$ or its inverse, according to
the parity of the left site. The classical factors of an
odd prefix cannot multiply to one by independence of the
two topological fugacities. For an even prefix of $j<\ell$
pairs the product, up to a root of unity, is
$p^{-hj(\ell-j)}$ since the mean first-node site of the
prefix lies $\ell-j$ steps to the left of the full mean.
Thus all $w$ have finite limits different from $0,1$.

For distinct $z_i$ all interactions between copies tend to
one. The leading term beyond one in the product of the
equations in copy $i$ is of order $\delta$. For a link
with left site $s$, the first-node matter ratio for the
two displaced neighbours has leading form
$1-\delta^2/(\delta(z_{\rm right}-z_{\rm left}))$
through order $\delta$, in either orientation of the
first node. In the product for copy $i$, the two assignments
of the link to copies $i,j$ therefore give together
$2(-1)^s\delta/(z_i-z_j)$. Summing over the $2\ell-1$
links leaves $2\sigma\delta/(z_i-z_j)$.
Nonadjacent interactions first enter at order $\delta^2$.
The full products minus one, divided by $\delta$, give
the limiting equations

$$
 h\ell z_i + 2\sigma
 \sum_{\substack{1\le j\le d,\ j\ne i\\\mathrm{copies}}}
 \frac1{z_i-z_j}=0 .
 \tag{2}
$$

For $H(z)=\prod_i(z-z_i)$ this is the equation

$$
 H''+\sigma h\ell(zH'-dH)=0
$$

at each root, hence identically since the left side
has degree below $d$. Its unique monic solution has simple
roots. The Jacobian in (2) is invertible. In monic
coefficients the linearization on polynomials of degree
below $d$ is triangular with diagonal
$\sigma h\ell(j-d)$, $0\le j<d$. The change to root
coordinates and evaluation at distinct roots are invertible,
and $H'(z_i)\ne0$.

Thus the proper prefixes and scaled full products have
invertible limiting Jacobian. The implicit function theorem
lifts the stack uniquely up to permutations. At $d=2$ the
polynomial is $z^2+\sigma/(h\ell)$. In particular the
repeated roots separate at order $\sqrt\epsilon$.

## When this construction suffices

Odd intervals are always in different orbits from the
mobile ones. Among intervals of a single mobile direction,
two lengths on one orbit have the same midpoint in the
first-node sites by (3) of [the bound](mobile.md). Hence
they have the same parity, and the smallest different
lengths cost $1+3=4$ pairs. Identical intervals are handled
by (2).

For opposite directions, let $C_f,C_g$ be the mean first-node
site of each interval in one orbit. The centre equations give

$$
 C_f-C_g=2k/h.
$$

The leftmost site of the $f$ interval is $C_f-\ell_f+1$,
and the rightmost site of the $g$ interval is
$C_g+\ell_g-1$. For two pairs in total the lengths are both
one, so $2k/h$ must be a positive even integer for the
orbits to agree. The gap is at least two. Thus the construction
exhausts the bound through two mobile pairs. It also proves
equality through three pairs unless $h=2k$. The
[intersection calculation](intersection.md) treats that case.

For (1) there are three possibilities using only odd intervals.
They give the first three terms. A single mobile pair and
two singletons give $2h(k+h)k$. Two pairs give

$$
 \binom{2h+1}{2}+4h=2h^2+5h
$$

from two length-one occupations with repetition or one
length-two interval.

## Direct check without deformation

Take $P=1$, $p=5,q=7$, $\xi_1=3^{-(k+h)}$,
$\xi_2=11^k$, over the field with $1000003$ elements.
For coprime $k,h$ the product of all four equations
parametrizes the two determinants by a single $t$.
In the [replay](mobile.py) the root polynomials are

$$
 Q_0(x)=x^2-u x+3^2t^k,\qquad
 Q_1(x)=x^2-v x+11^2t^{k+h}.
$$

Take the two linear remainders on division by $Q_0,Q_1$
respectively of

$$
 \begin{aligned}
 &\xi_1 x^{k+h}Q_1(qx)Q_1(x/q)-Q_1(px)Q_1(x/p),\\
 &\xi_2 Q_0(px)Q_0(x/p)-x^k Q_0(qx)Q_0(x/q).
 \end{aligned}
$$

The first two coefficients are quadratic in $v$. Eliminate
$v$, then $u$, by resultants. Take common simple factors
in $t$ and reconstruct over each residue field. The check
retains a point only after all four remainders vanish, both
discriminants and all four shifted resultants are nonzero,
and the four-by-three Jacobian has rank three. The eliminated
determinant equation has nonzero derivative and the colour
polynomials have simple roots, so this gives full rank in
the original equations as well. Each irreducible factor of
degree $j$ contributes $j$ distinct geometric points.

Run `python subject/physics/abjm/mobile.py` with python-flint.
For all 17 coprime positive pairs with $k+h\le7$ the
[3,330 recovered points](mobile.log) give the full predicted
numbers. This is a lower count by construction. The independent
upper bound uses the characteristic-zero equations.

## String comparison

In the notation of [Szendrői, Theorem 3.4.1](https://arxiv.org/abs/0705.3419)
take $q_0=X,q_1=-Y$. Write $k=hL+f$, $0\le f<h$.
For each integer $a\ge0$ the unsigned pyramid partition
function $Z_A^{(1+a)}(X,-Y)$ has exponents $a+j+1$
and $\max(j-a,0)$ for the two odd families, and MacMahon
power two. Multiply it by

$$
 \prod_{0\le j<a}(1+X^jY^{j+1})^{a-j}.
$$

This is exactly the finite-chamber factor of
[Chuang and Jafferis (3.6)](https://arxiv.org/abs/0810.5072)
with $n=a+1$, $u=-XY$, $v=-X^aY^{a+1}$.
Indeed the term with exponent $a-j$ is
$1-(-u)^{-(a-j)}v=1+X^jY^{j+1}$. In the infinite chamber
(3.2)–(3.4) the sign of $u$ is reversed. These substitutions
state the sign conversion explicitly.

Take $h-f$ copies of the resulting pair of chamber products
at $a=L$ and $f$ copies at $a=L+1$. This gives precisely
[the product bound](mobile.md) since

$$
 (h-f)|j-L|+f|j-L-1|=|hj-k|
$$

at every integer $j$. The finite chamber is necessary already
at $X=0$. This compares generating functions, without
identifying the corresponding Hilbert spaces.
