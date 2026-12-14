# Arbitrary spoke currents on the abelian cycle

Consider the [three-dimensional tadpole](../tadpole.md) of even order
$n=2h\ge2$, with unit source at the unspoked vertex and opposite source
at the root. Use the positive current into the root on every spoke.
Write $p(d_1,\ldots,d_n)$ for the integral of the product of these
currents to nonnegative integer powers $d_i$, divided by the bare value
$\pi^h T_n$.

**Theorem.** Every $p(d_1,\ldots,d_n)$ is rational. A finite formula
uses $2^d$ walks of length $d=\sum_i d_i$ and rational partial
fractions. In each walk separately there can be multiple poles.
After matching the starting harmonic degrees of the walks, every
multiple pole cancels. With source $\lambda$ the original integral is
$$
 \pi^h\lambda^{n+d}\,
 \frac{2^{n-1}n\binom nh}{(n-1)(2n)!}\ p(d_1,\ldots,d_n).
$$
For instance the means with precisely one mark on **every** spoke are
$$
 p(1,1,1,1)=\frac{83}{51480},\qquad
 p(1,1,1,1,1,1)=\frac{961}{194699232},\qquad
 p(1,1,1,1,1,1,1,1)=\frac{464693}{60588903312000}.
$$
This covers the root derivatives of the direct cycle operator. Together
with the path calculation it gives [all abelian input jets](#6-the-abelian-operator).
The proof uses only marked spokes and makes no claim about insertions
on the internal links.

## 1. Inserting the powers in the position integral

Use the [grounded chain representation](../tadpole.md#2-a-chain-of-ordinary-newton-kernels)
in dimension $n+3$. Both endpoints are a fixed unit vector $e$.
Write $x_1,\ldots,x_n$ for the integrated vertices and $x_0=x_{n+1}=e$.
Let $v=e+\mathrm i f$ for a real unit vector $f$ perpendicular to $e$,
with the bilinear extension of the dot product. Thus $v\cdot e=1$,
$v\cdot v=0$. Put $\mu=(n+1)/2$ and $(u)_k=\prod_{j=0}^{k-1}(u+j)$.
If $I(d_1,\ldots,d_n)$ is the position integral
$$
 \int\prod_{i=1}^n
    \frac{d^{n+3}x_i}{\pi^{(n+3)/2}|x_i|^3}
    \left(\frac{v\cdot x_i}{|x_i|^2}\right)^{d_i}
   \prod_{i=1}^{n+1}|x_i-x_{i-1}|^{-2\mu}
$$
with all **angles integrated first**, then
$$
 p(d_1,\ldots,d_n)
    =\frac{\prod_i(3/2)_{d_i}}{(n+1/2)_d}
       \frac{I(d_1,\ldots,d_n)}{I(0,\ldots,0)}.                  \tag{1}
$$

Indeed let $b_i$ be the conductance on spoke $i$, $q$ the effective
conductance and $u_i$ the potential with unit voltage on the endpoint.
The unit-source current is $b_i u_i/q$. In the Gaussian integral at
fixed conductances the mean of $v\cdot x_i$ is $u_i$ and all mutual
bilinear covariances vanish by $v\cdot v=0$. The powers of $u_i$
thus require only the corresponding powers of $v\cdot x_i$.
The extra $q^{-d}$ shifts the scale gamma argument by $d$.
The powers of $b_i$ shift the spoke gamma arguments by $d_i$.

For the integration order, the Gaussian integral at fixed conductances
is absolutely convergent, so integrate the angles first. At fixed
positive radii the result of angular integration is nonnegative.
To see this, expand the cross exponentials in powers of successive
scalar products, an absolutely convergent expansion on the spheres.
The angular tensor of even order is a positive multiple of the sum of
all pairwise metric contractions, as follows by separating a standard
Gaussian vector into its radius and uniform direction. The odd tensors
vanish. Every complete contraction has nonnegative value since closed
index loops give $n+3$ and the remaining factors are dot products of
$v,e$. This allows the conductance integrations before the radial
integrations by Tonelli. At fixed radii with no adjacent equality the
link distances are bounded below, so one can also interchange the
conductance integrals with the angles there. This proves (1), avoiding
any absolute-integrability assumption on the pointwise marked position
integrand. Finiteness follows from the original positive current
integral and $0< b_i u_i/q \le 1$.

## 2. Angular transitions

Write $z_i=\log|x_i|$, $\omega_i=x_i/|x_i|$. By the
[bare harmonic expansion](../tadpole.md#3-harmonic-sum), link $i$
from $x_i$ to $x_{i+1}$, $i=0,\ldots,n$, has multiplier on spherical
harmonic degree $k_i$
$$
 \frac{\mu}{\mu+k_i}
 \exp\big(-\mu(z_i+z_{i+1})-(\mu+k_i)|z_i-z_{i+1}|\big).
$$
The initial angular kernel for degree $k_0$ at the point $e$ is
$(\mu+k_0)C_{k_0}^{\mu}(\omega\cdot e)/\mu$, using probability
measure on the sphere. For a homogeneous harmonic $H_l$ of degree
$l$ put $D=v\cdot\nabla$ and
$$
 R_l H_l=(v\cdot x)H_l-\frac{x^2 D H_l}{2(\mu+l)},
 \qquad L_l H_l=\frac{D H_l}{2(\mu+l)} .
$$
The Laplacian checks that these are harmonic polynomials of degrees
$l+1,l-1$ respectively, with $L_0=0$. On the sphere their sum is
multiplication by $v\cdot\omega$.

Take a word of $d$ steps, each marked factor acting by $R$ for
$+1$ or by $L$ for $-1$, in order of the vertices. Let $a$ count
down steps and $b=d-a$ up steps. Let $s_j$ be the sum of the first
$j$ steps, with $s_0=0$, and let $D_i=\sum_{j=1}^i d_j$.
Then $k_i=k_0+s_{D_i}$. An initial degree $k_0<a$ gives zero.
In fact
$$
 D R_l=\frac{\mu+l-1}{\mu+l}R_{l-1}D
$$
on harmonics, by nullity of $v$. Move the lowering derivatives to
act first. If more than $k_0$ are required, one derivative reaches
a constant. Otherwise put $k_0=m+a$, $m\ge0$.
The link degrees are automatically nonnegative.

Here is the precise angular coefficient. The radial Fourier integral
below supplies a numerator $\prod_{i=0}^n 2(\mu+k_i)$.
Combine it with all the angular multipliers and the evaluation at the
two endpoints. The result, after removing $2^{n+1}\mu^n$, is
$$
 (\mu)_a(\mu)_b\,\frac{(m+1)_{n+d}}{(n+d)!}
 \frac{t}{\prod_{j=0}^{d-1}(t+s_j)}, \qquad t=m+\mu+a .          \tag{2}
$$
In particular the expression is positive. With $d=0$ the last
factor is $t$.

To verify (2), let $H_l$ now denote the solid zonal harmonic whose
generating function is $(1-2u e\cdot x+u^2 x^2)^{-\mu}$. Denote by
$R^b$ the successive raising operations in the current degrees.
Evaluation at $x=e$ gives
$$
 (R^b D^a H_{m+a})(e)=
 2^a(\mu)_a(\mu)_b\,\frac{(2\mu+a+b)_m}{m!(\mu+m)_b}.          \tag{3}
$$
For $b=0$ differentiate the generating function, obtaining
$2^a(\mu)_a u^a(1-u)^{-2\mu-a}$. For $m=0$ each raising acts
on a multiple of a power of $v\cdot x$, killed by $D$.
For positive $b,m$ denote the right side of (3) by $T(m,a,b)$.
Direct cancellation gives
$$
 T(m,a,b)=T(m,a,b-1)-
 \frac{\mu+m-1}{2(\mu+m+b-1)(\mu+m+b-2)}T(m-1,a+1,b-1).
$$
This is exactly the recursion for the left side by the commutation
rule, proving (3).

For a down step taken at degree $l$ the prefactor from $L_l$ is
$1/(2(\mu+l))$. Commuting its $D$ leftwards through all $p$ preceding
raises contributes $(\mu+l-p-1)/(\mu+l-1)$. Equivalently the total
coefficient multiplying $R^bD^a$ is
$$
 \frac{(\mu+m)_b}{2^a\prod_{j=0}^{d-1}(t+s_j)} .
$$
Indeed with all downs first the two expressions are equal. Exchanging
a consecutive down-up for up-down at starting degree $l$ multiplies
both by $(\mu+l-1)/(\mu+l+1)$. Inserting (3), the initial zonal
factor $t/\mu$ and the link multipliers gives (2). On unequal
neighboring radii the angular series can be integrated termwise by
absolute convergence. All the surviving path coefficients are positive,
so the resulting radial integrations and sums may be exchanged.

## 3. Rational functions from the radial integrals

Write $a_i,b_i$ for the numbers of down and up steps among the first
$D_i$ marks. Here $b_i$ is a count, independent of the earlier
conductance notation. Let
$$
 w_i=i+D_i,\qquad
 A_i=i+2b_i,\qquad B_i=n-i+2(a-a_i).
$$
After removal of common constants the radial integral has exponent
$$
 -\sum_{i=1}^n (1+d_i)z_i
 -\sum_{i=0}^n(t+s_{D_i})|z_{i+1}-z_i|.
$$
On the increments $z_{i+1}-z_i$ with sum zero the linear coefficients
can be taken as $w_i-h-a$. Both decay inequalities are strict, since
$t+s_{D_i}\pm(w_i-h-a)$ equal $m+1/2+A_i$ and $m+1/2+B_i$ respectively.
Bilateral convolution gives the Fourier numerator already used in
(2). The remaining integral is
$$
 R(m)=\int_{\mathbb R}
 \prod_{i=0}^n
 \frac{1}{(m+1/2+A_i+\mathrm i\xi)(m+1/2+B_i-\mathrm i\xi)}
 \frac{d\xi}{2\pi}.
$$
The $A_i$ increase strictly and the $B_i$ decrease strictly.
Partial fractions give the rational function
$$
 R(m)=
 \sum_{i,j=0}^n
 \frac{1}{2m+1+A_i+B_j}
 \frac{1}{\prod_{p\ne i}(A_p-A_i)\prod_{q\ne j}(B_q-B_j)} .      \tag{4}
$$
For instance each pair of linear denominators integrates to the
reciprocal of the sum of their two shifts, by convolution on a
half-line. Write $f(m)$ for (2) times (4) for the chosen word.
All integer poles in (4) cancel with $(m+1)_{n+d}$ because
$0\le A_i+B_j\le2(n+d)$. The only possible poles left are
at $m=-1/2-j$, $0\le j\le n+d$. At infinity $f(m)$ has degree
at most $-n$. In fact for real $m\ge1$ the absolute Fourier integral
is at most $\int_{\mathbb R}(m^2+\xi^2)^{-n-1}d\xi/(2\pi)$,
of degree $-2n-1$ in $m$, and (2) has degree $n+1$.
Thus the sum over $m\ge0$ converges absolutely.

## 4. Cancellation at a fixed starting degree

We claim that the rational function
$$
                      \sum_{\rm words} f(t-\mu-a)               \tag{5}
$$
has only **simple** poles. Matching the variable $t$ in this assertion
is essential. The starting index $m$ in the actual series is different
for different words.

The possible poles of (5) are integers $t=k$. The radial part for
each word already has at most simple poles. For $d>0$ the factor $t$
in (2) cancels the denominator at $j=0$. Let
$$
 J=\{j:1\le j<d,\ k+s_j=0\},\qquad q=|J|.
$$
It suffices to treat $q>0$. Write $t=k+\delta$.
At each step index in $J$ make a cut. In each of the $q$ consecutive
blocks **after the first cut**, ending at the next cut or at $d$,
one may independently reverse every step sign. The portion before
the first cut stays fixed. These operations preserve $J$ and give
orbits of size $2^q$. Between the two ends of a reversed block
the heights $k+s_j$ change sign. In the last block this applies
also at $j=d$.

Remove the common $\delta^{-q}$ from (2). The remaining angular
coefficient factors into a fixed part and independent block factors,
analytic at $\delta=0$. For each block the two factors given by its
two signs are **opposite at zero**:

* Between two cuts the length is even. The nonzero internal heights
  are odd in number and $a,b$ do not change.
* In the last block of length $L$ the $L-1$ internal heights give
  $(-1)^{L-1}$. The new down count is $a'=d+k-a$, with $a'-a$
  of parity $L$. Since a cut is reached, $0\le a-k\le d$.
  The remaining numerator evaluated at $t=k$ is, up to a common
  positive constant,
  $$
  (-1)^{h+a-k}(\mu)_a(\mu)_{d-a}(\mu)_{a-k}(\mu)_{d-a+k}.
  $$
  This follows by splitting $(k-\mu-a+1)_{n+d}$ at zero. Its
  absolute value is unchanged under $a\mapsto a'$ and the sign gives
  the additional $(-1)^L$.

To include possible radial resonances use the following residue
description of (4). For the rational function of $z$
$$
 G(z,\delta)=
 \prod_{i=0}^n
 \frac1{(k+s_{D_i}+\delta)^2-(z+w_i)^2}
$$
take the sum of residues at the designated poles
$z=-w_i-(k+s_{D_i}+\delta)$. This is (4), since at large starting
degree these are the left poles of the Fourier contour
$\operatorname{Re} z=-h-a$, oriented upwards. The equality extends
as rational functions. At $\delta=0$ only a pair of opposite types
can collide at a point, with linear separation. Indeed for $i<j$,
$$
 w_j-w_i=j-i+D_j-D_i>|s_{D_j}-s_{D_i}|.
$$
Moreover poles from distinct blocks cannot collide there. If a cut
lies weakly between $D_i$ and $D_j$, then
$|k+s_{D_i}|+|k+s_{D_j}|\le D_j-D_i$. This also separates each
index at a cut from all other indices. These inequalities hold
for every choice of the block signs.

Group the designated residues by the block containing the mark
index $D_i$, treating indices on cuts and those in the fixed portion
as unflipped. For a given group, all factors from the other blocks
are regular in its pole neighborhoods. Summing over both choices
in each such flippable block gives one analytic factor divisible
by $\delta$. In fact at $\delta=0$ its factors of $G$ are unchanged
because the heights are squared, while its angular factor changes
sign. The choices separate multiplicatively. For a fixed group this
gives $\delta^q$ before taking residues, and each residue can cost
at most one inverse power from a collision.

For a group in a flippable block this argument first gives
$\delta^{q-1}$. The remaining sum over its own two choices costs
**no** inverse power. To see this, the reversal in this block
replaces $\delta$ by $-\delta$ in its own factors of $G$ and exchanges
the two pole designations. For a colliding pair the two residues
have opposite coefficients of $\delta^{-1}$, since their sum is
the contour integral on a fixed small circle and is regular. The
exchange and the change $\delta\mapsto-\delta$ therefore give the
*same* coefficient of $\delta^{-1}$ on the designated pole. All
other analytic factors are shared, after extracting the stated
powers of $\delta$. The two angular coefficients are opposite,
so that singular coefficient cancels. A pole without collision is
already regular as a residue.

The combined numerator of the orbit thus vanishes to order at least
$q-1$ after the common angular poles have been removed. Restoring
$\delta^{-q}$ proves the claim. In particular the argument includes
a return to height zero at the last step and several marks on a
single vertex.

## 5. Finite evaluation

Expand each word at its possible poles:
$$
 f(m)=\sum_{i=0}^{n+d}\sum_{k\ge1}
             \frac{c_{i,k}}{(m+i+1/2)^k}.
$$
The coefficients require only finite Taylor divisions over the
rationals. Form the shifted totals $C_{j,k}=\sum_{\rm words}c_{j+a,k}$
with missing indices interpreted as zero. Section 4 gives
$C_{j,k}=0$ for $k>1$, and the degree bound gives $\sum_j C_{j,1}=0$.
Write $H_k(i)=\sum_{r=0}^{i-1}(1/2+r)^{-k}$, with $H_k(0)=0$.
The sum over all words and all $m\ge0$ is the rational number
$$
 S(d_1,\ldots,d_n)=
  -\sum_j C_{j,1} H_1(j+d)
  +\sum_{\rm words}\sum_{i,k} c_{i,k}\big(H_k(i+b)-H_k(i)\big).
$$
Indeed use the common tail $m+a\ge d$ for (5) and restore the first
$b=d-a$ terms of each series separately. The constant divergent
harmonic sum on the tail cancels because the sum of the residues is
zero. Equivalently, this follows by truncating the common tail and
taking its upper limit to infinity. Formula (1) becomes
$$
 \boxed{\displaystyle
 p(d_1,\ldots,d_n)=
 \frac{\prod_i(3/2)_{d_i}}{(n+1/2)_d}
 \frac{S(d_1,\ldots,d_n)}{S(0,\ldots,0)}}.                      \tag{6}
$$
All discarded factors are common to both integrals. The last
denominator is positive by the bare integral.

## 6. The abelian operator

At zero level and superpotential the abelian vertices $q_i\psi_i c\phi_i$
have no derivatives. The [two possible internal shapes](../../../../notes/reviews/2026-12-13-d4fan.md#admissible-graphs-and-inputs)
are a path with all spokes or a cycle with one missing spoke.
Every contracted derivative thus acts at a root spoke. Use the
[ordered Wick signs](../../3dN2-supercharge/REPORT.md#2-graph-rule-and-colourwick-weights)
in canonical edge order, sum every labelled attachment to root
positions and both matter directions, and divide by the reflection
order two. For the cycle the marked kernel is exactly (6) times
the bare scalar and source power in the theorem. For a fan use
the [endpoint density](../../../../notes/reviews/2026-12-13-d4fan.md#direct-endpoint-integral)
with the two surviving letters carrying the endpoint momenta.
For clarity, if the endpoint sources are $a,b$, the last path current
and the earlier currents are
$$
 x_n=u_1\cdots u_n a-v_n b,\qquad
 x_i=u_1\cdots u_i v_i a+(1-v_i)x_{i+1}\quad (1\le i<n).
$$
These follow by reducing the prefix to a shunt with passed source
$u_1\cdots u_i a$. The spoke currents are
$a-x_1,x_1-x_2,\ldots,x_{n-1}-x_n,x_n+b$.
Multiply the prescribed powers, expand, integrate each variable
using the normalized beta and final Dirichlet moments, then
multiply by $2^n(ab)^h/((n+1)(n!)^2)$ in rational units.
Replace surviving momenta by ordinary derivatives. This gives
every direct coefficient at every even order for finite jets. Odd
orders vanish and the [multiplier](../fan_sign.md) restores the
physical normalization. This statement concerns the direct operator,
prior to computing images on cohomology.

## Reproduction

The [exact calculation](moments.py) checks the cancellation of
all shifted higher poles individually before taking the harmonic
sum. The [receipt](moments.json) gives exhaustive counts through
the displayed powers for six cycle orders, with reflection, unit
total current and the [first moments](../tadpole_first.md).
It also compares 45 two-loop means against the independent
divider formula and all 15 archived four-loop spoke means.
The function `normalized(ds)` accepts a tuple of powers in vertex order.

~~~sh
python3 -B moments.py | cmp - moments.json
~~~
