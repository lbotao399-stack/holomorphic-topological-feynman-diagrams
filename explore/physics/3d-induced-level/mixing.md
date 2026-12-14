# Two probability laws for the abelian cycle

Take the positive unit-source measure of the [cycle integral](tadpole.md)
at even order $n\ge2$, normalized to mass one. Write $J_i$ for the
$n$ emitted spoke currents and $J_*$ for the current on the first path
edge, oriented as in the [heat calculation](coulomb.md). All belong to
$[0,1]$ and the spoke currents sum to one.

## Labelled attachments at the operator

**Theorem.** Independently permute the spokes uniformly. The resulting
vector has exactly the distribution
$$
       X P+(1-X)Q,
\quad X\ \text{beta}(n/2,(n+1)/2),\quad
 P\ \text{Dirichlet}(1/2,\ldots,1/2),\quad Q\ \text{Dirichlet}(1,\ldots,1)
$$
where the two simplex vectors and the scalar are mutually independent.
A Dirichlet vector with parameters $\alpha_i$ here means independent
gamma variables with these shapes and unit rate, divided by their sum.
The sum is independent of the vector, by the change to total mass
and proportions. A two-coordinate vector gives the beta law in its
first coordinate.

To prove the formula set $p=n+1/2$. Introduce an independent
unit-rate gamma scale of shape $p$. By (1) and (2) of the heat
calculation at $a=0$, the scaled **ordered** currents have the same
law as
$$
  G_i(1-4Y\tau_i(1-\tau_i)),\qquad 1\le i\le n.
$$
Here the $G_i$ are independent unit-rate gamma variables of shape
$3/2$, the $\tau_i$ are the ordered independent uniforms and $Y$
is beta with shapes $((n-1)/2,(n+1)/2)$. All three inputs are
independent. Indeed the rising factorial $(p)_{\sum d_i}$ supplied by
the scale cancels the denominator in the moment formula. Both sides
have finite exponential moments near the origin by comparison with
the gamma scale or the sum of the $G_i$, so the moments suffice.

After permutation the times become independent uniforms. Conditional
on $Y$ the Laplace transform of each entry at $z\ge0$ is
$$
  \int_0^1\frac{dt}{(1+z(1-4Yt(1-t)))^{3/2}}
  =\frac{1}{\sqrt{1+z}\,(1+z(1-Y))}.
$$
For the equality set $x=2t-1$ and integrate the derivative of
$x/\sqrt{1+z(1-Y)+zYx^2}$. Hence each entry is a gamma variable
of shape $1/2$ plus $1-Y$ times an exponential, with independent
unit-rate draws at all indices. The two vectors before multiplication
by $1-Y$ have totals of shapes $n/2,n$ independent of $P,Q$.
Multiplying the latter total by $1-Y$ gives shape $(n+1)/2$ by
the two-coordinate gamma change of variables. Normalizing their
sum proves the theorem.

**Operator consequence.** For ordinary derivative orders $d_i\ge0$
write $D=\sum_i d_i$. Multiply the following univariate polynomials,
where $(s)_j$ is the rising factorial with $(s)_0=1$,
$$
 \sum_{k=0}^{D} b_k z^k =
 \prod_{i=1}^n\sum_{j=0}^{d_i}
   \binom{d_i}{j}(1/2)_{d_i-j}\,j!\,z^j.
$$
For the direct cycle part in rational units of the abelian theory
at zero level and superpotential, with chiral charges $q_f$,
$$
 \boxed{\displaystyle
 \widehat Q_n^{\rm cycle}\left(\prod_i\partial^{d_i}B\right)=
 \frac{n!\,T_n\sum_f q_f^{n+1}}{(p)_D}
 \left(\sum_{k=0}^D b_k\frac{((n+1)/2)_k}{(n)_k}\right)
 \partial^{n+D}c .}
$$
Indeed the scaled entries before normalization give the displayed
polynomial at $1-Y$ by conditional independence. Taking its beta mean
and dividing by the gamma moment proves the coefficient. Both matter
directions have positive [Wick sign](tadpole.md#4-exact-direct-image-on-ghost-words)
and cancel the reflection divisor. All $n!$ attachments count, including
repeated derivative orders. The [bare factor](tadpole.md) is
$T_n=2^{n-1}n\binom n{n/2}/((n-1)(2n)!)$. Thus a physical coefficient
takes $O(n+D^2)$ arithmetic operations for fixed charges using successive
ratios for each polynomial and skipping zero degrees. This bound counts
field operations. For example at charges $(1,2)$ the cycle on
$B(\partial B)(\partial^2 B)(\partial^3 B)$ emits
$145\,\partial^{10}c/529074$. The fan requires $n+1$ root
letters, so it vanishes on this word.

## The first path edge with arbitrary ordered spoke insertions

**Theorem.** Weight the original measure by $\prod J_i^{d_i}$ in
the prescribed order and normalize it. Take the coefficients $c_k$
of (1) of the heat calculation. Draw $k$ with probabilities
$c_k/\sum_j c_j$. Conditional on $k$, take a Dirichlet triple
$(A,B,C)$ with parameters
$$
               ((n+k)/2,1/2,(n+2D-k)/2)
$$
and an independent uniform $U$ on the unit interval. Then the first
current $J_*$ has the law of $A+UB$. The letter $B$ denotes the
middle coordinate only in this statement and its proof.

First, every $c_k$ is positive. Expand the quadratic powers before
integrating over the times. Each power of $1-2Y$ has positive mean,
including odd powers since its density is a positive constant times
$(1+x)(1-x^2)^{(n-3)/2}$ on $(-1,1)$. Every degree from zero to
$2D$ occurs with positive remaining factors. Now put $r=(1+z)^{-1/2}$
for $z\ge0$. The Dirichlet parameters add up to $p+D$. Multiplying
$A+UB$ by an independent gamma variable of that shape and unit rate,
then taking its Laplace transform, gives
$$
 \mathbb E(1+z(A+UB))^{-p-D}
 =r^{n+k}\int_0^1(1+zu)^{-1/2}du
 =\frac{2r^{n+1+k}}{1+r}.
$$
Averaging over $k$ gives (6) of the heat calculation at $s=z/2$
divided by its value at zero. Expanding at zero identifies all moments
of two compactly supported measures, proving equality. For the bare
cycle this requires a single triple at $k=0$.

## Exact tests

The [calculation](mixing.py) compares all 75 derivative partitions
obtained from 696 ordered spoke moments, and verifies 3,682 mixed
moments by independent direct expansion of the Dirichlet triple and
uniform powers. The [results](mixing.json) include tests of the
sum of all derivative insertions through order 120 and the zero charge
sum at $(1,-1)$.

~~~sh
python3 -B mixing.py | cmp - mixing.json
~~~

The [independent integer calculation](../../../notes/reviews/2026-12-13-mixing.md)
gives a uniform denominator for ordered insertions and a second
derivation by splitting the gamma variables.
