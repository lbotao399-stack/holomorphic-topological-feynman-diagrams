# Angular walk audit and the marked first-edge distribution

I checked the [angular evaluation](../../explore/physics/3d-induced-level/tadpole-moments/README.md)
of all spoke powers, including the multiple-pole cancellation.
Here are my checks and a consequence of the independent
[Coulomb formula](../../explore/physics/3d-induced-level/coulomb.md).

## Normalization and residues

Angular differentiation uses a null direction $v$ with $v\cdot e=1$.
Thus in the notation of the angular evaluation
$D R_l=(\mu+l-1)R_{l-1}D/(\mu+l)$, including on constants.
Taking $a$ such derivatives on the solid zonal generating function
at $e$ gives $2^a(\mu)_a u^a(1-u)^{-2\mu-a}$.
The single lowering denominator and the ratio of coefficients for
exchanging successive steps then give the product of inverse heights
in (2). The numerator from radial convolution cancels all the other
harmonic multipliers except the first factor $t$. In particular
there is just one such factor even if several marked vertices are
separated by unmarked vertices.

The radial power at vertex $i$ is $n+3-3-d_i-2\mu=-1-d_i$ on
logarithmic measure. Shifting all linear increment coefficients by
the same number costs zero because their sum of increments vanishes.
Taking that number to be $-n/2-a$ gives the two families of pole
offsets $i+2b_i,n-i+2(a-a_i)$. These offsets are strictly monotone in
opposite directions. Partial fraction expansion of the two families
separately gives (4), with positive sign on the integral of a single
oppositely oriented pair. The bound at large starting degree is
$m^{-n}$ up to a fixed factor by scaling the Fourier variable by $m$.

I checked carefully the block argument at a possible pole $t=k$.
Interior cuts are exactly visits to height zero, counted by individual
steps, including steps at the same vertex. After removing one common
inverse power of $t-k$ at each cut, all angular factors split across
blocks. Indeed only the last block can change the total number of
decreases. Reversing it changes $a$ to $d+k-a$. The negative factors
in the numerator $(k-\mu-a+1)_{n+d}$ number $n/2+a-k$,
giving the extra parity of the length of the last block. Including
the nonzero interior heights gives sign minus for each block flip.
There are no collisions between distinct blocks, since a zero
between two mark indices bounds the sum of their absolute heights
by the difference of their indices, whereas the difference of the
radial shifts is strictly larger.

For a fixed residue group the other flippable blocks therefore
supply independent zeros. A pair of poles coalescing inside the group
has at most a simple singularity in its residue. Under reversal its
two pole designations interchange and the local parameter changes
sign. The residues at the two poles had opposite singular parts,
so the designated singular part is unchanged. This cancels against
the opposite angular sign. A radial pole at a cut itself is in the
fixed group and all the block zeros remain available. This proves
that only simple poles survive. Taking the common tail $m+a\ge d$
then adds exactly the $b=d-a$ omitted terms in each walk, giving
the finite summation of Section 5. The elementary fan recursion in
Section 6 agrees with the [prefix divider](2026-12-13-d4fan.md).

## A positive law including the first path edge

Use the positive bare measure normalized to one. Set $D=\sum_i d_i$
for nonnegative integer spoke powers. Tilt this probability by the
spoke monomial $\prod_i J_i^{d_i}$ and divide by its expectation.
Under this new measure the current $J_*$ from $0$ to $1$ has the
following exact distribution.

* Draw $k$ from $0,\ldots,2D$ with probabilities $c_k/\sum_j c_j$,
  using the coefficients in (1) of the Coulomb formula.
* Given $k$, draw a Dirichlet triple $(W,H,1-W-H)$ with parameters
  $((n+k-1)/2,3/2,(n+2D-k-1)/2)$. This means a density proportional
  to the product of the three entries raised to their respective
  parameters minus one on $0<W,H$, $W+H<1$.
* Independently draw $U$ uniformly on $(0,1)$. Return $W+UH$.

All three parameters are positive even at $n=2$. Every $c_k$ is
strictly positive. Expand each quadratic in (1) by its three
displayed terms. At fixed ordered times all the scalar factors are
strictly positive and the averaged powers of $1-2Y$ are positive
at every order, including odd orders. Every exponent $0$ through
$2D$ occurs.

To verify the law, write $\alpha=(n+k-1)/2$ and $p=n+1/2$.
Dividing the Dirichlet density by $H$ and renormalizing decreases
the middle parameter to $1/2$. Equivalently the stated law is this
modified law biased by $H$, whose modified mean is $1/(2(p+D-1))$.
Under the modified law $W$ and $W+H$ have beta marginals with
first parameter $\alpha$ and $\alpha+1/2$, respectively, both of
total parameter $p+D-1$. Integration of $U$ cancels the bias by
$H$. For the rising factorial $(x)_j=\prod_{i=0}^{j-1}(x+i)$ the
result at fixed $k$ is
$$
 \mathbb E[(W+UH)^a\mid k]
 =\frac{2\big[(\alpha+1/2)_{a+1}-(\alpha)_{a+1}\big]}
          {(a+1)(p+D)_a}.
$$
Averaging over $k$ gives precisely (2) of the Coulomb formula
divided by its $a=0$ specialization. Since both laws are supported
on $[0,1]$, agreement on all polynomials determines them by uniform
polynomial approximation. In particular the unmarked law has the
symmetric outer parameters $(n-1)/2$.

The spokes alone have another direct representation. Draw ordered
uniform times and $Y$ as in the Coulomb formula. Independently draw
$n$ independent gamma variables $G_i$ of shape $3/2$ and unit scale.
Form $T_i=G_i(1-4Y\tau_i(1-\tau_i))$. Then
$$
 (J_1,\ldots,J_n)\quad\text{has the law of}\quad
 (T_1,\ldots,T_n)/\sum_i T_i .
$$
Indeed take an independent gamma variable of shape $p$ and unit scale
times the vector of actual currents. Its joint moments are exactly
those of the $T_i$ by (1) and (2) with $a=0$. Both random vectors
have exponential moments near zero since $0\le T_i\le G_i$ and the
actual currents sum to one. Thus the distributions agree, proving
also that $\sum_i T_i$ has shape $p$ and is independent of these
normalized ratios. The two constructions describe their stated
marginals and do not prescribe an independent coupling between the
path current and the spokes.

## Additional checks

The [script](2026-12-13-tadpole-path.py) compares the angular
algorithm with the Coulomb calculation at four further mixed powers
$(n,D)=(8,6),(10,7),(12,8),(16,8)$ and five bare orders. It expands
the original Dirichlet moments directly and tests every path power
from zero through twelve. The [record](2026-12-13-tadpole-path.json)
retains the mixed moments before tilting for
$a=0,1,12$, with the bare graph mass divided out.

~~~sh
python3 -B 2026-12-13-tadpole-path.py | cmp - 2026-12-13-tadpole-path.json
~~~
