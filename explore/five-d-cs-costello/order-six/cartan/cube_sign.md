# Strict sign of the full eleven-length sixth-power integral on the marked cube

Let $J_{97},J_{106}$ be the [marked five-loop integrals](fold.md#five-loops-with-a-distinguished-square-root)
on core one at the sixth power of matrix size. Include their signed
denominators, the distinguished roots and $\pi$. Leave out the common
$1/(6\pi^3)$. These are the only two nonzero placements at this
power among the 17 on this core. **Both integrands are strictly
negative for every positive length vector.** Integrating over all
eleven projective lengths gives the certified bound
$$
    \boxed{\displaystyle
       J_{97}+J_{106}<
       -\frac{23847483600404069605669}{10^{30}}\,\pi .}
$$
This result concerns the [folded decomposition](fold.md).
The other marked and six-loop cores and the separately evaluated terms
still contribute to the physical coefficient.

## Two integer polynomials

Use the [same edge and sign conventions](periods5.md) as for the
five-length calculation. In zero-based order the edges are
$$
 05,\ 06,\ 07,\ 14,\ 16,\ 17,\ 24,\ 25,\ 27,\ 34,\ 35,\ 36 .
$$
Write $U$ for the sum of the 384 cotree monomials. Let $M$ be the
three edges with position variables, $d$ the distinguished one and
$D=1596672000$. Denote the integer polynomial in each case by $Q$,
so its density in the section $T_1=1$ is
$$
     \frac{\pi\sqrt{T_d}\prod_{i\in M}T_i}
          {D\,U^{15/2}}\,Q(T)\prod_{i\ne1}dT_i .
$$
The [exact reconstruction](cube_sign.json) gives the following data.

| Placement | $M$ | $d$ | Nonzero coefficients | Least | Greatest nonzero | $Q(1,\ldots,1)$ |
|---|---|---:|---:|---:|---:|---:|
| 97 | 0,10,11 | 11 | 1,449,903 | −14676977700 | −277200 | −200686835589120 |
| 106 | 2,7,8 | 8 | 1,500,330 | −7240939200 | −160200 | −108841079808000 |

Here are the support and denominator arguments. The
[position determinant formula](fractions5.md#chart-and-polynomial-part)
and the [pole bound](fold.md#five-loops-with-a-distinguished-square-root)
give polynomial degree 25 before removing the three marked lengths.
For any one of those lengths choose a different radial section.
The marked factor is then explicit and $U$ is indivisible by that
length, since every edge lies on a spanning tree. Hence dividing by
all three leaves a homogeneous polynomial of degree 22.

For **each** edge $i$ take that edge as the radial section in the
formula for the homogeneous coefficient. The expression for $Q$ has
the factor $U^5/T_i$ times sums of products of two cycle pairings
and seven harmonic current components, integrated in the positions
with fixed weights. Hold all other lengths positive and take
$T_i\ge1$. Each pairing stays bounded by the reciprocal geometric
mean of its two lengths, and each component is bounded by one by
the [unit-flow argument](lift.md#recovering-the-polynomial-numerator).
As $U$ is affine in $T_i$, this proves degree at most four in
$T_i$. The same polynomial works for all choices of section by the
radial coefficient identity, including the change of permutation sign.

Every position has degree at most four in the determinant. Its
variable part carries a single momentum direction in a five-dimensional
space already containing the corresponding mark column. The inserted
column is constant on these two marked terms. Thus the three
moment denominators are $60,60,13860$ by the
[marked moment formula](lift.md#recovering-the-polynomial-numerator)
through degree four. The rational constants have denominator dividing
32, so $D=32\cdot60^2\cdot13860$ suffices. After clearing by $D$
only powers of $U$ and a section length can occur in denominators
before cancellation. These are primitive integral polynomials, so
Gauss's lemma and the established polynomiality give integer
coefficients.

## Exhaustive interpolation and uniqueness

Interchange edge 1 with edge 11 before forming the signed determinant
expansion. This puts the section last and gives 288 signed summands
of absolute coefficient one in each case, over 36 curvature choices.
The [generator](cube_sign.py) factors the ten-column determinant at
each choice and checks the complete generated expression by symbolic
expansion. Use three nodes per position. In the coordinate centred
at $1/2$ write $m_j$ for the centred moment of order $j$. The rule
has a node at zero and two at $\pm\sqrt{m_4/m_2}$ with weights
$m_2^2/(2m_4)$ each, leaving $m_0-m_2^2/m_4$ at zero.
Symmetry proves exactness through degree four. The squared
displacements are $3/20$ and $151/1188$. The three primes
$$
       281474976710597,\quad281474976710591,\quad281474976710563
$$
admit both roots. The replay verifies the moments in each field.

For each prime evaluate on all $5^{11}=48828125$ points of the
integer tensor grid $1,\ldots,5$ on the other edges, then invert
the eleven five-point Vandermonde matrices along their respective
axes. The [field calculation](cube_sign.cpp) inverts the positive
cycle metric without pivoting. Every leading minor is a positive
integer smaller than these primes, since its diagonal entries are
at most 60 and $60^5$ suffices by the Gram determinant inequality.
The code uses residues scaled by $R=2^{52}$ and representatives
in $[0,2p)$. For a product $a b$ set $u=a b p^{-1}\bmod R$.
The low limbs of $a b$ and $u p$ agree, so
$$
          p+\lfloor ab/R\rfloor-\lfloor up/R\rfloor
$$
is the desired scaled product, still in $[0,2p)$ since $16p<R$.
The vector and scalar implementations use this same identity.
Additions use reduction modulo $2p$.

All three signed coefficient streams are compared byte for byte.
The candidate coefficients have magnitude below $2^{47}$.
Restore the section exponent by homogeneity and check it is
between zero and four on every record. At an integer grid point
the resulting candidate has magnitude below $2^{47}5^{33}$.
The true integral polynomial there has magnitude at most
$$
       D\cdot\frac3{16}\cdot288\cdot3\cdot(384\cdot5^5)^5 .
$$
Indeed $3/16$ bounds the signed constant in absolute value,
the three pairing products are bounded by one each, the
seven current components are bounded by one and the nonnegative
position weights have total mass at most one. The sum of these
two bounds is smaller than the product of the three primes.
Equality modulo that product therefore proves equality over the
integers at every grid point. Individual degree at most four now
proves equality of the polynomials. The two values at unit lengths
are also checked directly against the [rational position integral](fold.py).

## A quantitative bound over the whole domain

Keep $T_1=1$. Put $R(T)=\prod_{i\ne1}(1+T_i)$, $X=U/R$ and
$$
 d\nu=\frac{-Q(T)\sqrt{T_d}\prod_{i\in M}T_i}
              {D R(T)^{15/2}}\prod_{i\ne1}dT_i ,
 \qquad W=\int d\nu,\qquad b=\frac1W\int X\,d\nu.
$$
Every cotree gives a distinct subset on deleting the fixed edge,
so $0<X<1$. For a monomial of exponents $k_i$ put
$\alpha_i=k_i+1+{\bf1}_{i\in M}+\tfrac12{\bf1}_{i=d}$ on the
eleven variable edges. Its contribution to $W$ is its positive
coefficient after division by $D$ times
$$
         \prod_{i\ne1} \mathrm B(\alpha_i,15/2-\alpha_i).
$$
Both beta arguments are positive. One is a positive integer, so
the product is rational by factorial cancellation. For the integral
of $X$ multiply the same weight by
$$
  \sum_{\text{cotrees }C}
       \prod_{i\in C,\ i\ne1}\frac{2\alpha_i}{15}
       \prod_{i\notin C,\ i\ne1}\left(1-\frac{2\alpha_i}{15}\right).
$$
This follows by integrating $T_i/(1+T_i)$ and $1/(1+T_i)$ separately.
The replay contracts the cotree masks in two groups of five and
six edges. After clearing the denominator $15^{11}$ all these
nonnegative sums are bounded by $15^{11}$ by completing the sum
to all subsets. All other large products use unbounded integers.

The function $x^{-15/2}$ is strictly convex on positive arguments,
and $X$ is nonconstant on the support. Its tangent at $b$ therefore
gives
$$
             -J/\pi=\int X^{-15/2}d\nu> W b^{-15/2}.
$$
The receipt records $W,b$ as exact fractions. By squaring and
integer square roots, the floors of $10^{30} W b^{-15/2}$ are
$16475161598474182573181$ and $7372322001929887032488$ respectively.
Their sum gives the claimed strict inequality.

## Replay

Use the [folded stream](fold.md#replay-and-rank-scope) and a C++17
compiler with OpenMP. Vector multiplication uses AVX-512 IFMA when
available. The fallback uses scalar 128-bit integer products.
The full computation has 292,968,750 grid evaluations. The
optional cache stores the two signed streams, each a sequence of
little-endian pairs of a four-byte index and eight-byte coefficient.
The index uses the eleven base-five exponents in increasing significance
after swapping edges 1 and 11.

~~~sh
OMP_NUM_THREADS=2 python3 -B cube_sign.py /tmp/fold.jsonl --cache /tmp/cube | cmp - cube_sign.json
python3 -B cube_sign.py /tmp/fold.jsonl --cache /tmp/cube --verify-cache | cmp - cube_sign.json
~~~

The second command checks the stored stream hashes and recomputes
the certificate, including the beta contractions. Only the first
command reconstructs the streams from the six grid runs.
