# The sharp cycle-determinant pole and a 259-node formula

For the [fourteen six-loop cores](core.md), let $f$ denote one of
the three scalar densities in the box there, with the common heat
normalization left outside. Write $M$ for the cycle metric and
$U=\det M$. Then
$$
                         P=U^7(\sqrt U\,f)
$$
is a polynomial in all fifteen lengths, homogeneous of degree 30.
The exponent seven is sharp on each active power of each core.
The [tripod integration](tripod.md) now uses only 259 nodes. After
integrating the three lengths at vertex zero, the ranks on the
individual cores remain two or three and sum to 33.

## A local bound valid at every even loop number

The cancellation uses the common differential forms in the
curvature and the harmonic currents. Let $h>0$ be the even cycle
number in the [trivalent formula](README.md#definition-of-the-three-point-integrals).
Use any integral cycle basis with matrix $C$, and put
$M=C\operatorname{diag}(t)C^{\mathsf T}$. Here $t$ can be the
original lengths or the segment lengths after splitting core edges.
In the second case the repeated columns at any split give an $M$
depending only on the total lengths. Clear the common square root
from the form. The power $U^{h+1}$ clears every other denominator
of the resulting form in either set of coordinates.

**Proof.** Write the harmonic loop currents as $Y=-M^{-1}F$, where
$F=C\operatorname{diag}(t)p^0$ and $p^0$ is a fixed conserved
routing. As usual the two momentum directions give two columns of
$Y$. Include the velocity by a formal first differential whose
coefficient in each holomorphic row is the corresponding insertion.
Multiply the two blocks by $-M$, retaining the overall divisor $U^2$.
On ordinary arguments the transformed rows are
$$
                  -M\,dY=dF+dM\,Y .
$$
The inserted column after this multiplication is polynomial since
it is the cycle sum of the length-weighted velocities. The other
matrix to consider is the curvature
$-dM\,M^{-1}\wedge dM/2$.

The determinant $U$ is affine in each length separately by the
rank-one form of its variation. Thus $U$ is square-free, since a
repeated nonconstant factor would give degree at least two in
some length. Work at any one irreducible factor of $U$, allowing
as denominators all polynomials coprime to that factor. Modulo the
factor the metric has rank exactly $h-1$. Otherwise all first
derivatives of $U$ would vanish there by the cofactor formula,
contradicting square-freeness in characteristic zero. Some
principal minor of order $h-1$ is a unit here, since the adjugate
is a nonzero symmetric matrix of rank one modulo the factor.

Using that minor as the lower block $G$, write
$$
 M=\begin{pmatrix}b&v^{\mathsf T}\\v&G\end{pmatrix},\quad
 z=b-v^{\mathsf T}G^{-1}v,\quad
 c=\binom{1}{-G^{-1}v}.
$$
Then $U=z\det G$ and
$$
 M^{-1}=\operatorname{diag}(0,G^{-1})+cc^{\mathsf T}/z .
$$
The vector of one-forms $q=dM\,c$ has $h$ entries. Each singular
holomorphic row after multiplication contributes **one** such
entry over $z$, because the singular part of $Y$ is
$-c(c^{\mathsf T}F)/z$. Each singular curvature entry contributes
**two** entries of $q$ over $z$, from $-q\wedge q^{\mathsf T}/(2z)$.
No derivative of the local choice of $c$ is taken.

A nonzero term using $a$ singular holomorphic rows and $b'$ singular
curvature entries must have $a+2b'\le h$. If $b'>0$ then the pole
order $a+b'$ is at most $h-1$. If $b'=0$, use the regular curvature
matrix
$$
              -dM\,\operatorname{diag}(0,G^{-1})\wedge dM/2 .
$$
In its Pfaffian perform a congruence with first row $c^{\mathsf T}$
and the other standard rows unchanged. This has determinant one.
Its first row of two-forms contains the factor
$c^{\mathsf T}dM=q^{\mathsf T}$, so every Pfaffian term still
consumes at least one of the $h$ entries of $q$. Therefore
$a\le h-1$ in this case as well. With the divisor $U^2$, the total
rational pole order is at most $h+1$ at every factor, as claimed.

For a scalar coefficient relative to the radial form one can
omit any one length differential and divide by that length with
the radial sign. These different choices agree by horizontality.
Their possible extra length denominators are relatively prime, so
there is no additional scalar pole. Integrating polynomial mark
fractions and summing placements preserve the result because the
metric determinant is common. At six loops the scalar coefficient
has degree $-15$ by projective homogeneity. Consequently the
polynomial above has degree $6(7+1/2)-15=30$.

## The shortened rule

Use the [three-arm determinant](tripod.md#determinant-degree-and-convergence)
with incident lengths $x_i$, residual arms $a_i$, shifted lengths
$\xi_i=x_i+a_i$ and $D=\xi_1\xi_2+\xi_2\xi_3+\xi_3\xi_1$, so that
$U=U_0D$. The length denominator is now $D^{15/2}$. By the same
absolute convergence argument as for the original rule, every
power $k$ in the translated numerator satisfies
$$
                    0\le k_i\le6,\qquad |k|\le11.
$$
Indeed at degree seven in one variable the absolute integrand
would dominate a multiple of $\xi_i^{-1/2}$ at infinity on an open
set of the other variables. At total degree twelve it would
dominate the logarithmically divergent radial integral on an
open cone. The identities obtained almost everywhere extend to
all positive residual lengths since the coefficients are rational
with no poles there.

The resulting lower set has $7^3-\binom93=259$ elements.
For its monomials let $J_k$ denote the integral with denominator
$D^{15/2}$. In terms of the earlier moments $I$ with denominator
$D^{27/2}$ the multinomial expansion gives
$$
 J_k=\sum_{r_1+r_2+r_3=6}
       \frac{6!}{r_1!r_2!r_3!}\,
       I_{k+(6-r_1,6-r_2,6-r_3)} .
$$
Every index on the right lies in the earlier set. Apply the
[binomial rule](tripod.md#finite-rule-and-tests) on the smaller
set with moments $J_k$. At node $k$ evaluate $P$ using $x_i=1+k_i$.
Sum with the four-entry weights and restore $U_0^{-15/2}$.
The four functions $L,\alpha_1,\alpha_2,\alpha_3$ and all
normalizations outside the three-length integral are unchanged.

## Sharpness and rank replay

Use vertex zero and lengths $T_e=e+1$ on zero-based edges
$3\le e<15$. On the 259 nodes the [program](poles.py) uses the
[checked core evaluator](../../../../notes/reviews/2026-12-13-cartan-core.md)
with its four-node rule in each marked fraction. It works modulo
$1000000007$, checking all divisions. Multiplication by $U^7$
after the square root has been removed recovers the polynomial.
For each active power test this polynomial on the line
$(x_1,x_2,x_3)=(s,1,1)$. At
$$
          s=-a_1-\frac{(1+a_2)(1+a_3)}{2+a_2+a_3}
$$
the determinant vanishes. Interpolate from the seven nonsingular
points $s=1,\ldots,7$. The [independent 123-node test](../../../../notes/reviews/2026-12-13-cartan-poles.md)
gives the same values on all fourteen cores. Nonzero values at the root prove the
numerator has no further common factor $U$ in the indicated
density. The singular point itself is never used for a current solve.

The [receipt](poles.json) also gives, for each active power, the
highest three separate degrees and total degree detected in the
mixed forward differences at this setting. Since the binomial
basis is triangular, nonzero tests give lower bounds on the
polynomial degrees. Core 59 reaches all three individual bounds
and the total bound, so none of the four degree inequalities can
be improved uniformly.

For each core the matrix in the receipt has rows
$L,\alpha_1,\alpha_2,\alpha_3$ and columns for powers $2,4,6$,
omitting $U_0^{-15/2}$. The column ranks lift to characteristic
zero from the finite field. By the
[independence in residual variables](post.md#terminal-functions-in-the-residual-variables)
these certify the rank of the functions. On core 64 the replay
also multiplies each placement matrix by $U_0^6$ and checks it
against the [1,742-node result](post.json). The conclusion is
about the densities before the remaining integrations.

~~~sh
python3 -B star.py --rows /tmp/star.jsonl | cmp - star.json
python3 -B poles.py /tmp/star.jsonl --jobs 2 | cmp - poles.json
~~~

For checkpointed runs add `--cache /tmp/poles-rows`. The directory
contains one stream per core. The program reuses a stream only
when its SHA-256 digest matches the receipt and recomputes the
polynomial, pole tests and rank after reading it. Omit the cache
option for a fresh computation.
