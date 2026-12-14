# A coupled Gaussian lower bound on disk 1055

Keep the triangle of crossing lengths in the [three-loop cut](three_cut.md).
Using two independent families of eight-dimensional test measures
on the two sides, we get
$$
                     -10^{20}T[1055]>116825872196 .
$$
The test covers the whole period with the factor $\pi^{-3}$
included. The [direct check](../../../../notes/reviews/2026-12-13-three-cut.md)
of the signed density uses all eighteen edges before separation.

## Coupling the sides

Fix the last inner and last outer lengths to one after passing to
the shape and scale variables of the cut. Write $s,t$ for the two
shapes, with the shifted crossing lengths in $t$. Use
$A_i=U g_i$ for the three star numerators and
$W=(H_0+H_1)\Delta^3$ for the outer numerator, with the definitions
of [the two orientations](three_cut.md#the-two-orientations-of-disk-1055).
After averaging the two orientations and integrating the relative
scale against $d\lambda/\sqrt\lambda$, (3) there gives
$$
 -T[1055]=\frac1{8\pi^3}\int
 \frac{D(s)W(t)}{U(s)^{11/2}V(t)^{15/2}}
       \sqrt{\min_{i=0,1,2}\frac{t_i}{g_i(s)}}\,d^8s\,d^8t .
$$
Every arm is positive. Bound the maximum of $g_i/t_i$ by their
sum. This strictly **lowers** the integral to
$$
 \frac1{8\pi^3}\int
 \frac{D(s)W(t)}
 {U(s)^5 V(t)^{15/2}\sqrt{\sum_{i=0}^2 A_i(s)t_i^{-1}}}\,
 d^8s\,d^8t .                                                \tag{1}
$$
In particular the coupling retains each arm's own crossing length.

## Separate trials and one final scalar product

Expand only $D,W$, obtaining 331 and 648 monomials respectively.
On either side let $c$ be the coefficient of a chosen monomial,
$\alpha$ its exponent vector on the first eight variables plus
one in each entry for the logarithmic measure, and $x$ the vector
of the eight logarithmic lengths. In the notation of this section
the denominator has a main factor $F^q$ and three polynomials
or Laurent monomials $R_i$ in its coupling.

| Side | $F$ | $q$ | $R_i$ |
|---|---|---:|---|
| Inner | $U$ | $5$ | $A_i$ |
| Outer | $V$ | $15/2$ | $t_i^{-1}$ |

Take any real vectors $\mu,m$ and upper triangular matrix $L$ with
positive diagonal. Set $\nu=2(\alpha-q\mu)$. For a finite
Laurent polynomial $P$ with coefficients $P_a$, write
$$
 C(P,r)=\sum_a P_a
  \exp\left((a-r)\cdot m+\frac12\|L(a-r)\|^2\right).
$$
We omit the exponent of the last fixed edge. For each monomial form
$$
 b=c\det(L)\,C(F,\mu)^{-q},\qquad
 h_i=C(R_i,\nu).
$$
Use primes for the corresponding outer quantities. Then
$$
 -T[1055]>32\pi^5 e^8
       \sum_{\text{inner, outer monomials}}
          \frac{bb'}{\sqrt{\sum_i h_i h'_i}}.               \tag{2}
$$

Indeed, in (1) move the logarithmic numerator $e^{\alpha\cdot x}$
to the denominator by multiplying $F$ by $e^{-\mu\cdot x}$ and
each $R_i$ by $e^{-\nu\cdot x}$. Use independent Gaussian vectors
of means $m$ and covariances $L^tL$ on the two sides, choosing
the parameters separately for every monomial. As in the
[single-denominator bound](gaussian.md#trial-measures), integrate
the product divided by the Gaussian density and use concavity of
the logarithm. The entropy on each side supplies
$(2\pi e)^4\det L$ after exponentiation. For each of the three
positive denominators, including the entire coupled sum as one,
the expectation of the logarithm is bounded above by the logarithm
of the expectation. The Gaussian expectation of each tilted
polynomial is $C(P,r)$. Independence gives the scalar product for
the coupled sum. This proves (2). All logarithms grow at most
linearly in the coordinates before including the Gaussian density,
which adds only quadratic terms.

## Integer estimates

The [script](three_lower.py) searches for the trial parameters by
matching first moments, then updating the mean and covariance with
the exponential correction included. These steps only choose
rational parameters in units $2^{-18}$. The bound allows any such
choice with positive diagonal. The second tilt is then computed
exactly.

For each resulting rational exponent $x$ check $x<2^{22}$ and use
$$
 e^x\le(1-x/2^{22})^{-2^{22}} .
$$
Round the reciprocal and every subsequent square upward in units
$2^{-160}$. The inequality follows from $\log(1-z)\le-z$ for
$z<1$. All polynomials evaluated in $C$ have coefficients one.
This gives upper bounds on the three entries of $h$ and on
$C(F,\mu)$. Round $b$ downward in units $2^{-112}$ and the final
quotients in (2) downward in units $2^{-224}$ using integer square
roots on the squared expressions. For the last constant use
$\pi>333/106$ and $e>2718/1000$, for example from six terms of
the alternating series for $16\arctan(1/5)$ minus $4/239$ and the
sum of the reciprocal factorials through $1/7!$. The
[receipt](three_lower.json) gives the lower floor after all
214,488 pairings.

Use the [original trivalent stream](soft.md#explicit-six-loop-formula).

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B three_lower.py /tmp/cartan-six.jsonl | cmp - three_lower.json
~~~
