# Cartan reconstruction and ranks for arbitrary sets of matrix sizes

The [four-loop derivative](2026-12-13-cartan-four.md) and the
[new input](../../explore/five-d-cs-costello/order-six/cartan/resolve.md)
together supply thirteen independent tests beyond the earlier two
detectors. The [replay](2026-12-13-cartan-resolve.py) uses the archived
scalar period reductions. It checks the colors, the integrands on
a second resistance chart, the assembly of all fifty integrated
tensors, and their ranks. It also gives a dimension formula for
partial observations at any set of matrix sizes.

## New source with no permutation reduction

Use the [same ordinary momenta and matching numbers](../../explore/five-d-cs-costello/order-six/cartan/resolve.md#a-square-system-with-integer-determinant).
For each graph use **all 24 assignments** at the nine resistance
totals $(3,8,5,7,11,13,17,1,19)$. Integrate the four splitting
variables for each of the 55 products of two vertex areas, including
squares. This gives $50\cdot24\cdot55=66000$ marked values on this
chart. The geometric polynomial is the earlier
[unspecialized four-loop density](../../explore/five-d-cs-costello/order-five/reconstruct_marked.py).
As in the derivative check, clear the common factor by multiplying
by $4\cdot12!\,U^7/\prod_i R_{e_i}$, using all four split positions
with repetitions.

For the color use the
[direct flag calculation](2026-12-13-cartan-four.py) on each graph.
The thirteen original edges have distinct unordered end pairs in
every graph, as checked in the replay. Thus at most one scalar
subtraction from the inverse trace pairing can survive. The ends
must be the two symmetric vertices. Combine the resulting boundary
words with explicit matrix units. If $m$ is the partner of zero
and $a,b$ the other labels in increasing order, put the units
$12,23,34,41$ on the labels $0,a,m,b$ for the even test. Put
$12,21,34,43$ on $0,m,a,b$ for the odd test. A word contributes
precisely if each column index equals the next row index cyclically.
Use the sign of the permutation and the two original vertex weights
$-(10+3N^2)/20$ and $-N^2/4$. This includes the shift from rank
power $-1$ to $1$.

The resulting $3\times 7$ numbers before symmetry division are
recorded by digest for each graph. Their three matching sums at
powers two through six, and the first matching at powers three
and five, reproduce the corresponding combinations from the
halved assignment list. In this comparison each reduced channel
has multiplier $g/10$, where $g$ is the removed greatest common
divisor, since the halving doubles its weight. The **2,996**
channel evaluations agree after summing by test and power. At
each graph the sum at power zero vanishes, the sum at power one
is six times that at power two, and the sum of powers zero and
one is independent of matching.

## Reconstruction in the period basis

Use the four columns of the [combined tensor](../../explore/five-d-cs-costello/order-six/tensor/README.md).
In the first matching calculate the differential column as
$$
 D_1=[02]^6+[13]^6-[03]^6-[12]^6
$$
where brackets are momentum determinants. For the other matchings
cycle labels $1,2,3$. For the two Cartan tests we differentiate the
four polynomials symbolically at zero with the opposite endpoint
shift on slot three. Both negative derivatives give
$(6,-12,-12,0)$. Form a single $23\times23$ matrix using the
constraints on powers zero and one, then invert over the rationals.
The cumulative ranks and absolute determinant are

| Tests added | Rank |
|---|---:|
| Antipodal, both traces | 6 |
| Original cyclic | 10 |
| Negative derivative | 16 |
| Sum over the new source's matchings | 21 |
| Its first matching at powers three and five | 23 |

$$
 |\det|=1536^4\,18432^2\,2304^5.
$$

The derivative data are collected as polynomials in $N$ and a
formal variable for $\pi^2$ directly from the four placement
types. At orders four and five they exhaust both residuals from
the [theta computation](../../explore/five-d-cs-costello/order-six/cartan/cartan.json).
At order six they give the two reported six-loop residuals by
subtraction. The archived antipodal and cyclic integrals enter
before division by their determining values. Applying the inverse
matrix to each graph separately gives the same $50\cdot23\cdot2
=2300$ coefficients as the production decoder. Their sum agrees
with the four-loop table. Adding the two separated tables gives
the old combined sum in all 56 entries, using the same convention
for the three unknown coefficients.

The first 23 rational-part rows give determinant $764570552$
modulo $1000000007$. Transcendence of $\pi$ makes the determinant
of the integrated functions nonzero as well. For the two periods
listed consecutively use the first 44 rows and first 44 columns.
Their determinant is $827103215$ modulo the same prime. Only graphs
$0,3,12,16,23,35$ reach power six. In particular omitting the eight
top entries leaves at most $38$ independent rational columns, and
the top entries add at most six. The split rank is exactly $44$.
Independently, modulo $1000003$ the graphs outside those six have
rank $38$ on the lower entries and the top two entries of the common
column have rank two. All denominators used in the modular checks
are units. The [receipt](2026-12-13-cartan-resolve.json) records
both prime checks.

## Observations at any set of sizes

Consider linear combinations of the fifty **integrated four-loop
graphs**, with coefficients independent of size. The observations
are their values on all traceless inputs and balanced momenta at
the chosen sizes. Over $\mathbb Q$ this means the span of the
functions with rational coefficients, retaining both periods.
Let $l$ count distinct sizes at least four and $b,c$ be the
indicators that sizes three and two are present. Size one gives
zero. Then the real and rational dimensions of the observed span
are respectively
$$
 r=3\min(6,2l+2b+c)+\min(5,2l+b+c),\qquad
 r_{\mathbb Q}=\min(44,2r).
$$
For an infinite set it suffices to keep any three sizes at least four.

**Proof over the reals.** The first minor allows arbitrary values
of the 23 formal coordinates. Put $t=N^2$. By the
[trace identities](../../explore/five-d-cs-costello/order-six/cartan/resolve.md#fixed-matrix-sizes),
for any one of the three columns of matching sum zero the two
polynomials sensed separately at each size at least three are
$$
 E=a_0+a_2t+a_4t^2+a_6t^3,\qquad
 O=N(-a_0+a_3t+a_5t^2).
$$
At size two only $-2E+O$ is seen. Three sizes at least three
suffice, since first $O/N$ and then $E/t$ with $a_0$ removed
are quadratics. At two such sizes the four observations remain
independent even with $a_6=0$. Indeed $a_2,a_4$ and $a_3,a_5$
allow arbitrary values separately. For the extra observation
at size two, write $P(t)$ for the product of $1-t/m^2$ over
the two larger sizes $m$. The pair $(P(t),-NP(t))$ is in the
kernel of the first four observations and gives $-4P(4)\ne0$
at two. Taking subsets proves the first minimum, including its
attainment without $a_6$ whenever $l+b\le2$.

For the common column the polynomials are
$$
 E=t(s_2+s_4t+s_6t^2),\qquad
 O=N(6s_2+s_3t+s_5t^2).
$$
At size two the trace relation $R_i=\sum_j L_j-2L_i$ gives
$\sum_i R_i=\sum_i L_i$, just as at three. Thus the two smaller
sizes each see $E+O$ and each larger size sees both polynomials.
At two larger sizes the four separate observations are independent
by setting $s_2=0$. Their remaining kernel is the line
$(tP(t),6NP(t))$, detected by either additional smaller size
and by every additional larger size. With just one larger size
$m$, two independent variations in its kernel are
$$
 E=t^2(t-m^2)A,\qquad O=Nt(t-m^2)B .
$$
At two and three the sums give nonzero multiples of $2A+B$ and
$3A+B$ respectively. Again subsets give the remaining cases.
This proves the second minimum.

**Rational span.** When $l+b\ge3$ the observations are injective
on the real formal space and hence retain all 44 rational
directions. Otherwise the preceding interpolation for the three
zero-sum columns needed only the lower powers. The 38-dimensional
subspace verified above supplies every lower coordinate independently
in both periods. The two top common-column entries can be prescribed
arbitrarily by their rank-two minor. Any accompanying top zero-sum
entries can be compensated in the observations by the lower powers,
separately in each period. The rational dimension is therefore $2r$
in this case, which never exceeds 40.

The replay constructs the scalar observations by ordinary matrix
multiplication at every nonempty subset of sizes two to six. It
uses the [23 specified tests](../../explore/five-d-cs-costello/order-six/cartan/resolve.md#the-smallest-simultaneous-reconstruction)
at $3,4,5$, the same size-five list at size six, and
$E_{12},H,E_{21},H$ at size two with $H=\operatorname{diag}(1,-1)$
and all four stated lists of momenta. At $3,4,5$ the determinant is
$-2^{186}3^{57}5^{20}7^7$. For all 31 subsets, reduction modulo
$1000003$ gives the dimensions in the formula.

The dimensions and reconstruction do not evaluate the three
remaining coefficients of the six-loop cubic. The new source uses
3,889,420 weighted scalar orbits. Its period integrations are
checked via the original scalar reductions in the production code.
The independent replay above operates on their results.

Run from this directory.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-cartan-resolve.py | cmp - 2026-12-13-cartan-resolve.json
~~~
