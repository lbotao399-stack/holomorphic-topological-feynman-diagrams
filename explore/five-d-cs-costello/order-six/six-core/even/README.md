# One even arm on six terminals at every even loop order

For any integer $h\ge1$ take $k=2h$ layers and $L=2h+4$ loops.
The following statements concern the individual geometric kernels
before colour and symmetry factors, with four external holomorphic
inputs and zero external topological momentum.

* There are exactly **44** unlabelled tight cubic contacts at each
  such order with six simple terminal vertices and one arm.
* The bare source polynomials are given by two fixed exterior
  coefficients on each of 22 charts. Each is divisible by
  $[p_0,p_1]^{h+1}[p_3,p_2]^{h+1}$. What remains is a homogeneous
  quadratic in $[p_0,p_1],[p_3,p_2],[p_0,p_2]$, where brackets denote
  two by two determinants and the sources sum to zero.
* For rational sources the kernel and every finite product of original
  currents integrated against it lie in
  $\mathbb Q\pi^{h+2}+\mathbb Q\pi^{h+4}$.
  Both the six- and eight-loop bare families span the whole
  twelve-dimensional rational space of quadratics in these two
  channels. At both orders precisely 43 of the 44 bare polynomials
  are nonzero.
* Families 25, 29, 35, 41 and 53 have nonzero bare polynomials at
  **every** such order. Family 54 vanishes throughout. Further
  nonvanishing and short-word results appear below.

The labels are those of the [six-loop classification](../classification.md).
The [eight-loop table](eight.json) contains all 44 signed geometric
polynomials, using 136,777 scalar orbit requests. In a row
`[i,j,A,B]` the contribution is
$$
 [p_0,p_1]^{2h+4-i-j}[p_3,p_2]^i[p_0,p_2]^j
 \big(A\pi^{h+2}+B\pi^{h+4}\big).
$$

## Graphs and orientations

The [cut argument](../../k4/towers/classification.md) forces every
parallel node to contain two external vertices and every pair of such
nodes in the same terminal edge to be nested. A single arm therefore
contains all $L-4$ parallel nodes. It has two tails on its last pair,
on one path or on distinct paths. The other two tails lie on ordinary
edges. The two restrictions in the
[six-terminal classification](../classification.md#completeness)
do not depend on the arm depth. Each triangle must contain a marked
edge and the marked edges cannot all touch one vertex. In particular
the sufficiency proof there adds two trivalent vertices and one new
layer at a time inside a block. Both possible terminal graphs are
three-edge-connected. Their six vertices lie on the same side of
every two-edge cut in any subdivision. Every arm layer is separated
by such a cut, with only two trivalent vertices between successive
cuts. This identifies the six terminals intrinsically. Changing depth
thus preserves the decoration orbits, which give the same 22 pairs
as at six loops.

Use the original labels 0 through 9. Between the outer pair $(8,1)$
and the final pair $(0,9)$ insert $k-2$ more pairs $(10,11),(12,13),\ldots$
from outside in. Raise the original four tail labels by $2k-4$.
Orient each maximal chain from the smaller terminal label to the
larger. Order chains by their two ends, breaking ties lexicographically
by the full vertex sequence. These rules restore the original
six-loop orientation at $h=1$.

[The sign computation](values.py) uses the determinant of the
first-path and chord selectors in an integral cycle basis, multiplied
by the sign of the positive resistance chart as in
[the original calculation](../single.md#signs-and-scalar-periods).
Each layer has negative Jacobian and its three variables cross eight
ordinary resistances. Their combined sign over $2h$ layers is positive.
The holomorphic pairs move past $\binom{k}{2}+4k$ one-forms. Their
sign $(-1)^h$ cancels the $L/2$ negative Gaussian pairings. The share
differentials move past eight times and whole pairs of differentials,
also with positive sign. The remaining offset sign is positive for a
common ordinary chain and negative for separate ordinary edges.

## Two fixed coefficients

Use the [source frame and core notation](../single.md#local-reduction).
In particular $T_0$ is the arm resistance, $U$ the four-cycle
determinant, $z,y$ the arm offset components, and $c,d$ the components
of the third source in the normalized frame. Put
$$
 X=\prod_{i=1}^k x_i,\qquad
 z=X(m-n),\qquad
 y=\sum_{i=1}^k s_i\prod_{j<i}x_j+Xn .
$$
Here $x_i,s_i$ are the parallel and outgoing lead fractions,
$m,n$ the terminal tails and $r,s$ the ordinary tails. On a common
ordinary chain use the offset $f=c(r-s)$, $g=d(r-s)-s$. The following
choices specify the polynomial variables and the ordinary prefactor.

| Ordinary tails | Second variable $v$ | Third variable $w$ | Prefactor |
|---|---|---|---|
| Common chain | $f$ | $zg-yf$ | $cT_1^2$ |
| Separate edges | $c$ | $zd-yc$ | $-T_1T_2$ |

Write $Z=T_0 z$. In the notation of
[the four-form](../single.md#local-reduction), define $N$ by
$$
 vN=UZ\Phi=UW_0^x-z(U-T_0 M_{00}).
$$
The right side is independent of $z$ and linear in $v$. On a common
chain $N=-T_1 M_{01}$, and on distinct edges $N$ is affine in $r,s$.

The [local Pfaffian reduction](../../k4/towers/pfaffian.md#reduction-modulo-the-intermediate-holomorphic-forms)
applies for any depth. After the share differentials are moved to the
front, each pair of arm rows contributes $\Phi$, each mixed row
contributes $A$ and each remaining core pair contributes $\Omega$.
Let the three core four-forms be
$$
 \operatorname{Pf}(\Omega),\qquad
 \sum_{a<b,\ c<d}\epsilon_{abcd} A_a\wedge A_b\wedge\Omega_{cd},
 \qquad A_0\wedge A_1\wedge A_2\wedge A_3.
$$
For their respective numbers $j=0,2,4$ of mixed rows, there are
$k!/(k-j)!$ choices of the arm rows in the selected core slots,
followed by $(k-j-1)!!$ pairings, with $(-1)!!=1$. The double
factorial is the product of positive integers of the indicated parity
up to its argument. Pfaffian permutation signs cancel the corresponding
one-form permutations. After removing $(2h-1)!!$ the three coefficients
are $\Phi^h,2h\Phi^{h-1},2h(2h-2)\Phi^{h-2}$, omitting the last
one when $h=1$.

Wedge each four-form with the eight chord forms in the
[time and offset order](../single.md#exterior-coefficient).
After removing $T_0$ and the ordinary prefactor, the results are
$$
 \frac{a}{U^5},\qquad \frac{vNa+3b}{ZU^6},\qquad
 \frac{vNb}{Z^2 U^7}.
$$
Here $a,b$ denote fixed integer polynomials in the times and offsets
on each chart. This identity is a finite calculation on the 22 cores.
[exterior.py](exterior.py) forms all three products independently.
The last product selects the four $A$ entries on the four time slots,
giving $T_0^2 z^2\prod_{i\in I}M_{0i}$ times the signed cycle
determinant. When $dz$ is used instead, the signed three-slot
contribution uses $T_0 z\prod_{i\in I}M_{0i}$ and the remaining
holomorphic component as in the six-loop computation. The first two
products separately use the pairing sum and the two distinguished
time slots in that computation.

The [integer checks](controls.py) define $3b$ by subtracting $vNa$
from the second numerator. They verify that the third numerator
equals $vNb$ coefficient by coefficient. In particular no division by
a momentum or a transfer polynomial is needed. There are 60,041
monomials in $a$, 60,610 in $b$ and 546,218 in the last numerator
across the 22 bases. The third numerator contains a further factor
$U$. An [independent pole test](../../../../../notes/reviews/2026-12-13-even.md)
checks that the denominator below is exact before the local moments. The three-term contraction reduces by
$$
 (vN)^h a+2h(vN)^{h-1}(vNa+3b)
 +2h(2h-2)(vN)^{h-2}vNb
 =(2h+1)(vN)^{h-1}(vNa+2hb).
$$

## Integrating the result

Include the square root of the core metric, the Gaussian factors and
the arm resistance factor $T_0^h$ from the layer measures. Up to the
cycle and chart sign and the ordinary prefactor from the table, the
remaining expression is
$$
 \frac{(2h+1)!!}{2^{h+2}}\,
 \frac{T_0(m-n)^{2h}(vN)^{h-1}(vNa+2hb)}
 {z^h U^{h+11/2}}
 \prod_{i=1}^{2h}x_i^{(2h+i-1)/2}u_i^{3/2}
 (1-u_i)^{(2h-i-1)/2}.
$$
For split paths also multiply by $-(1-u_{2h})/u_{2h}$.
This formula includes the full positive local Jacobians.
At $h=1$ the [recorded checks](controls.json) compare all
651,210 time and offset monomials with the earlier integer hashes.

For convergence consider $a$ at pole $11/2$ and $b$ at $13/2$,
including $T_0$ and the ordinary prefactor. There are 11,349 and
20,237 time power requests respectively before adding transfer factors.
All strict subset inequalities are checked. The 867 monomials
of $N$ in the 22 charts each use the complement of a spanning tree.
Thus each additional power inserts an integer power on four edges,
covering at least the cycle rank of every edge subset, and raises the
pole by one. This proves strict convergence for every term at every
depth. The same argument with the
[original current lift](../single.md#arbitrary-words-of-prescribed-directions)
applies to any finite current product.

The least additional power of each $x_i$ is $-h$, so even the first
lead exponent remains nonnegative. The least net difference power
is $h$. The [triangle and share moments](../../k4/base.md#integrating-the-remaining-arm-variables)
therefore apply termwise. Of the $2h$ beta factors
$\mathrm B(5/2,j/2)$ with $1\le j\le 2h$, exactly $h$ contribute
a factor of $\pi$. The split changes the last factor by $-1/3$
for a bare kernel. Integer powers from original currents preserve
the beta parities. The [odd-dimensional scalar formula](../../../../circuit-general/three-point-periods/README.md)
gives the remaining pair $\pi^2,\pi^4$.
All integrations are absolutely convergent. Balanced source frames
with zero first determinant follow by polynomial interpolation in
the original sources.

For common ordinary tails, $a$ has degree two in $z,v,w$. For
separate tails it has degree three with at least one power of $v$.
The polynomial $b$ contains only $zv^2$ or $zv^3$, respectively,
apart from times and ordinary fractions. These assertions follow
from the integer support check. Including the ordinary prefactor
gives source powers divisible by $c^{h+1}$ and of total degree
at most $h+3$ in $c,d$. Restoring the original determinant power
$2h+4$ proves the claimed quadratic form.

## Sign tests at arbitrary depth

In this section **nonzero** means that the integrated quantity is
nonzero as a polynomial in the external sources. The table gives
upper bounds on the least number of original current insertions
needed to obtain a nonzero polynomial. A zero in the table proves
nonvanishing of the bare kernel. All bounds allow repetitions of the
entering original arm edge.

| Labels | Odd $h$ | Even $h$ |
|---|---:|---:|
| 25, 29, 35, 41, 53 | 0 | 0 |
| 14, 37 | 0 | 1 |
| 20, 49 | 1 | 1 |
| 24, 32 | 1 | 0 |
| 28, 44 | 2 | 0 |
| 47 | 0 | 1 |

Use subscripts on $a,b$ for powers of $z,v,w$ respectively. Their
coefficients still depend on times and, in the distinct case, $r,s$.
[nonzero.py](nonzero.py) checks the signs below as integer polynomial
identities. For an ordinary square it uses the tensor product of the
degree-two Bernstein bases in each tail. A monomial $r^g$ has
Bernstein coefficients $\binom{i}{g}/\binom{2}{g}$ for
$i=0,1,2$. The [receipt](nonzero.json) counts positive monomials
after orienting the signs and clearing the denominator four. Thus a
nonempty certificate with all coefficients nonnegative proves strict
positivity throughout the open square.

### The quadratic coefficient in $d$

For the common placements 14, 37, 41, the coefficient $a_{002}$
is $N$ times a strictly negative polynomial on positive times.
For 41 the transfer $N$ is strictly negative as well.
For the separate placements 24, 25, 32, the coefficient $a_{012}$
has respective strict signs $-,+,-$. On 25 the transfer is positive.
Ignoring the nonzero overall sign and positive measures, the
$c^{h+1} d^2$ coefficient has factors
$$
 (m-n)^{h+2}
 \begin{cases}
 (r-s)^{h+2}N^h a_{002} &\text{common},\\
 N^h a_{012} &\text{separate}.
 \end{cases}
$$
Indeed $w$ supplies one $z$ for each $d$ and $b$ contributes no $d$.
This proves the bare assertions on the ordered triangle whenever
the indicated time sign is fixed, and on the split square when
also $h$ is even. A possibly sign-changing transfer raised to
an even power is positive off its zero set.

The entering transverse arm current is
$$
 Y_{0,x}=\frac{vN-T_0 z M_{00}}U.
$$
The diagonal cofactor $M_{00}$ is strictly positive. For common
placements at even $h$ take the $c^{h+2}d^2$ coefficient with one
such current. Only $vN$ contributes, making the power of $N$ even.
On the same split placements at odd $h$ instead take
$c^{h+1}d^2$ with one current. Only the term containing $z$
contributes, making the tail difference power even.
For separate placements 24 and 32 at odd $h$, one current and the
$c^{h+2}d^2$ coefficient suffice on the ordered triangle. On the
split square use the same coefficient with **two** currents.
Exactly the cross term contributes, increasing both odd powers by
one. All witnesses have strict sign away from null sets.

### Centered longitudinal offset

Set $d=-c/2$ and $Y=y+z/2$. At fixed $x_i,u_i$ reflect every lead
by $s_i\mapsto1-x_i-s_i$ and the two tails by
$(m,n)\mapsto(1-n,1-m)$. This preserves both domains and the measure,
fixes $z$ and sends $Y$ to $1-Y$. Hence every affine dependence
on $Y$ can be integrated by setting $Y=1/2$.

On separate placements $w=-cY$. For 25 and 35 take the
$c^{h+2}$ coefficient. Up to common sign and positive factors it is
$$
 (m-n)^{h+1} N^{h-1}
 \left(N(2a_{120}-a_{111})+4h b_{130}\right).
$$
In both placements $N>0$. The two summands inside parentheses
are both strictly negative on 25 and both strictly positive on 35.
This proves the assertions at every $h$ on the ordered triangle
and at odd $h$ on the split square. At even $h$ on 47, insert
$Y_{0,x}$ and take the same coefficient. There is no contribution
from $vN$ since $a_{210}=0$ and $w=-cY$. The other term makes the
tail difference power even.

On 41 and 53 put $D=r-s$. Then $v=cD$ and
$w=-zs-cDY$. At $c^{h+2}$ the affine coefficient after replacing
$Y$ by $1/2$ contains
$$
 a_{110}-a_{101}/2+s(a_{002}-a_{011})+2h b_{120}/N .
$$
All remaining dependence on the ordinary tails is $D^{h+1}$.
The mean of $s$ with this weight on $0<s<r<1$ is $1/(h+4)$.
Writing $C=2a_{110}-a_{101}$ and $S=a_{002}-a_{011}$, multiply
the displayed average by $2(h+4)$ to obtain
$$
 (h-1)C+(5C+2S)+4h(h+4)b_{120}/N .
$$
The three fixed polynomials $C,5C+2S,b_{120}/N$ have respectively
286, 319 and 75 strictly positive monomials with no negative
coefficient. The remaining factors have signs of
$N^h(m-n)^{h+1}$. This covers the missing odd $h$ on 53.

### Vanishing on 54

Exchange terminals 2 and 7, terminals 3 and 6, and the two vertices
of every layer. The sources are fixed, including the ordinary source
on $3\to6$ and both sources on the split final pair. The vertex
permutation has $2+k$ transpositions and therefore positive sign.
In each two-edge orbit the direction reversal factors multiply to one.
The only fixed reversed edges are the $k-1$ intermediate direct paths.
Thus the [original orientation rule](../../../../../notes/reviews/2026-12-13-six-loop-orbits.md)
gives negative sign. The same rule at every depth follows by changing
the integral cycle basis in the incidence sequence. The determinant
on cycles is the signed edge determinant divided by the determinant
on reduced vertices. The time permutation cancels the unsigned edge
permutation, the two holomorphic blocks square the cycle sign and
the Pfaffian supplies one more cycle sign. Hence the bare integral
is its own negative at every depth.

## Replay

Run in this directory with the dependencies of the six-loop calculation.

~~~sh
python -B replay.py
~~~

[The replay](replay.py) reconstructs all three exterior coefficients,
checks their powers and exact identities, compares both six-loop
tables, integrates the eight-loop table and checks all 22 polynomial
split exchanges at that order. A [direct check](direct.py) constructs
the 25 original times in each eight-loop graph. It eliminates the
sixteen holomorphic forms, evaluates the eight-row Pfaffian on the
remaining eight differentials and compares the signed density against
the formula above, including the full chart Jacobian and Gaussian
factor. [All 44 comparisons](direct.json) are at nonzero points.
The ranks on common and separate
placements are six and twelve respectively at eight loops. As in the
[six-loop argument](../single.md#arbitrary-words-of-prescribed-directions),
at eight loops every fixed balanced rational assignment with both
pair determinants nonzero already spans both channels at each
prescribed list of nonzero rational current directions.

For an individual depth pair, the first argument of
[values.py](values.py) is $h$ and the remaining arguments are
unsplit base labels. For example the following integrates both
25 and 29 at ten loops.

~~~sh
python -B values.py 3 25
~~~
