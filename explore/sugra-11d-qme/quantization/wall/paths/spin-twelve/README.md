# The two-spinor evaluation kernel at determinant twelve

Use the [formal evaluation kernel](../clifford.md) $K_S$ and
its differential $d_S$ at $60+h$ spatial derivatives with $h$
positive vector arguments. Work modulo $m-l\ge7$ with $m-l$ odd,
where $2m$ is Clifford degree and $l$ relative momentum order.
For a degree-twenty-nine error $E$ counting its two spinors, the
gauge degree is $27-h$. The result without incoming contacts is
$$
          (d_SE)_{h\le6}=0
          \quad\Longrightarrow\quad
          E_{h\le5}=(d_SY)_{h\le5},\qquad Y\in K_S^{28}.
 \tag{1}
$$

There is also a simultaneous version. Let $G$ be the
[four-to-two hexagon](../four-spin/constrained.md#contact-and-the-extra-tree)
on the constrained evaluation kernel $K^c$. Suppose
$$
 (d_SE)_{h\le5}=0,\qquad (d_SE)_6=-G_0 D_6,\qquad
                  \mathbb D_g D_6=0 ,
 \tag{2}
$$
with $D_6$ a constrained gauge cocycle of effective skew degree
seventeen at determinant eleven. Use the point and integration
hypotheses of the [four-spinor image comparison](../four-spin/triple.md#the-two-transport-images-before-projection),
and the [degree-seventeen bound](../four-spin/eleven-point.md)
on that image. Then one can make $E$ zero through five by
$$
 E\longmapsto E-d_SY-G C_5,\qquad
 D_6\longmapsto D_6-d_X C_5,
 \qquad \mathbb D_g C_5=0 .
 \tag{3}
$$
Here $C_5$ has five vector slots and the same effective gauge
degree as $D_6$. The second subtraction in $E$ includes both
$G_0 C_5$ at five and $G_1 C_5$ at six.
Indeed $d_SG+G\mathbb D=0$. In an accompanying pure equation
$dR=-BE$, take $R\mapsto R-BY$ with all vector components of
$B$ through the relevant order, since $BG=0$.
In (1) no change from a four-spinor coefficient is needed.

## The sixth equation

First consider the passive vector differential. It includes the
linear algebra, the bracket on strict fields of order at least
two, and only the linear action on the coefficient. The strict
excess is the sum of the orders minus the number of strict fields.
Nonlinear coefficient actions raise this excess. Linear invariance
is understood throughout. At fixed excess the passive cohomology
is the tensor of strict bracket cohomology with the exterior
cohomology of the linear traceless algebra, taking linear invariants
on the coefficient and strict slots. Equivalently split off the
invariant exterior forms on the linear slots. The remaining linear
summands have zero linear cohomology by complete reducibility.
This decomposition is compatible with gauge differential and strict
actions, which preserve the linear slots.

In degree six keep all passive boundaries and a representative
space for the following passive cohomology. Kill an equivariant
complement there and all higher vector degrees. This gives a
quotient complex, since the projections involve only the vector
slots. It does not enlarge passive cohomology in degree five.
The tests use only the following degree-six weights.

* On the quadratic row keep $160$ of $168$ weights. Drop those
  with $\lambda_1\le11,\ \lambda_2\ge5,\
  \lambda_1+\lambda_2\ge11$.
* In the higher strict rows retain the $85$ and $7$ target weights
  of the [marked product tests](first.md#the-higher-rows-at-five)
  at excess seven and nine. Take the entire bracket cohomology
  in each tested weight. The marked projection of a product is a
  necessary test on that cohomology.
* With a positive linear exterior factor retain strict degrees
  three and one on their quadratic rows.

For every retained weight the [enumeration](replay.py) checks
$\lambda_1>11$ or the simultaneous conditions
$$
       \lambda_1+\lambda_2+\lambda_3\le13,\qquad
       \lambda_2<5\ \text{or}\ \lambda_1+\lambda_2<11 .
$$
Thus the image of $G_0$ on degree-seventeen gauge cohomology
cannot meet any of them. Indeed its old complementary weight is
$\mu=(11-\lambda_5,\ldots,11-\lambda_1)$, with $\mu_1\le17$
since there are at most six negative vector indices. A negative
last row is impossible. Otherwise the three-row sum gives
$\mu_3+\mu_4+\mu_5\ge20$, and the four-spinor bound would require
$\mu_4\le6$ and $\mu_4+\mu_5\le11$.

For (2) remove also the passive boundary part of the image at
six. On gauge cohomology of the four-spinor coefficient choose
a primitive of the passive boundary projection at the least
remaining excess. Lift it by a gauge cocycle at five and apply
(3). The strict bracket and linear differential give exactly this
boundary at the given excess. The nonlinear action contributes
only at larger excess. Repeat at finite derivative weight. The
point comparison ensures that gauge classes and their images
can be used after integration. In particular the projection on
vector slots commutes with $G_0$ on the coefficients, on which it
adds one spatial determinant. This procedure needs no transport
closure of $D_6$ at seven. The remaining projected $G_0D_6$ is
a gauge boundary. Adjust the six-vector component of $E$ by a
gauge primitive to impose closure in the quotient. This auxiliary
six-vector adjustment does not enter (3), whose conclusion is
only through five. In (1) one starts with closure there.

## Calculation in the quotient

Use the [homogeneous lift and generator filtration](../spin-ten/comparison.md#the-generator-filtration).
The generator index is $l+|\lambda|/2-i$ for endpoint diagram
$\lambda$ and kernel resolution degree $i$. The gauge degree after
splitting is its offset from the following table plus the excess
path lengths and current degrees.

| Family | Offset | Preserved by insertion |
|---|---:|---|
| First | $17-m$ | $m-l$ |
| Second | $17+m$ | $m+l$ |
| Third | $33-m$ | $m-l$ |
| Free $m>8$ | $m$ | |

Later families start at thirty-three by the
[modification rule](../spin-kernel.md#resolving-the-covariants).
At fixed generator index use the filtration by cycle count.
The generator index eliminates fresh maps beyond the first order
and resolution terms beyond one Gram entry. In the cycle-graded
calculation a cap that would close one path is omitted.
The open factors and cyclic gauge cohomology therefore separate.
A further filtration of the open gauge problem by $i+l$ gives
splitting first and then linear joining and insertion. The
[family crossings](../spin-eleven/#resolution-families) leave
the first family and then the first two families as subcomplexes
for these tests. A deletion from the second family cannot raise
the third row from at most eighteen to nineteen. The only possible
equal-index insertion from the second into the third would have
to raise that row from sixteen to nineteen. Both fail.

The [first-family and free bounds](first.md), [second-family
calculation](second.md) and [third-family calculation](third.md)
give open-type bounds on this gauge cohomology. They suffice for
the transport test because each cycle-graded gauge coefficient
is a tensor of the actual open gauge cohomology with closed-form
currents. Filter the open coefficient by derivative degree,
leaving only its linear action and the full Lie derivatives on
the currents. The [current tests](first.md#current-action-on-the-quadratic-row)
remove all middle contributions through vector degree five.
For the third family the zero-vector constant-current restriction
is made on this same gauge cohomology, after the passive test.
We describe explicitly the possible degree-six interference in
lifting through the filtrations.

## Lifting at the last generator index

At the six-vector end the middle gauge degree is twenty-one.
In the retained later rows and the rows with linear exterior
factors there is no middle support. On the retained quadratic row
only $f=m-l=5$, with three two-form currents and open weights
$$
       (5,5,2,2,1),\qquad(5,4,3,2,2),\qquad(5,5,2,2,2)
 \tag{4}
$$
remains. The [record](replay.log) lists the corresponding marked
profiles. This is the first family at index $17-f=12$, the
smallest index. Indeed the free grades have $l+m\ge13$, and
all other families have larger index. Hence at every preceding
generator index all middle terms including those at six can be
removed. The same holds before the three-cycle step at index
twelve.

In that step remove the components through five by the transport
test. What remains at six is gauge closed at fixed cycle count.
Modulo gauge boundaries and passive vector boundaries the
representatives at excess six can be taken on the indicated
quadratic row. In fact at this excess every strict six-slot
cochain is on quadratics and the strict bracket has no outgoing
term of the same excess. Higher strict excesses of a lifted
passive boundary can be removed since the retained higher rows
have no middle support.

The open gauge degree in (4) is fifteen. In resolution degree
$t$ its open spatial size, including relative momentum, is at
least $15+t+l$ by positivity of gauge jets. At the size-fifteen
weight all open jets are first jets and $t=l=0$.
At size sixteen, $t+l\le1$. The only operation that can increase
cycle count is a linear cap on a single path, from $t=1,l=0$.
In that term all sixteen open letters are first jets. A surviving
new current is therefore constant. More explicitly, the
$k$-letter closed cyclic symbol on first jets has spatial size
$k$, so in cyclic cohomology it contributes only the constant
two- or four-form. There is no higher-cycle error from this
operation on the open component of size fifteen.

Subtract the remaining six-vector representatives temporarily.
At four cycles the sole resulting error at six is in the
constant-current subspace just described. In taking this
cycle-graded step quotient at six, on the retained quadratic
cohomology, by the span of products containing a constant cyclic
factor. One can take the preimage of this quotient by splitting
the cyclic gauge complex into representatives and contractible
pairs. The constant subspace tensored with the other gauge
factors injects on gauge cohomology by the tensor product
calculation and exact permutation projection. This produces no
additional degree-twenty-one classes. The passive boundary
summands in the vector slots are left intact. The only
degree-five calculation affected is the four-current test,
where a strip of length two going to length one was explicitly
omitted. Thus one can again remove the terms through five.
At larger cycle counts there is no degree-twenty-one support
on the retained vector rows. The possible constant-factor error
at four cycles does not re-enter: it has $t=l=0$ and its open
component has only first jets. In particular one may discard the
six-vector term at this final step when passing back to the
original cochain through five.

All lifts of primitives from associated terms can be chosen
linear-equivariantly. The finite generator and cycle filtrations,
followed by the augmentation of the resolution, give (1) and
(3). Neither statement constructs an incoming four-spinor
cocycle when the raw equation has a nonclosed source.

## Replay

Use Python 3.11 or newer, NumPy, python-flint and a C++20
compiler. The first command checks the arithmetic in the saved
record. The second reconstructs it in a temporary directory,
including the rational quadratic products.

~~~sh
python3 -IB replay.py --check
python3 -IB replay.py
python3 -IB ambient.py | cmp - ambient.log
~~~
