# Fixed edge indices on all tetrahedral R1 tensors

Take the [121 nonzero historical cases](first.json) with the
[conventions of the tensor proof](README.md). Use a common subset
of the sixteen original edge indices, numbered from zero, across
the entire family. Each slot has its own prescribed nonzero
direction, shared by all edge choices in that slot.

* At first order the three indices $0,4,7$ give full channel rank
  for every rational direction. Exactly **39 triples** do so.
* At first order the four indices $0,4,7,10$ give full rank even
  over the algebraic closure. Exactly **633 quadruples** do so.
* For all positive lengths, the eight indices $0,1,4,7,10,12,13,14$
  suffice with repetition, including over the algebraic closure
  for formal coefficients. Exactly **three sets of eight** give
  uniform first rank with pointwise constant padding in arbitrary
  directions. They are
  $$
    \{4,7,10,12,13,14\}\cup J,
           \qquad J\subset\{0,1,2\},\quad |J|=2 .
  $$
  No smaller set has this property.

In particular the rational periods on these eight indices span
$\mathbb Q+\mathbb Q\zeta(3)$ at every positive length with
arbitrary prescribed nonzero rational directions. We use the
[upper bound on all words](../transfer.md). For the eight-index
lower bound we require the stated mechanism. Other identities
among higher moments need not give pointwise constants.

## Proof and enumeration

Use the first moment matrices $A,B$ of the [tensor proof](README.md),
the bare pair $(a,b)$, original cycle matrix $C$ and tree
routing $y^0$. For a candidate set $E$ let $r$ be the rank of
$C_E$, the columns on $E$. Apply the two necessary conditions
$$
   r\ge3, \qquad
   \operatorname{rank}[C_E^{\mathsf T}\mid y_E^0]=r+3.
$$
Indeed the nonbare combination $bA-aB$ must have rank three on
$E$ and factors through $C_E^{\mathsf T}$. A combination of the
currents constant on the entire positive chart annihilates the
loop corrections, since the chord currents range over an open
set. Such combination vectors lie in $\ker C_E$, and the
constant values are obtained by applying them to $y_E^0$. They
must span three dimensions to pad in every direction.

The [enumeration](uniform.py) starts with all 12,870 eight-index
sets and applies these conditions in original case order. At
case 185 nine sets remain. At 221 only the three above remain
and all survive to the end. Both conditions are monotone under
enlargement. Any seven-index solution would yield nine distinct
eight-index solutions, proving the lower bound.

For each survivor and graph the script verifies directly that
$(bA-aB)_E$ has rank three. For any pencil member $uA+vB$
with $ua+vb\ne0$, taking the constant combinations gives
$ua+vb$ times the spanning constant vectors. For any other
projective pencil member use the rank-three check just made.
Thus each pencil member has rank three, hence there is no
nonzero direction on which a nontrivial channel functional
vanishes. Expand the constant combinations in each slot after
the first as in the tensor proof.

For the first-order questions, test each triple by asking
whether its homogeneous determinant has a rational root.
After cancelling content the code checks reductions to
prime fields, with integer factorization as a fallback. Each
successful determinant is irreducible, so also works in every
number field of degree prime to three. See the
[exceptional-field proof](../../../../notes/reviews/2026-12-13-cubic-fields.md)
for the geometry of the remaining directions. For each
quadruple, check the gcd of all nonzero cubic minors on the
finite chart and check the point at infinity separately.
These are necessary and sufficient tests by the pencil
criterion. They yield the stated counts after intersection
over the 121 graphs. There are exactly ten nested choices of
a successful triple, quadruple and eight-index set. All ten
start with $0,4,7$. Take either eight-index set containing
that triple and add any one of its remaining five indices
to the triple to obtain the intermediate quadruple.

Reproduce the [complete lists](uniform.json) here with

~~~sh
python3 -B uniform.py | cmp - uniform.json
~~~
