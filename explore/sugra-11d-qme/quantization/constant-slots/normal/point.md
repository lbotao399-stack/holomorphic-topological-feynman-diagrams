# The normal transport groups

The three normal variables carry their fixed volume. Write $X$ for the
odd divergence-free field and $W$ for a labelled divergence-free field
with the adjoint action. These are the normal fields in the
[eleven-constant test](README.md). Let $\mathfrak n$ be the strict
divergence-free algebra of Taylor orders at least two and $\mathfrak s$
the full algebra in three variables. Give a coordinate of Taylor order
$m$ weight $m-1$. The point calculations will use
$$
 H^h\left(\mathfrak n,(\mathfrak s^*)^{\otimes r}\right).
$$
Duals are Taylor coordinates, with only finite sums at each weight.
The graded components of this group have **no** highest weight with
first part in $[11,14]$ for $h+r\le4$ and $r\le3$. The upper endpoint
can be increased to $15$ for $h+r\le1$. Here the action on spatial
labels is chosen so that derivative symbols transform in the defining
representation $E$ and vector coordinate functions in its dual.

## A calculation keeping the final argument separate

Write $L_m$ for the divergence-free homogeneous vector fields of order
$m$. Their dual character is
$$
    [L_m^*]=[\operatorname{Sym}^m E\otimes E^*]
                                  -[\operatorname{Sym}^{m-1} E],
$$
with the second term absent at zero. For any given highest weight of
the point complex with $r\ge1$, filter by weight $s$ on all but the
last labelled input. The bracket on the preceding inputs preserves $s$.
A bracket with the last input raises $s$ by the positive weight of the
inserted strict field. On the preserving page, a contribution in the
middle degree must therefore occur in
$$
 H^h\left(\mathfrak n,(\mathfrak s^*)^{\otimes(r-1)}\right)_s
                              \otimes L_m^* .
$$
The same argument works when the last field has orders at least two,
using $\mathfrak n^*$ instead. If the first part of the target is at
most $b$, the preceding first part is at most $b+1$. Indeed tensor
first by $E^*$, then add a horizontal strip. For preceding weight
$\nu$, interlacing bounds $m\le b+1-\nu_3$. These rules even allow
negative parts of $\nu$.

At fixed total weight this is a finite filtration. From the list of
possible preceding weights keep their products with $L_m^*$ by the
Pieri rule. It suffices at each product weight to test the quotient
$s\le S$ whenever $S$ bounds the preceding possible weights $s$. The
remaining subcomplex has zero cohomology in the middle degree by
the filtration. This quotient uses **all** profiles in the tested
weights through $S$, including those contributing to the incoming and
outgoing maps. There is no restriction on either neighbor having
cohomology above $S$.

For $r=0$, use [Euler marking](../../odd/quartic/coadjoint.md#a-marked-vector).
Restriction to the last input is a map
$H^h(\mathfrak n)\to H^{h-1}(\mathfrak n,\mathfrak n^*)$.
Cup product with the Euler derivation and pairing is multiplication
by total weight, positive in degrees $h>0$. This gives an injection.
The constant group is trivial as a representation and degree one has
just $L_2^*$. Indeed bracketing $L_2$ with $L_m$ hits $L_{m+1}$
by irreducibility and the nonzero bracket of $x^2\partial_y$ with
$y^m\partial_z$, for three coordinates $x,y,z$.

Apply the test with last order at least two for degrees two, three,
four, in this order. Use the resulting upper lists for unrestricted
labelled fields, adding one field at a time. The [transcript](normal.log)
gives the ranks in every stage. The first two upper lists for strict
degree two and three have weights at most two and five respectively.
In particular they are valid through the needed preceding first parts
sixteen and fifteen. The terminal exact ranks are
$$
\begin{array}{c|r|r|r|r|r}
 (h,r)&S&\text{types}&\text{middle}&\text{incoming}&\text{outgoing}\\\hline
 (4,0)&6&188&49312&8956&40356\\
 (3,1)&6&188&49312&8956&40356\\
 (2,2)&4&120&46468&7396&39072\\
 (1,3)&1&80&10072&1528&8544\\
 (0,3)&0&20&352&0&352
\end{array}
$$
The first row uses its marked test. Multiple rows may share tested
weights. The intermediate nonzero remainders are upper bounds only.

## Exact ranks of the two maps

In each profile fix the Taylor orders, sorting only the strict orders.
A group of equal strict orders gives an exterior power of $L_m^*$.
The [character calculation](normal.py) uses the cycle expansion of
this power. For a cycle of size $d$ multiply the weights in the
character by $d$. A permutation with $c$ cycles in an exterior power
of order $l$ has sign $(-1)^{l-c}$ and each cycle type has the usual
reciprocal centralizer weight. Multiply by the Weyl numerator, i.e.
start with the shifted weight $(2,1,0)$, discard ties and sort with
sign after every symmetric-character multiplication. Remove the
shift at the end. Append independent single factors by the displayed
character and Pieri. Repeated orders on labelled arguments never
receive an exterior projection.

For the [rank calculation](normal.cpp), let $p_i$ be momentum and
$u_i$ vector polarization, $p_i(u_i)=0$ individually. Use leading
minors of the $p_i$ for the positive weight and trailing minors in
reverse row order of the $u_i$ for the reversed negative weight.
Supply each remaining vector by an evaluation on another momentum.
Keep the prescribed orders and alternate the equal strict orders.
These are genuine highest vectors. Full-rank evaluations select a
basis separately in every profile. For the differential on an output
profile, merge slots $i<j$ with $i$ strict, in zero-based order,
using the wave
$$
        p_i+t p_j,\qquad -p_i(u_j)u_i+t\,p_j(u_i)u_j .
$$
Take the coefficient of $t$ to the power of the output order at $j$.
The input order on the merged slot is the sum of the two output orders
minus one. This is the bracket of exponential waves followed by the
Taylor projections. Use sign $(-1)^{i+j}$ and the parity of the
permutation from the bracket-first list to the required order. In a
merge with a labelled slot this puts the bracket in precisely that
labelled position. There are no merges of two labelled slots.

The sampling chooses integer momenta and builds perpendicular vectors
by two free coefficients, so every test lifts. All arithmetic uses
residues at primes $1009,1013$. The largest minor recursion sums three
products, a polynomial update sums two and an accumulated bracket
evaluation uses at most $10\cdot 6$ reduced terms. All are within
signed 32-bit range. The two ranks are lower bounds in characteristic
zero. Equality of their sum with the independently calculated dimension
at each required type proves exactness. Any missed rank at an
intermediate weight only enlarges the retained list.

## Integrated coefficients

For the following reduction use positive vector jets (including
linear fields) and $r$ labelled $W$ slots with arbitrary derivatives.
Take the quotient by total normal derivatives. Write $h$ for vector
degree and $d$ for the normal determinant exponent. The normal
differential is transport
$$
           d_0X=-[X,X]/2,\qquad d_0W=-[X,W].
$$
Extra fixed tensors do not transform under this differential.
In cohomology only a normal determinant can occur in the active
fields and $W$ together. In fact insertion of a traceless linear
field is well defined on positive vector jets modulo total derivatives
and its commutator with transport is the infinitesimal linear action.
Thus nontrivial $SL_3$ types vanish on cohomology. The same insertion
works after the integration by parts below.

Eliminate one labelled slot with momentum ring $P$. Its coordinate
module is $L=(P\otimes E^*)/\langle p\rangle$. Koszul exactness gives
$$
 0\to L\xrightarrow{p\wedge}P\otimes\Lambda^2 E^*
 \xrightarrow{p\wedge}P\otimes\Lambda^3E^*
 \to\Lambda^3 E^*\to0.
$$
These are maps of transport coefficients. Contract a vector into
the normal volume to write it as a closed two-form, use a potential
and then its scalar gauge parameter, retaining the determinant twist.
The exterior derivative commutes with transport. After tensoring the
other slots and imposing total momentum the sequences remain exact
in these weights. For details, before imposing total momentum each
full $W$ slot has a linear resolution generated in degree zero and
each positive $X$ slot has one generated in degree one. The latter
follows by truncating the former. Other than the origin the total
momentum sequence is regular by eliminating any nonzero slot.
Equivalently, compute possible positive Koszul homology by taking the
tensor of the slot resolutions over the balanced base. It is
supported at the origin. In homological index $i$ the free shifts
are $h+i$ including the other positive slots, and the same estimate
with a fixed shift at most two covers the displayed three terms.
For $l$ independent slots before balancing the resolution length
is at most $2l+1$, including a possible constant module.
Taking local cohomology over the balanced base bounds every
origin-supported positive homology degree by
$h+2+2l+1-3(l-1)\le h+6$. Indeed the free terms have local
cohomology only in the top degree. On taking homology first the
negative cohomological degrees of the resolution are supported at
the origin, with no incoming or outgoing differential to other
degrees on this local-cohomology page. The same estimate applies
to the image ideal of the last map, a single truncated free factor.
Here the momentum degree on the full slots is $3d+h+r$ and $d\ge11$.
This proves the required exactness even at small arity.

Eliminate derivatives of a free slot by integration by parts.
The resulting point coefficient transforms just by the Jacobian
on its index tensor, since undifferentiated transport is a total
derivative. The two long exact sequences reduce the integrated test to
$$
\begin{array}{c|c|c|c}
 \text{complex}&\text{degree}&\text{other }W&\text{additional tensor}\\\hline
 \text{point}&h&r-1&\Lambda^2 E^*\\
 \text{point}&h-1&r-1&\Lambda^3 E^*\\
 \text{integrated}&h-2&r-1&\Lambda^3 E^*
\end{array}
$$
The last line is the same test at $d+1$. With no $W$ remaining only
degrees at most one are needed, zero by momentum balance and weight.

At a point first take strict cohomology and then linear cohomology.
The linear Lie algebra $\mathfrak{sl}_3$ has trivial-coefficient
generators in degrees three and five. Up to degree four only
strict degrees $h,h-3$ can contribute to degree $h$. In either
strict degree freeze up to two of the remaining $W$ by Taylor order.
The strict action lowers this order, so the preserving differential
acts just on the other fields. The frozen tensor has at most two
horizontal momentum strips together with one dual label per strip
and the indicated extra tensor. Its third part is at most zero.
Its first part from below is unrestricted, but the third is at least
$-b-1$ for $b\le2$ strips. Consequently the complementary first
part required of the strict cohomology is between $d$ and $d+b+1$.
The bounds at the start of this note apply in the ranges below.

## Horizontal degrees used in the eleven-constant calculation

Write $e=0,1$ for the extra linear label count, $g\le e$ for its
mixed component and $k=0,1,2$ for the number of plane Hamiltonians.
The three tests use
$$
\begin{array}{c|ccc}
       &\text{normal slots }n& W\text{ slots }r&\text{extra normal vector }b\\\hline
 \text{defect}&7-e-k&2&0\\
 \text{one }W\text{ replaced by }[b,X]&6-k&1&1\\
 \text{one }X\text{ replaced by }W&6-k&3&0
\end{array}
$$
Use $e=g=0$ in the last two rows, and let $\epsilon$ be the entry
zero or one in the last column. The normal determinant exponent
before removing the mixed component and the possible argument $b$
is eleven. At shear degree $j$, the shear cochain contributes $j$
dual normal labels and $j$ ordinary plane labels. Thus the active
normal weight is $33+j+\epsilon-g$. Only multiples of three need
testing by the linear insertion, with $3d=33+j+\epsilon-g$.

To see all ordinary transport tests at that degree, eliminate the
horizontal momentum of one labelled $W$ by balance. This convention
commutes with merging an $X$ into the designated $W$. Filter by the
number $t$ of other $X$ slots carrying positive horizontal momentum
degree. The number cannot decrease. At unchanged number each such
slot acts as a labelled adjoint field. In fact, in a bracket splitting
one horizontally differentiated slot, either all its horizontal
derivatives go to one vector or the number increases. The same
calculation for a labelled slot leaves the action by vectors with
no horizontal derivatives. On the preserving page the sum over
each assignment is therefore the normal transport test above,
with $r+t$ labelled fields and $h=n-r-j-t$ unmarked vectors. The
latter have positive normal order. Fixed horizontal derivatives
and slot symmetries give summands of the ordered calculation.

The available horizontal degree is $4+2k+g-j$. Thus
$$
  0\le j\le4,\qquad
  0\le t\le\min(n-r-j,4+2k+g-j).
$$
For $j=0$ at least two independent plane momenta are required, so
$r-1+t+k\ge2$. This holds also in the mixed projection because
the second row of the required horizontal shape is positive.
The [shear calculation](shear.md) explains the degree bound $j\le4$.
The function named width in the replay checks the resulting point
ranges recursively. The remaining active coefficient count is at
most three and its sum with strict degree at most four, with first
parts exactly within the bounds already proved.

Run both checks here with Python 3.10 or later and a C++20 compiler.

~~~sh
python3 -IB normal.py --prime 1009 | cmp - normal.log
python3 -IB normal.py --prime 1013 | cmp - normal.log
~~~
