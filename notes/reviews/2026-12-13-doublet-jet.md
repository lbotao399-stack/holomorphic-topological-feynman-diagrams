# A sharp dressing power for two colors

I checked the [regular slice argument and its replay](../../explore/twisted-holography-N4/annular-handle/unmarked/regular-jet.md).
In particular the contraction in its equation (3) reverses the
commutator with the sign $(-1)^{1+|T|}$, and the pole accounting
for an order-$j$ marked step uses at most $j$ derivatives on the
right input at the root. A single derivative of the whole list of
generators on that input costs only one by the implicit change of
coordinates. The weight count gives the stated two bounds. The
last denominator in that proof is removed by the common rank-one
limit of the scaled spectral idempotents. The sharp example at
level zero is regular in every chosen generator by Lagrange
interpolation, with pole coefficient
$(-1)^{W-2}(W-2)!/(2R(c)^2)$.

Here is a further argument for both the traceless and full
**two-color** complex. It gives the exact least exponent for the
following selected set at every positive weight $W$,
$$
                             L=W-1.
$$
This applies also to arbitrary mixed normal counts. As in the
linked calculation, this is a statement in the perturbative marked
ring over polynomial loop coefficients, also after algebraic
extension to the Laurent series field.

Use its generators with the following equivariant convention.
For a differentiated ghost of order $\alpha=(i,j)$, average the two
allowed choices of singled-out derivative axis with weights
$i/(i+j),j/(i+j)$, omitting the zero-weight choices. This is
complete symmetrization of its tangent indices. The proof of the
regular slice argument works unchanged for this list: the leading
term on the diagonal is the same, the normal counts are preserved
and each generator is a linear combination of single gravitons.
No change to the sharp lower-bound example is needed.

## The only terms requiring a further argument

First take traceless matrices. Denote the undifferentiated first
scalar by $A$. As in the linked proof write $W$ for the number
of tangent derivatives plus the two odd-coordinate counts
$\theta_2,\theta_3$, and $k$ for the smaller of the two counts.
Let $r$ count positive letters, those other than $A$. Write $g'$
for the number of letters without the first odd index. The
supercharge raises $g'$ by one, a primitive lowers it by one,
and marked products add it. Indeed at order $j$ the differential
changes the length by $1-j$ and the first odd count by $-j$.
The product changes both corresponding totals by $-j$.

Use $L=W-1$ in the same downward induction. After the linear
terms are removed the estimate for a contribution from a term
with initial counts $r_0,k_0$ is
$$
                   -2W+2-r_0+k_0-k .
$$
Since $r_0\ge k_0$, all steps at $k\ge1$ still satisfy the
sufficient bound $-2W+1$. At $k=0$ only the terms originating
at $r_0=k_0\ge2$ need further work. Every positive letter of
such a term uses both odd indices 2 and 3. Thus at this last
step both those counts are zero, and the only possible positive
letters are derivatives of $A$ and of the ghost.

The estimates can be tracked linearly through these operations.
In particular the primitive instruction on the slice is a fixed
linear map obtained by iterating the off-diagonal contraction on
successive letter counts. Use this linear map on the **sum** of
the terms at a given level. Only this sum, after the graviton
subtraction, is required to be closed and have zero Cartan
restriction. Bounds and representation types of each input are
preserved under the individual linear operations. The evaluation
of the polynomial in generators by marked products, the extension
by traces and the one-letter subtraction are linear as well.
When needed, one can choose the cycles of color indices for each
ordered color monomial before contracting tangent indices.
Equivalently symmetrize over permutations of equal letter types
with their exterior signs. All these operations commute with the
tangent group $SL_2$.

## Excluding a last pole of the polynomial in generators

Label an irreducible tangent representation by its highest
weight $m$, so its model is $\operatorname{Sym}^m E$ on the
two-dimensional tangent representation $E$. In particular the
tensor product of $s$ tangent copies only has weights at most
$s$ in this convention. All the operations in the descent are
equivariant: in the angular formulas each contracted spin pair
uses the invariant determinant, and all derivative transfers
are linear with the same coefficients in each axis. The
equivariant ghost convention above ensures the inverse change
of variables has this property too.

At $k=0$ a contribution from $r_0=k_0\ge2$ can therefore
use only irreducibles of highest weight at most
$$
                       W-2k_0\le W-4 .                         \tag{1}
$$
In the chosen base, a coefficient of a monomial of $s$ positive
generators has pole exponent at most $-2W+2+2s$ in the eigenvalue
difference $V=\lambda_1-\lambda_2$. Thus only $s=W$ could have
a pole. At that count every generator has weight one. Since both
remaining odd counts are zero and there are two traceless colors,
these generators consist of one even tangent doublet and one
odd tangent doublet, the traces against $A$ of the first derivatives
of $A$ and of the ghost. In degree $W$ they contribute
$$
                 \operatorname{Sym}^{W-c}E\otimes\Lambda^c E,
                 \qquad 0\le c\le2.
$$
The least possible highest weight is $W-2$. This excludes (1).
In particular the polynomial in generators is regular. Its
marked lift still obeys the cost bound of the regular slice
argument.

## A primitive at the nilpotent matrix

For a primitive of cost $-2W+3$, extension to the original
matrices leaves at most $V^{-(3-2(W-r))}$ in the denominator.
For $r<W$ the possible single inverse is removed by permutation
averaging. At $r=W$ a single power of $\Delta=V^2$ can remain
after that averaging. It suffices to remove the residue, by
which we mean the value of $\Delta$ times this primitive on
the nonzero nilpotent orbit. The discriminant $2\operatorname{Tr}(A^2)$
is an irreducible quadratic on traceless two-by-two matrices,
and that orbit is dense in its zero locus.

Take $A$ equal to the matrix unit $E_{12}$. In extending the
slice expression use the scaled idempotents
$V E_\pm=V I/2\pm A$. After multiplication by $\Delta$ only
the degree-one coefficient in $V$ above the possible $V^{-1}$
matters. A contribution from differentiating a scalar coefficient
uses $A$ at every idempotent position. Each trace then factors
into one-letter traces by $A M A=\operatorname{Tr}(A M)A$.
This again gives only the even and odd doublets of the preceding
argument, so it vanishes by (1).

There remains at most one occurrence of $I/2$ instead of
$A$. For any two traceless letters $M,N$, in their given order,
$$
      2\operatorname{Tr}(A M N)
       =M_{21}(N_{11}-N_{22})-(M_{11}-M_{22})N_{21}.
$$
Consequently all but one of the tangent letters can still be
taken from the two ordinary doublets. There is one additional
doublet. The least possible highest weight with this extra copy
is $W-4$, since tensoring with $E$ lowers the previous minimum
by at most one. This excludes $k_0\ge3$ in (1). It also covers
the one-letter subtraction, which uses only single traces.

For $k_0=2$ the input has $g'\le2$, so the primitive has at
most one ghost letter. Write $C_i=\partial_i Z_{\varnothing}$
for the derivative of the normalized ghost and $A_i=\partial_i A$,
with $i=x,y$. Use the even pair $X_i=\operatorname{Tr}(A A_i)$,
the odd pair $Z_i=\operatorname{Tr}(A C_i)$, and the exceptional
even pair $D_i=(A_i)_{11}-(A_i)_{22}$. A term without a ghost
or with the exceptional pair on the ghost has least highest
weight $W-2$. Thus the only possible residue uses $W-2$
copies of $X$, one $Z$, and one $D$. In this tensor product
the weight $W-4$ occurs once and all other highest weights
are larger. For pairs write $[X,Z]=X_xZ_y-X_yZ_x$.
The residue must have the form
$$
                      P(X)[X,D][X,Z]                          \tag{2}
$$
for a homogeneous polynomial of degree $W-4$. Indeed the
display gives an injective copy of that representation.

There is an invariant primitive correction. Define the polynomial
$T=\operatorname{Tr}(A(A_x A_y-A_y A_x))$, equal to $[X,D]$
at the chosen nilpotent. On first derivatives in this relative
calculation $Q_0 A_i=C_i A-A C_i$, $Q_0 C_i=0$ and
$Q_0 X_i=0$. Thus $Q_0D_i=-2Z_i$ at $E_{12}$ and
$$
                          Q_0(T^2)=-4T[X,Z].
$$
Add $Q_0(P(X)T^2/(4\Delta))$ to the provisional primitive.
The variation of the primitive is unchanged, and its residue
is canceled by the last identity, first at $E_{12}$ and then
on the entire orbit by invariance. After clearing the one
denominator this gives a polynomial relative primitive.
There are no positive quantum steps left at this level. This
finishes the proof for traceless matrices.

## Adding the center

For full matrices, split off the scalar identity component of
each letter. All variations of central jets are zero. Every
nontrivial interaction commutator involving a central input or
a central endpoint vanishes. Hence on ordinary cochains the
central letters pass untouched through every fan. One can work
coefficientwise in the free central superalgebra; invariance
imposes exactly the traceless condition on each coefficient.
Multiplication by a cycle involving only the center is ordinary
also under the marked product, since every positive graph
requires a physical contraction at that insertion.

The central letters are supplied by the power-one traces and
their derivatives. The traceless quadratic generators are the
full quadratic generators minus the corresponding products of
central traces with their scalar normalization, by the
two-by-two trace splitting. All such central products are
ordinary marked products. The discriminant is unchanged by the
central translation of $A$. Applying the preceding proof to
each traceless coefficient of weight at most $W$ and restoring
the central factors proves the same bound. The lower-bound
example of the linked regular slice proof applies in both cases.

## Checks

The [replay](2026-12-13-doublet-jet.py) verifies the scaled
trace identities and performs the polynomial division of
$Q_0(T^2)+4T[X,Z]$ by $\Delta$ with arbitrary traceless entries.
Only one odd variation occurs, so one may compare its coefficients
as commuting variables. It also checks the 750 ordinary and
one-exceptional weight bounds through $W=128$ and the multiplicity
of the last possible irreducible.

~~~sh
python3 -B 2026-12-13-doublet-jet.py | cmp - 2026-12-13-doublet-jet.json
~~~
