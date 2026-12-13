# The cubic connecting map and a regular fourth column

At physical rank two the first nonlinear relation in the determinant
resolution involves **three** ordinary edges. In a fixed rational basis
its coefficient is \(-90\) for three auxiliary flavours and \(-180\)
for four. In this labelled one-sided complex a term with three inverse
entries cannot supply that relation. Four inverse entries suffice, in
a combination regular after multiplication by \(\det(m)^2\).

At four auxiliary flavours the four required linear maps also have full
multiplicity. Consequently the level-36 source has a one-sided polynomial
representative **through the fourth column** at four flavours. This is a
construction from the original differential. It neither evaluates the
coefficient of the nonlinear relation on this particular physical source
nor supplies its expanded fourth column. The three-flavour linear maps
have an exceptional zero described below.

## Multiplicity calculation

Use the [labelled endpoint spaces](two-inverse-bound.md), including the
ordinary edges. Rows label source slots and columns label target slots.
An edge permutation \(\sigma\) sends a row to its target column.
A column permutation \(c\) and a row permutation \(r\) send it to
\(c\sigma r^{-1}\). The row action includes the sign of reordering
the antifield marks.

For fixed irreducible column and row representations write their matrices
as \(P\) and \(S\), respectively. The symmetric group representations
are self-dual. Count multiplicities by taking tensors invariant under
the two independent permutation actions, with the column tensor index
first. In the diagram basis put the two tensor indices into a matrix.
The coefficient for wiring \(\sigma\) at fixed marks is \(P(\sigma)A\),
where \(A\) is the coefficient for the identity wiring. In the canonical
mark order (all antifields, then all inverse marks, then all ordinary
edges) this matrix obeys

\[
P(r) A S(r)^t=\epsilon_h(r)A
\]

for every permutation preserving the marks. Here \(\epsilon_h\) is the
sign on the antifield positions. Adjacent transpositions within each
group suffice. For an arbitrary mark order use the order-preserving
relabeling within each group, acting on both matrix indices.
These equations and their converse follow by transporting the identity
wiring. They give all multiplicity coordinates. The script takes the
rational nullspace in row-major order with the free coordinates set
successively to the standard basis vectors.

For each possible incoming antifield at a target edge, reorder the source
marks as above. At the identity target the incoming wirings are the identity
and the transpositions in the [endpoint rule](../README.md).
The two factors acting on the left are
\(kI-\sum P((ij))\) over the other active rows and
\(2I+\sum P((ij))\) over the inverse rows, respectively. The antifield
sign counts earlier source antifields. This gives the matrices
\(d_x,d_y\) of [the implementation](fourth_column.py).
The change of basis is verified in every tensor coordinate.

## The eight-slot rectangle

For the partition \((2,2,2,2)\) use the sign twist of the two-row
representation \((4,4)\). The latter is the invariant part of eight
two-dimensional tensor factors for the special linear group, by
Schur–Weyl duality. The hook formula gives dimension 14.
The fourteen noncrossing products of alternating two-index tensors are
independent on the 70 assignments with four indices of each kind.
The code checks this rank and verifies each signed transposition on all
70 assignments. The rectangle is used on both sides.

In the four-antifield spaces at inverse degrees four, three and two
the respective multiplicity dimensions are 1, 1 and 2.
The \(d_y\) ranks are 0, 1 and 2. Start with coefficient one at degree
four. In descending order solve the two equations

\[
d_y C_{4,3}=-d_x C_{4,4},\qquad
d_y C_{4,2}=-d_x C_{4,3}.
\]

The second index denotes inverse degree. Direct matrix multiplication gives

| Auxiliary flavours | \(C_{4,3}\) | \(C_{4,2}\) | \(d_x C_{4,2}\) |
|---:|---:|---:|---:|
| 3 | \(-5/2\) | \((25/4,10)\) | \((-40,-80,-90)\) |
| 4 | \(-3\) | \((9,15)\) | \((-75,-150,-180)\) |

Each output lies in the kernel of the next \(d_y\), of dimension
\(3-1=2\). The incoming image at this point is spanned by
\((-1,-2,0)\). Thus the last coordinate detects the nonzero class in
this basis. Its numerical value depends on the normalization. Three
ordinary edges were introduced by the three applications of \(d_x\).

If the degree-four input were absent, injectivity at inverse degree three
would force the degree-three term to vanish, and then likewise at degree
two. A term with at most one inverse can contribute only the displayed
incoming boundary at degree two. This proves the necessity assertion in
the labelled formal one-sided calculation.

### Polynomial regularity

For every four-antifield coefficient at inverse degree three, the sum
of \(1+P((ij))\) over the three inverse pairs acts as 3.
At inverse degree four the sum over the three perfect matchings of the
product of the two pair factors acts as 6. Both identities are checked
on the complete one-dimensional multiplicity spaces. To read them at
a general wiring, swapping targets at two inverse rows changes
\(\sigma\) to \(\sigma(ij)\). Factoring out \(P(\sigma)\) gives the
same pair factors. A change of mark order conjugates each inverse-row
transposition by the corresponding relabelling, proving the identities
for every mark order.

Each such symmetrization makes the corresponding two inverse entries
an alternating minor, because the endpoints on the target side are odd.
For a pair of row indices and a pair of column indices, the minor of
\(m^{-1}\) equals the signed complementary minor of \(m\), with the
two index sets interchanged, divided by \(\det m\). This follows by
taking the exterior square of the inverse and pairing complementary
exterior powers. At degree three there is one pair and one single entry,
and at degree four there are two pairs. Both forms therefore require
only \(\det(m)^2\). This calculation takes place in the formal empty
meson algebra and yields a polynomial there.

## Generation of the fourth-column relations

In the degree-three syzygies of the **ideal** of three-row minors,
[Raicu–Weyman, (1.6) and Theorem 3.1](https://arxiv.org/pdf/1411.0151)
give two internal degrees. The first is six, from three attached boxes
in the linear strand. Each partition is a hook
\((6-a,1^a)\), realized as the exterior power \(a\) of the
five-dimensional sum-zero representation. The second internal degree
is eight, from the next rectangle with no attached boxes.
The latter contributes one copy of the pair of rectangles just computed.
It cannot come from multiplying a linear generator by two ordinary edges.
Each linear pair has a partition of width at least three on one side,
which cannot be contained in a rectangle of width two.

At six slots the script computes the rank of \(d_x\) on the kernel of
\(d_y\) at four antifields and two inverse entries, modulo the image
of \(d_y\) from four antifields and one inverse entry. The full
multiplicities are

| Column exterior power | Row exterior power | Labelled dimension | Rank at three flavours | Rank at four flavours |
|---:|---:|---:|---:|---:|
| 2 | 5 | 10 | 0 | 1 |
| 5 | 2 | 10 | 1 | 1 |
| 3 | 4 | 50 | 1 | 1 |
| 4 | 3 | 50 | 1 | 1 |

At three flavours the first output is exactly the incoming vector
\((-1,-2)\). This leaves a gap in this one-sided construction.
The result does not decide if that component occurs for the particular
level-36 residual or obstructs a lift in the full relative model.

At four flavours the [previous ranks](two-inverse-bound.md) six and
28 are independently recomputed. The signed four-path images still
give minor relations. To start the physical construction, use the
same factorization as in the first-column archive. The coefficients
of the alternating three-path primitive change from
\((1/3,-1/6,1/30)\) to \((1/4,-1/10,1/60)\).
Equivalently multiply the first-column coefficients by
\(3/4,3/5,1/2\) at inverse degrees zero, one and two. Each primitive's
full endpoint is unchanged at the new flavour number. Apply the
second- and third-column construction with the four-flavour maps.
The lower local ranks depend only on physical rank.

For \(-Q C_3\), its highest inverse degree is two. The corresponding
three-antifield class is in the kernel of the preceding linear map by
endpoint closure. At four flavours the six-slot outputs and the
eight-slot cubic output exhaust the minimal generators of this kernel.
Use ordinary edges for their polynomial coefficients, with the same
diagonal specialization and signed polarization as in the preceding
proof. Subtract their lifted endpoints. The remaining highest part is a
\(d_y\)-boundary. Eliminate it and the lower degrees by the previous
local ranks, giving a regular fourth column. No higher-column comparison
is used in this step.

Run `python fourth_column.py` with SymPy installed.
The [receipt](fourth-column.json) records the actual matrices,
correction vectors and ranks at both flavour numbers.
