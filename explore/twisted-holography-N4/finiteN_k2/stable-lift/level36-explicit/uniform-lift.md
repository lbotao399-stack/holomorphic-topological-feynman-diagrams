# A one-sided lift with nine auxiliary flavours and at most six inverse entries

**Theorem.** Fix physical rank two. A homogeneous boundary cycle of
letter length \(s_0\) in a charge sector of maximum length \(L\)
has a one-sided lift whenever the auxiliary flavour number satisfies
\(k\ge\max(1,L-s_0)\). At antifield degree \(j\ge1\) it is enough to
use \(2\lfloor\sqrt j\rfloor\) inverse empty-meson entries. The inverse
entries can be grouped into at most two complementary minors, so
multiplication by the determinant vacuum makes every group polynomial.
All assertions concern the tree-level operators.

The level-36 seed has \(s_0=9\) and \(L=18\). Its nine-flavour column
bounds, in order from zero through nine, are

\[
0,\quad 2,2,2,\quad 4,4,4,4,4,\quad 6.
\]

The unnormalized integral is
\(9!\,10!\,O_1=1316818944000\,O_1\). This gives a smaller one-sided
construction than the [eighteen-flavour stable formula](../README.md).
The [full relative comparison](../../determinant-sector/general-flavour-endpoint/recovered_comparison.md)
already gives existence at three flavours with a larger set of allowed
operators. The present construction uses only the one-sided marks
\(x,y,h\) and controls their inverse degrees. The nine-flavour
coefficient lists have not been expanded here.

## 1. A regular diagram space

Work initially with distinct labelled matrix slots over the rationals.
As in the stable formula, an ordinary connection \(x\) and an inverse
connection \(y\) are even, and the antifield connection \(h\) is odd.
Use a row-to-column permutation for the wiring. Fix the marks on the
rows and the subsets of columns reached by the ordinary and active
rows. Let \(Y\) be the inverse rows and \(A\) the active rows, those
marked \(h\) or \(y\). On the right of the wiring permutation use the
two central elements of the respective permutation groups

\[
 G_Y^+(2)=\sum_{\pi\in S_Y}2^{\#\mathrm{cycles}(\pi)}\pi,
 \qquad
 G_A^-(k)=\sum_{\pi\in S_A}\operatorname{sgn}(\pi)
              k^{\#\mathrm{cycles}(\pi)}\pi .
\]

They commute because the second is central on the larger group.
Use the part of the active permutation algebra with partitions of width
at most \(k\), where width is the size of the first row. The width may
equivalently be read on the **active columns**. Indeed the two sides
of a permutation algebra carry matching partitions. The antifield sign
on simultaneous relabelling of rows does not enter this column action.
In this part take the space of diagrams of the form \(E G_Y^+(2)\), with
the original determinant vacuum understood.

Every such diagram is regular. The coefficient
\(2^{\#\mathrm{cycles}(\pi)}\) counts assignments of two colours to the
inverse rows that are constant on every cycle. Thus the positive central
element is the sum, over all colourings, of the product of unnormalized
symmetrizers within the two colour groups. Swapping two targets exchanges
odd endpoint variables. Consequently symmetrization within a group
produces a minor of the inverse empty meson, with its exterior sign.
A group larger than \(k\) gives zero. Each nonempty minor is a signed
complementary minor divided by \(\det m\), with row and column sets
interchanged. The two groups together require at most \((\det m)^2\).
All operations are in the localized formal meson algebra followed by
polynomial reconstruction.

## 2. Identification with a Koszul complex

Introduce independent matrices of edge variables \(x,y,h\). Work in the
multilinear component with each input row and each target column used
once. The comparison complex is

\[
 K=\mathbb Q[x]\otimes
     \bigl(\mathbb Q[y]/I_3(y)\bigr)\otimes\Lambda(h),
 \qquad d h_{ij}=x_{ij}+y_{ij},\qquad dx_{ij}=dy_{ij}=0 ,
\]

where \(I_3(y)\) is the ideal of three-row minors of the generic matrix
\(y\). These variables describe a separate comparison space.
In particular no rank-two identity for inverse connections is imposed
on the original formal mesons. Denote the active column width at most
\(k\) subspace by \(K_{\le k}\).

At each mark assignment work in the abstract labelled diagram space
specified in Section 1, before polynomial meson reconstruction.
The latter need only be a chain map, with no assumption that different
diagrams remain independent on evaluation. The following change of
coordinates is an isomorphism from this space onto the corresponding
part of the comparison complex,

\[
 T\bigl(E G_Y^+(2)\bigr)=\bigl[E G_A^-(k)\bigr].
\]

Indeed the positive central element is the Gram matrix of permutation
tensors of a two-dimensional vector space. Its kernel is exactly the
multilinear ideal of three-row minors on the inverse slots, by
Schur–Weyl duality. Equivalently the alternating tensors on triples
generate the summands indexed by partitions of more than two rows.
The same argument with a sign twist shows that the negative central
element at \(k\) is invertible precisely in the width range retained.
Commutation of the two elements proves well-definedness and bijectivity.
For reconstruction first multiply a representative by the inverse of
the negative central element on the retained space, then by the
positive one.

For an antifield at row \(i\), set
\(J_i(B)=\sum_{a\in B}(ia)\) for a set not containing \(i\).
Apart from the same ordered antifield sign, the original two endpoint
terms are exactly

\[
\begin{array}{ll}
 h_i\to x_i&
 E G_Y^+(2)\bigl(k-J_i(A\setminus\{i\})\bigr),\\
 h_i\to y_i&
 E G_Y^+(2)\bigl(2+J_i(Y)\bigr)=E G_{Y\cup\{i\}}^+(2).
\end{array}
\]

The first parenthesis commutes with the positive element by symmetry
under the inverse rows. The recursion for the negative element is
\[
 \bigl(k-J_i(A\setminus\{i\})\bigr)G_{A\setminus\{i\}}^-(k)
 =G_A^-(k).
\]
Both recursions follow by inserting the new label in a cycle or as a
singleton. Under \(T\) the two terms therefore just change the mark,
with the prescribed sign. Fix the target column reached by the newly
ordinary edge. Extraction of this part commutes with permutations of
the remaining active columns. By the branching rule the remaining
active column type can only lose one box. Changing to an inverse edge preserves
the active column action. This proves stability on both sides and
\(T\Delta=dT\).

## 3. The width condition costs no positive homology below degree k

The full comparison complex is exact in positive degrees. Translation
of the independent variables \(x\) by \(y\) makes it the Koszul complex
of polynomial variables over the rank ring. Its degree-zero homology is
the rank-two ring on \(x\), with \(y=-x\). These statements hold in
each row and column multidegree.

Filter by ordinary-edge degree, so the first differential replaces
\(h\) by \(y\). At fixed ordinary monomial the remaining homology is
the Koszul homology of \(\mathbb Q[y]/I_3(y)\) over the polynomial
ring in \(y\), equivalently its Tor with the ground field.
Use [Raicu–Weyman, (1.4), (1.6), Theorem 3.1](https://arxiv.org/pdf/1411.0151)
with parameters \((3,1)\). The ideal and quotient resolutions differ by
one homological degree. For a positive-degree summand put \(s=q+1\),
where \(q\) is the summation index in that theorem. The Gaussian
polynomial factor is one. With \(\alpha,\beta\) the partitions attached
to the rectangle, the antifield degree and active degree are

\[
 j=s^2+|\alpha|+|\beta|,
 \qquad |A|=s(s+2)+|\alpha|+|\beta|=j+2s.
\]

The two partitions of the active labels are
\((s+\alpha_1,\ldots,s+\alpha_s,s,s,\beta)\) and
\((s+\beta'_1,\ldots,s+\beta'_s,s,s,\alpha')\), padding with zeros
and using primes for conjugate partitions. Their widths are at most
\[
 s+|\alpha|+|\beta|=j-s(s-1)\le j.
\]

At degree zero only the vacuum of the active complex occurs.
The vertical differential commutes with permutations of active columns.
Characteristic-zero semisimplicity permits taking the indicated
summands before or after vertical homology. Thus the first homology
page for the quotient complex \(K/K_{\le k}\) vanishes in all degrees
\(0\le j\le k\). The filtration is finite in every required multidegree.
The same vanishing holds for its total homology. The homology sequence
of the inclusion now gives

\[
 H_0(K_{\le k})\simeq H_0(K),\qquad
 H_j(K_{\le k})=0\quad(0<j<k).
\]

The upper endpoint in the last statement is strict. The first possible
omitted summand is at degree \(k+1\), by attaching \(k\) boxes on one
side of the three-row column. At three flavours this is the six-slot
exception in the [direct degree-four calculation](fourth-column.md).

The exceptional width also appears directly in the
[symbolic fourth-column matrices](symbolic-connecting.json). In the
basis of the preceding calculation, for arbitrary flavour parameter
\(k\) the rectangular cubic coefficient is
\[
 -\frac{3k(k+1)(k+2)}{2}.
\]
For the four hook pairs in that calculation's order the minors with
the incoming boundary first and the new image second are
\(6(k-3),6(k+5),-6,-6\). In particular the missing hook at three
flavours has a simple zero. Run [`python symbolic_connecting.py`](symbolic_connecting.py)
to reproduce the symbolic identities with SymPy.

## 4. Removing high inverse degrees and descending

At vertical homology in antifield degree \(j>0\) the inverse degree
is \(|A|-j=2s\le 2\lfloor\sqrt j\rfloor\). Suppose a degree-\(j\)
primitive has a component of maximal inverse degree strictly exceeding
this bound, and its target already satisfies the bound. This component
is vertically closed, because the part of its differential with one
more inverse has no other source. Vertical exactness there supplies a
preimage of one lower inverse degree. Subtract its **full** differential
from the primitive. This removes the maximal component without changing
the target. Repeat until the bound holds. These steps take place inside
the retained widths, including when \(j=k\).

Start with the original trace seed times \((\det m)^2\). Its first
classical differential is zero on rank-two matrices, hence zero in
degree-zero endpoint homology by the comparison. At later steps the
residual is closed by anticommutation and \(Q^2=0\). The physical
differential replaces one letter by a pair with an ordinary internal
edge, preserving the active column type up to relabelling and preserving
the inverse degree. It therefore stays in the regular space. By the
previous section a primitive exists at each required degree
\(1\le j\le L-s_0\le k\). The inverse bound is nondecreasing, so the
removal procedure applies inductively. All linear systems here are
finite rational systems on the given multidegrees.

One can use the full affine trace expansion from the start, including
the 633-term level-36 seed. Polarize repeated letters with their exterior
signs, solve in distinct slots and average the preimage with the same
signs before identifying repeated slots. At the maximum letter degree
the physical differential vanishes by the charge bound. Only the vacuum
column contributes to the integral, with the
[original normalization](../README.md).

## Reproduction and scope

Run `python uniform_lift.py`. The [receipt](uniform-lift.json) checks the
original signed operators and both central recursions on all mark patterns
with an antifield through five slots at four flavour numbers. Checking
the identity wiring suffices by left equivariance in the target columns.
It also checks every two-colour coefficient through six inverse entries,
the partition inventory through the first omitted degree for nine
flavours, and the vacuum normalization. These are finite controls of
the calculation above. They do not constitute a complete expansion of
the level-36 columns or a physical computation of a nonzero obstruction.
