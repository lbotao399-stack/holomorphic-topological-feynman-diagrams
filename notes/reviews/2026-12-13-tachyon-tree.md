# A mixed-root check for arbitrary one-way polynomial tags

I checked the [tree argument](../../explore/twisted-holography-N4/annular-handle/perpendicular/all_tags.md)
using the [two ordinary Koszul resolutions and compact dual pairing](../../explore/twisted-holography-N4/annular-handle/perpendicular/README.md).
It applies with one compact mixed root and the other leaves in
ordinary polynomial representatives. In this prescription I obtain
the same ordered mass for either choice of mixed root, with no
terms involving two or more pairs.

## Ordinary subtrees

Write $D$ for the stack on $w=0$ and $A$ for the frozen stack on
$z=0$. The two mixed arrows are $S:D\to A$ and $T:A\to D$.
Choose a line in the normal space of $D$ and rotate it. On the
ordinary morphism complex the smallest weight is $-1$ for arrows
starting at $D$ and zero for arrows starting at $A$. Indeed an input
Koszul generator in this direction can occur just once. All output
exterior factors and all polynomial powers have nonnegative weight.
In particular these bounds hold before passing to cohomology.

The ordinary mixed representatives $S,T$ have weights $-1,0$ for
**every** such line. The original stack representatives use only
tangent coordinates and normal contractions, hence have weights at
most zero. Each homogeneous polynomial tag can be polarized into
powers of linear forms over characteristic zero. Two given forms
annihilate some common normal line. For the corresponding rotation
both tags have weight zero. This step uses the same contraction
equivariant for every chosen line, as supplied by the exterior
multiplication and Euler contraction. In the endomorphism complex
one writes multiplication before differentiation and contracts the
multiplication factor. A contraction preserving only one fixed
diagonal torus would need a separate argument.

For a nonzero ordinary product read its composable path in order.
There is at most one tag on each visit to $A$ because the block
changes in just one direction and the propagators are the identity
on these labels. The following table compares the input upper bound
to the output lower bound. The line is chosen for the tags of the
particular subtree, including visits at its ends.

| Path after ignoring self arrows | Visits to $A$ | Input at most | Output at least |
|---|---:|---:|---:|
| $A,D,A$ | 2 | $-1$ | 0 |
| $A,D,A,D$ | 2 | $-1$ | 0 |
| $D,A,D,A$ | 2 | $-2$ | $-1$ |
| $D,A,D,A,D$ | 2 | $-2$ | $-1$ |

Take a lowest binary vertex with at least three mixed leaves beneath
it. Its two children have at most two each. Three mixed leaves are
covered by the two middle rows. Four require two pairs of leaves.
The first row kills either child with auxiliary self output, so
only the last row remains and it too gives zero. This kills the
ordinary product itself, before pairing with the compact root.
Removing one mixed root from a cyclic word of $r\ge2$ pairs leaves
$2r-1\ge3$ mixed leaves, as required.

## Dual check of the movement sign

With a compact $S$ root, the ordinary column gives the
[open-line calculation](../../explore/twisted-holography-N4/annular-handle/perpendicular/tachyon.md#3-ordered-coefficient-and-the-sign-of-movement).
For a compact $T$ root, work instead with an ordinary row.
Suppress the unchanging tangent factors and take $F$ the top normal
functional, equal to one on $e_1 e_2 e_3$. For
$\theta_i=\partial_{e_i}$ take the degree-two row $G_i$ with
$G_i\theta_j=\delta_{ij}F$. Explicitly its value on the increasing
product omitting $e_i$ is $(-1)^{i-1}$ and all other basis values
are zero. The morphism differential with a scalar displacement gives
$$
 d_{\rm Hom} G_i=-G_i\sum_j(w_j+\gamma^j)\theta_j
                 =-(w_i+\gamma^i)F .
$$
The common minus comes from the even row. In the tensor product
with the endpoint coefficients the same Koszul signs affect both
summands, since $w_i$ and $\gamma^i$ are even.

For $\ell(w)=\sum_i l_i w_i$ put $G_\ell=\sum_i l_iG_i$.
On $\ell(w)^d F$, $d>0$, the ordinary dual contraction gives
$-\ell(w)^{d-1} G_\ell$. This follows by differentiating the
power and dividing by Euler degree $d$, with sign fixed by
$d_{\rm Hom}G_i=-w_i F$ at zero displacement. The perturbation
is $\delta G_\ell=-F\sum_i l_i\gamma^i$ on the color row.
One step $-\delta h$ therefore replaces one factor of $\ell(w)$
by $-\sum_i l_i\gamma^i$. Before the tag, right multiplication
by a contraction kills $F$. The tangent and normal character
conditions and the homotopy degree in the single-pair calculation
allow only these scalar insertions in addition to the tag.
Consequently the factor relative to the unit tag is
$$
                         (-\textstyle\sum_i l_i\gamma^i)^d .
$$
This calculation does not interchange any two color matrices.
Polarization gives the ordered average with factor
$(-1)^d\prod_i\alpha_i!/d!$ for every monomial. The constant
tag fixes the same transpose and coefficient sign in both readings
by the normalized cyclic cubic. Thus the mixed-root choices
agree also on the single-pair action.

This checks cyclic re-reading **among the mixed roots** in the
stated tree prescription. It does not prove an identification with
all possible off-shell cyclic homotopies using several compact
leaves, a prescription rooted at a self field, or a transfer with
dynamical auxiliary fields. The weight argument above only treats
trees. Quantum closedness of the resulting point insertion is a
separate check on the effective action.

## Positive loop number

Under the same local trace-character rule as in the
[point calculation](../../explore/twisted-holography-N4/annular-handle/perpendicular/README.md#2-what-can-couple-at-the-point),
one obtains an additional exclusion for a common weighted degree
bound. Give the normal coordinates strictly positive weights
$b_1,b_2,b_3$ and let $B=b_1+b_2+b_3$. Suppose **every** monomial
in the tag has weighted degree strictly below $B$. This condition
uses simultaneous coordinates for all the monomials. It does not
require a change of coordinates for each subtree.

For $r\ge1$ pairs and $t$ tags, the auxiliary label balance gives
$t\le r$. With $d_i$ the total coordinate exponents, $k_i$ the
numbers of normal contractions and $\ell\ge1$ the loop number,
the three character equations give
$$
 \sum_i b_i d_i=(r+\ell-1)B+\sum_i b_i k_i\ge rB .
$$
For $t>0$ the input bound instead gives $\sum_i b_i d_i<tB\le rB$.
For $t=0$ the left side vanishes. There is no tagged term without
mixed endpoints by the one-way label condition. Thus the tree
answer also exhausts these local marked terms. Equal weights allow
all quadratics. Weights $(1,1,5)$ allow
$1+w_1^6+w_2^6+w_1 w_3+w_2 w_3$, since the largest weighted degree
is six and the threshold is seven. The strict inequality matters
in this argument, which imposes no general vanishing on loop
integrals beyond the character test.
