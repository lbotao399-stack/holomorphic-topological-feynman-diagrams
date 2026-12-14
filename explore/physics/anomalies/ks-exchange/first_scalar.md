# The complete first correction with arbitrary moving descendants

Use the [flat minimal type-I local equation](minimal.md) with
the defining trace of $\mathfrak{so}(8)$,
$N=1/(8\pi^3)$, $\rho=N/2$ and $H_{\rm disk}=1/2$.
For $s$ scalar labels the leading gauge, disk and sphere orders
are $\lambda^{s-1},\lambda^s,\lambda^{s+1}$. We give the next
order of **each** interaction for arbitrary scalar momenta and
unrestricted vectors, including terms involving derivatives
of the scalar. This specifies a choice of primitives for the
local recursion.

Let $dy$ be the flat volume, $\partial$ the holomorphic exterior
derivative, and $d$ the linear differential $d\phi=\operatorname{div}V$.
Write
$$
 G=(1-\lambda\phi)^{-1},\qquad T=\log G,\qquad t=\partial T,\qquad
 U=GV,\quad H=GW,\quad R=GL
$$
for the scalar and three weighted vectors. The vector arguments are
$V,W,L$ and the gauge labels $A,B$ carry the metric, suppressed below.
For any vector $U$ let $M_U$ denote its Jacobian, with the vector index
on the left. Set
$$
 S(U,H,R)=\tfrac12\operatorname{Tr}\!\big(M_U[M_R,M_H]\big).
$$
The commutator is the ordinary matrix commutator on polarized
inputs. Subscripts $i$ on $t$ denote the coefficients of $dy^i$.
Repeated upper and lower indices are contracted.

**Result.** Add zero to the gauge cubic and add the following
polarized disk and sphere to the [leading vertices](minimal.md#explicit-leading-interactions-for-every-scalar-multiplicity):
$$
 \boxed{\begin{aligned}
 I_{\rm disk}^{(1)}&=
 -\frac{\lambda N}{8}\int
 G B\,\partial t_i\wedge\partial U^i\wedge
                     \big(\partial A+\tfrac12 A\,t\big),\\
 I_{\rm sphere}^{(1)}&=
 -\frac{\lambda^2}{2}\int G^{-1} S(U,H,R)\,dy .
 \end{aligned}}                                                        \tag{1}
$$
A scalar tensor with labels $\phi_1,\ldots,\phi_s$ is obtained
by taking the coefficient of $x_1\cdots x_s$ after substituting
$\phi=\sum x_i\phi_i$. In particular the first disk at $s=1$
and scalar momentum $h$ is
$-N\det(h,k,p)V(h)/8$ after removing $\lambda^2$, for vector
momentum $k$ and first gauge momentum $p$. This is the
[single scalar check](minimal.md#a-local-quantum-coefficient-away-from-transverse-inputs).
The sphere at $s=0$ is the prescribed alternated extension, with
$S$ giving half the difference of the two cyclic momentum products.

All expressions are formal in $\lambda$. At each scalar count
they are polynomial in every label momentum. The disk is skew
in the two gauge arguments by parts since
$\partial(\partial t_i\wedge\partial U^i)=0$ and $\partial G=Gt$.
The sphere is alternating by the trace identity. The disk carries
four derivatives, the sphere three, in accord with the grading.
Constant insertion into the scalar argument has the homogeneous
weights of the [moving background rule](../../../twistor-type-i/twistor/README.md#a-homogeneous-choice-in-the-flat-scalar-recursion).
Indeed adding a constant $c$ replaces $G$ by
$(1-\lambda c)^{-1}G$ evaluated with scalar coupling
$\lambda/(1-\lambda c)$. It leaves $t$ changed only by that
coupling substitution. Keeping the prefactors of (1) outside,
both expressions have weight two in $G$, so a constant insertion
from scalar count $s+1$ to $s$ multiplies by $s+2$.

## Which equations enter

Retain $s$ scalar spectators in the equation. At loop count $l$
let $b$ count disks and spheres together and $j$ sum all orders
above leading at the individual vertices. At $m$ external vectors
the [flat order count](minimal.md#grading-finite-computation-and-cyclicity)
gives string exponent $l+(b+m)/2+s+j-1$.
The first corrections enter the following rows.

| $m$ | String exponent | Contributions besides the scalar differential |
|---:|---:|---|
| 0 | $s$ | gauge box, two leading disks on a closed edge, possible correction to gauge tree |
| 1 | $s+1$ | box with one disk, open gauge-disk tree with one correction |
| 2 | $s+2$ | box with two disks, two-disk and sphere-disk trees with one correction |
| 4 | $s+3$ | two-sphere trees with one correction |

There is no invariant with one gauge label. The table follows
using two vertices per tree and four per one-loop box. In the
last two rows a box with a sphere would need a connected set of
closed edges. With one sphere and one disk the sphere would have
at most one such edge and require two external vectors there,
inconsistent with a box. Two spheres would disconnect the
gauge vertices. The same reasoning excludes the lone sphere
on the one-vector row. Higher loop counts leave no vertex able
to receive the required vectors. The tree and box conventions
are the [ordered mixed conventions](mixed-check.md#ordered-trees).
Even scalar labels are distributed over all vertices and enter
the momentum **at their site**.

At zero vectors the leading gauge box and the two-disk tree
cancel by [the scalar calibration](minimal.md#one-loop-cancellation-at-every-scalar-multiplicity).
At one vector the box vanishes. In fact the weighted inputs
are $U,\sqrt G A,\sqrt G B,\sqrt G C$ with third gauge label
$C$. Before distribution, its polynomial in these four sources
is a determinant of three balanced momenta times one vector
pairing. Symmetry in the three gauge momenta would require an
alternating linear polynomial in them. None exists even off shell.

For a vector $P$ put $j_P A=P(A)+\tfrac12(\operatorname{div}P)A$.
In these terms the leading disk is $-j_U$ against $B\,dy$.
The correction in units $\lambda N/4$ is $j_P$ with
$$
 \iota_P dy=-\tfrac12 G\,\partial t_i\wedge\partial U^i.
$$
It satisfies $\operatorname{div}P=P(T)$ by differentiating the
two-form. In the tree against the gauge cubic the sum over the
three arguments acts on the cubic product as
$P+\tfrac32\operatorname{div}P$. Integrating against $\sqrt G$
leaves the factor
$\tfrac12\operatorname{div}P-P(\log\sqrt G)=0$.
This finishes the one-vector row.

## The mixed equation

In this calculation strip $N\lambda^2/4$ from the anomaly.
Identify a skew gauge operator $j_P$ with $\iota_P dy$. In
particular a two-form $\alpha$ gives the integrated expression
$\int B(\alpha\wedge\partial A+\tfrac12 A\,\partial\alpha)$.
Define
$$
 b_U=\operatorname{div}U-U(T)=G\operatorname{div}V,\qquad
 r_{U,i}=\partial_i\operatorname{div}U-t_j\,\partial_i U^j .
$$
Use $\operatorname{Alt}$ for a term minus its exchange of $V,W$.
We compute the four contributions.

**Box.** The [unrestricted box](minimal.py) differentiates
$U,H,\sqrt G A,\sqrt G B$ at the four sites. Since both
derivatives at each vector site act on its full source, with
the last gauge label undifferentiated, its two-form is
$$
                -G\,\operatorname{Tr}(\partial M_U\wedge\partial M_H).
                                                                         \tag{2}
$$
The derivative of $\sqrt G A$ supplies exactly the half-divergence.

**Corrected sphere paired with leading disk.** Let $\sigma_i$ be
the covector obtained by varying $\int G^{-1}S(U,H,GL)\,dy$ in $L$.
Moving the derivative on $GL$ gives
$$
 \sigma_i=\tfrac12(\partial_j-t_j)[M_U,M_H]^j{}_i .
$$
The current goes from sphere to disk. Thus its curl is the
inserted vector with two-form $\partial\sigma$, and the leading
disk supplies $G$. The sign is positive because the sphere
normalization times the edge is $-N\lambda^2/4$ and the disk
has sign minus. Expanding the commutator gives
$$
 \sigma=\tfrac12\operatorname{Alt}
   \big(r_{U,i}\,\partial H^i+\operatorname{Tr}(M_U\partial M_H)\big).
$$
Consequently the two-form is
$$
 G\partial\sigma=
 G\,\operatorname{Tr}(\partial M_U\wedge\partial M_H)
 +\tfrac12 G\,\operatorname{Alt}\,
                        \partial r_{U,i}\wedge\partial H^i .              \tag{3}
$$

**Corrected disk in the trees.** Write
$\beta(T,H)=-\partial t_i\wedge\partial H^i/2$ and
$\iota_{P_H}dy=G\beta(T,H)$.
For the open edge the two signed placements give
$\operatorname{Alt}[j_U,j_{P_H}]=\operatorname{Alt} j_{[U,P_H]}$.
Indeed the $VA,WB$ partition contributes
$-j_{P_H}j_U-j_Hj_{P_U}$ and the $VB,WA$ partition contributes
$j_Uj_{P_H}+j_{P_U}j_H$. Taking the Lie derivative of the two-form
and subtracting the divergence of $U$ gives
$$
 G\,\operatorname{Alt}
       \big(\mathcal L_U\beta(T,H)-b_U\beta(T,H)\big).
$$
For the closed edge the leading sphere inserts the vector
$\partial_j(G(V^iW^j-W^iV^j))$ at the disk in component $i$.
Multiplication by $G$ gives $-[U,H]+b_H U-b_U H$.
The contribution is therefore
$$
 G\beta(T,-[U,H]+b_H U-b_U H).
$$

**Scalar differential.** In the placement with new odd vector $V$
first, $dT=\lambda b_U$ and $dH=\lambda b_U H$.
Denote scalar variation at fixed $H$ by $\delta_T$.
With the common factor removed this adds
$$
 G\,\operatorname{Alt}\big(
 b_U\beta(T,H)+\delta_T(b_U)\beta(T,H)+\beta(T,b_U H)\big).
$$
The terms involving $b_U$ outside $\delta_T$ cancel between
these three expressions. In the sum of Lie derivative and scalar
variation, the coefficient $t_i$ is differentiated to
$$
 U(t_i)+\partial_i b_U
     =\partial_i\operatorname{div}U-t_j\partial_i U^j=r_{U,i}.
$$
Differentiating $H^i$ along $U$ and alternating gives the bracket
cancelled by the closed tree. The net two-form is
$-G\,\operatorname{Alt}\,\partial r_{U,i}\wedge\partial H^i/2$.
Together with (2) and (3) this proves the entire mixed equation.

## Four vectors

Use labels $V_0,\ldots,V_3$, put $U_i=G V_i$ and let
$S_{\hat i}$ denote $S$ on the three remaining weighted labels
in original order. Remove the common factor $-\lambda^3/2$.
The scalar variation differentiates $G^{-1}$ with weight
$-b_{U_i}$ and replaces each other weighted label $U_j$
in turn by $b_{U_i}U_j$, with sign $(-1)^i$.
The tree in which the leading sphere receives $i<j$ inserts
$$
 -[U_i,U_j]+b_{U_j}U_i-b_{U_i}U_j
$$
in the first slot of the corrected sphere, with sign
$(-1)^{i+j-1}$ from moving the ordered pair to the front.
This counts both choices of the corrected sphere. Its $b$ terms
cancel the scalar variations of every remaining vector **including**
derivatives on those factors, by alternation of $S$.

Under $G^{-1}dy$ the divergence of $U_i$ is $b_{U_i}$.
Integrating the density variation by parts thus leaves
$$
 \sum_i(-1)^i U_i(S_{\hat i})
 +\sum_{i<j}(-1)^{i+j}
 S([U_i,U_j],U_{\widehat{i,j}}),                                       \tag{4}
$$
where the last two arguments remain in original order.
This alternating polynomial is identically zero. Indeed
$$
 M_{[U,H]}=U(M_H)-H(M_U)-[M_U,M_H].
$$
The first two terms cancel the differentiated slots of the first
sum in (4). The matrix commutators give the alternating sum of
products of two commutators inside a trace. Moving one commutator
through the trace reduces the three pairings to Jacobi. This proves
the final row, with discarded total derivative
$-\sum_i(-1)^i\operatorname{div}(U_i G^{-1} S_{\hat i})$.

The displayed choices extend to the full local recursion.
At scalar count zero (1) gives the fixed primary representative.
At each higher count the indicated components solve their entire
rows. The other components are supplied by [local exactness](koszul.md)
as in the minimal recursion. Their higher vertex orders cannot
enter the rows above. No claim of uniqueness of arbitrary off-shell
extensions or convergence in $\lambda$ is needed.

## Integer check of all jets

The [script](first_scalar.py) takes $G$ and the positive-order jets
of $\log G$ as independent polynomial variables. Total derivatives
use $\partial_iG=Gt_i$. The mixed check keeps jets through order
three and the pure check through order two. The third vector in
the mixed check is an independent test label for the variational
derivative of the sphere. The program takes that derivative by
parts and uses the curl directly. The two disk operators are
sewn in both orders before simplifying the commutator. Scalar
variation replaces a positive-order jet of $T$ by the corresponding
jet of $G\operatorname{div}V$, with the ordering signs above.

In units $N\lambda^2/32$ the mixed scalar, corrected disk on a
closed edge, corrected sphere, open tree and box have
1314, 966, 2466, 1284 and 1422 terms respectively. Their sum is
the zero polynomial. In the pure check twice the normalized scalar
variation and trees have 6624 and 9720 terms, and their sum equals
the negative of the 8064-term divergence. The [receipt](first_scalar.json)
includes absolute coefficient sums and hashes on the full
integer polynomials. The calculation uses Python FLINT.

~~~sh
python3 -B first_scalar.py | cmp - first_scalar.json
~~~
