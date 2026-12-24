# Choosing the seventh six-spinor coefficient on ordinary pairs

Keep the [simultaneous reduction](six-transport.md#the-orders-on-six-spinors)
through six and the [local choice through eight](eight-four.md#a-local-choice-through-eight).
Use $d_S=d_g+d_X$ for the gauge differential with abelian spinors
and vector transport, and $\delta=\beta-\beta_D$ for substitution
away from old metric slots. Take $Y'$ after the
[three metric replacements](six-reduced.md).
We can take $Y'_7$ on ordinary triple pairings of the following
forms. The last column counts the old $D,C_4$ respectively.
Derivatives on the marks act on **whole** factors. The old
current jets and the vector arguments are unrestricted.
$$
\begin{array}{c|l}
 \text{marks}&(s,r)\\\hline
 [Q,Q,Q,F]_4 &(4,0),(2,1),(0,2)\\
 [Q,Q,Q,F,F,F]_6 &(3,0),(1,1)\\
 [Q,Q,Q,F,F,F,F,F]_8 &(2,0),(0,1)\\
 E_2B_3 &(2,0),(0,1)\\
 E_4B_3,\ E_2B_5 &(1,0)\\
 B_3B_3B_3 &(0,0)
\end{array}                                                       \tag{1}
$$
Here $Q=[\Psi,\Psi]/2$, $F=\partial A$ and the marks use the
[original trace and parities](five-source.md). In particular
the last row has odd exchange of the triples.

## The outgoing equation

The five-vector free coefficient has differential exactly
$-\delta C'(6)$, and $Y'_6=C'(7)=0$. At seven and eight the
actual equation gives
$$
  d_gY'_7=0,\qquad d_XY'_7+d_gY'_8=-\delta C'(8).                \tag{2}
$$
Indeed the metric-replacement calculation extends through
eight. The transport of the two-spinor term at seven is
$-\delta P_8$, while $Z'_8=C'(7)=0$ and $C'(8)$ is gauge
closed on the stated choice. The three first-jet metric
variations therefore cancel exactly as in the lower rows.
This uses the changed six-spinor term at eight when the last
row of the four-spinor table was deleted.

The right side of (2) belongs to (1). On $E_2,E_4$ the
variation gives the first two triple-bracket marks under an
exterior derivative with coefficients $2/3,4/3$. On $B_3,B_5$
it gives $\partial E_2,\partial E_4$ with coefficients
$3/2,5/2$. On $C_4$ it gives $4\partial B_3$. Use the left
odd product rule before identifying equal slots. This includes
the variation of the old fourth trace in $B_3B_3 C_4$.

## A quotient of the actual gauge group

In gauge degree nine on six spinors divide the actual gauge
cohomology by the **image** of (1). This image is a transport
submodule. Indeed the traces are gauge closed by covariance,
and transport is the Lie derivative on each whole marked
factor. Use either the unrestricted point complex before
integration or eliminate one spinor momentum. For the point
description, the [projective splitting](../twelve/joint.md#the-last-spinor-error)
applies also to the image. Each spinor has the auxiliary
half-density action, so a trace with $j$ bracket entries
has density weight $j$. Derivatives of the whole trace and
arbitrary old jets are allowed. Thus the image is stable
under translations and their projective adjoints. Taking the
quotient and gauge cohomology commutes with integration with
vector spectators. Equivalently the unrestricted sum momentum
on the six spinors is free, and the orthogonal complement of
the image is translation stable.

At determinant nine the seventh transport cohomology of this
quotient vanishes. To prove it, take the passive linear types
$\mu$ of the coefficient modulo translations. For the
complementary vector weight $(9-\mu_5,\ldots,9-\mu_1)$, the
[seventh transport tests](width.md) exclude
$$
   \mu_1\le6,\qquad \mu_3\le4,\qquad
                  (\mu_3=5,\ \mu_4\le3).                        \tag{3}
$$
Each condition separately suffices, also with positive linear
cohomology. A remaining type has $\mu_1\le16$ and dominates
$(7,5,5,0,0)$. On the requisite passive list the
[six-spinor cone](six-cone.md) in degree nine gives surjectivity
from the shifted projective group. It suffices to cover the
latter on this list by the marks.

Filter first by old current count, suppressing new closures,
then by open spatial degree. All old current jets remain in
the graded factors. Write $c$ for sheaf degree, $n$ for the
number of open first jets, $l$ for residual relative momentum
order there. With $k=l+3-c$ the relative order in the shifted
group, the counts are
$$
       n+2s+4r=12-c,\qquad N=n+l,\qquad N-k=9-2s-4r .
$$
The [Cartan tests](three-colour.md) give actual cocycles in
the filtered comparison with independent leading classes on
the graded pieces. Thus where their multiplicities attain
the following upper bounds, they give the whole required
quotient at that step. A leading class can be subtracted by
the corresponding full cocycle, proceeding in the finite
filtration. No independence of positive old jets after
reintroducing closures is required.

### Zero residual momentum

For $N\le6$ use the [signed global calculation](six-global.md).
All possible groups come from the first four rows of (1),
at order zero or one. For $N=n\ge7$ there are at most two
old current factors. Write $\nu$ for the open shape of size
$n$. Each current appends a potential column of height one
or three and a horizontal strip.

* Without currents $\mu_3\le4$ by size. With one four-form
  $n\le8$, so $\mu_3\le\nu_2+1\le5$ and
  $\mu_4\le\nu_3+1\le3$.
* With one two-form $n\le10$. At $n=10$ use the
  [section bound](six-zero.md#generic-sections) $\nu_1\le4$.
  At $n\le9$ one has $\nu_2\le4$. Thus $\mu_3\le5$.
  Equality needs the potential box on the second row at
  $\nu_2=4$, forcing $\nu_1\ge5$ and $\nu_3\le1$.
  In particular $\mu_4\le3$.
* With two two-forms $n=7,8$. At eight one has $c=0$ and
  $\nu_1\le3$ by the same section bound, including the
  absence of torsion sections. For any $\nu_1\le3$ one has
  $\mu_3\le5$, and equality requires both potential boxes
  on the first row so $\mu_4\le3$. At seven one has $c=1$
  and $\nu_1\le4$ by the generic and split-line column
  bounds. In width four the [signed order-two ranks](six-seven.log) are
$$
 \begin{array}{c|r|r|r|r}
 \nu&\text{incoming}&\text{middle}&\text{outgoing}&
          \text{bound}\\\hline
 (4,3)&226&318&92&0\\
 (4,1,1,1)&689&978&288&1\\
 (4,2,1)&850&1207&356&1
 \end{array}
$$
The two surviving copies occur in
$\operatorname{Sym}^2 E\otimes\Lambda^2 E\otimes\Lambda^3 E$
for the first-derivative space $E$, by the horizontal strip
on $(2,1,1,1)$ and $(2,2,1)$. They are detected by the
order-two mark $E_2B_3$.

### Positive residual momentum

Use the [split lines](six-local.md#the-line-and-its-binary-factor)
and the triple intersections. At a triple intersection three
frozen odd words cost at least nine letters besides the three
active singletons. Thus $n=12,c=s=r=0$ and only three triples
are available. Two momentum strips on these three columns
give $\mu_3\le3$. A line section in degree zero would need
at least five letters on the isolated pair and two mixed
singletons together, and at least nine in the binary section,
exceeding twelve.

In degree one the line has at least three letters on the
isolated odd word, two mixed singletons and at least two in
the binary factor. At $n=9,11$ there is at most one or zero
old current, respectively. The isolated word is single,
since three odd words would already cost thirteen with the
two mixed letters and the binary minimum. The remaining
binary degree is at most four or six, respectively. Thus
before the relative momentum strip the width is at most
three or four. Even after the possible current column
there are at most four boxes in the first row and at most
two horizontal strips, giving $\mu_3\le4$.

At $n=7$ only the isolated triple and binary two-form occur.
The upper bound is one copy of
$$
        \operatorname{Sym}^{l+2} E\otimes\Lambda^2 E
                                           \otimes\Lambda^3 E .
$$
The single $E_2B_3$ product at order $k=l+2$ attains this
bound on the required types by the Cartan test. Indeed the
only other possible sheaf degree at that open count and
order is zero, already excluded on those types. This
finishes the passive comparison. Filtering by vector Taylor
excess proves the asserted vanishing on the actual quotient.

## Returning to the same wall equation

By (2) the class of $Y'_7$ is transport closed in this
quotient. Lift its transport primitive by an actual gauge
cocycle at six vectors and subtract its full differential.
The six-vector coefficient is unchanged. At seven subtract
the full differential of a gauge primitive for the remaining
difference from (1). This realizes (1) on the actual
representative. The eight-vector equation continues to hold
with the changed $Y'_8$. No assertion that (2) lifts to a
free equality at eight is needed.

Use the [simultaneous changes](../../twelve.md#the-actual-identity-and-simultaneous-changes)
$-dU,-TU,-T_2U,-T_3U$ for both primitives. At nine the
additional spin bracket has eight spinors. At ten the only
change at four spinors comes from the six-to-four hexagon
$R$ with all transport placements. The second contact cannot
take six spinors to two and the third cannot take them to
zero by the [internal valence bounds](../../twelve.md#vector-counts-and-internal-spinors).
The lower spinor coefficients therefore stay fixed.

Write $R_j$ for the part of $R$ adding $j$ vector arguments.
For the new row in the tenth equation only $R_0(Y'_7)$
enters through seven. Its gauge differential vanishes on
ordinary pairings since $d_gY'_7=0$ before evaluation.
Each closed spin path uses at most six actions. An untouched
pair has exterior degree two and no relative momentum
derivative at fixed pair sum. Consequently the
[finite-pair comparison](finite-pair.md) applies, including
the pole move, and the next contraction vanishes by
[pair exchange](six-contact.md#the-source-before-evaluation).
This adds no source or exchange error at seven.
