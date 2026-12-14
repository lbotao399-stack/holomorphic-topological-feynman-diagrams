# Three normal directions at a marked brane intersection

[Earlier tag calculation](tachyon.md) · [Point conventions](README.md) ·
[Tree and character checks](all_tags.py) · [Exact results](all_tags.json) ·
[Independent dual calculation](../../../../notes/reviews/2026-12-13-tachyon-tree.md)

## Result and scope

Keep the transverse auxiliary self fields frozen. The tag $m(w)$ is a
matrix polynomial in all three normal coordinates. It maps the odd
auxiliary block to the even block. For a mixed tree use ordinary
polynomial Koszul representatives and pair its output with one compact
mixed dual at the root, as on the [open line](tachyon.md#2-eliminating-the-nonzero-mixed-modes).
Use the unitary-equivariant Euler homotopy on the ordinary complexes.
The tag order and all D3 fields are off shell. The following conclusions
hold for this prescription.

* Every tree with at least two mixed pairs vanishes, for **any**
  polynomial $m$. This is a statement about the individual ordered
  trees, before summing color traces.
* At positive loop number, the local character rule excludes all terms
  of tag order at most two involving endpoints, provided the rule holds
  for rotations in each unitary frame. At arbitrary tag order it
  excludes all such terms if, in one common orthonormal frame, some
  positive weights $b_i$ satisfy
  $$
   \sum_i b_i\alpha_i < b_1+b_2+b_3
   \qquad\text{whenever }m_\alpha\ne0 .
  $$
  This includes all quadratic tags, with no rank restriction on their
  span of linear forms, and examples of arbitrarily high degree.

Thus under the strict weighted condition the marked point interaction
and integrated source are exactly
$$
 S_{\rm pt}+\bar\psi M\psi,\qquad
 M=\sum_{\alpha}m_\alpha^{\mathsf T}\otimes
 (-1)^{|\alpha|}\frac{\prod_i\alpha_i!}{|\alpha|!}
 \sum_{I:\,\#_i I=\alpha_i}\gamma^{I_1}\cdots\gamma^{I_{|\alpha|}},
 \qquad \det M .
$$
The inner sum runs over distinct ordered words with the stated
multiplicities. The empty word is the identity. Here $S_{\rm pt}$ is
the constant ghost coupling, $\gamma^i$ the normal scalar matrices
and $\psi,\bar\psi$ the odd integration variables. The transpose is
in the auxiliary indices. The point quantum equation follows by
[the same exterior-degree calculation](tachyon.md#4-quantum-equation).
No higher local contact can act on the exponential with two
superfield derivatives, since each contributes at least two of
the three exterior factors.

The tree statement specifies which compact representative enters
the pairing. It does not compare arbitrary off-shell cyclic
transfers with several compact leaves. The argument concerns a
chosen charged insertion. It neither selects a source dynamically
nor quantizes the auxiliary self fields.

## A bound on each ordinary subtree

Write $D$ for the D3 object resolved by $K_w$ and $A$ for the
auxiliary object resolved by $K_z$. A mixed arrow is either
$S:D\to A$ or $T:A\to D$. In one normal direction of unitary
rotation the smallest weights in the **whole ordinary morphism
complex** are
$$
\begin{array}{c|rr}
 \operatorname{Hom}(\text{row},\text{column}) & D&A\\ \hline
 D&-1&-1\\
 A&0&0 .
\end{array}
$$
Indeed the rotated exterior generator occurs at most once at
the input and contributes $-1$ there. Output exterior generators
and ordinary polynomial coefficients have nonnegative weight.
The ordinary representatives of $S,T$ have respective weights
$-1,0$ for every chosen direction. D3 letters use tangent polynomials
and normal contractions. Their weights are nonpositive. Products
preserve the sum of weights. The Koszul contraction on the multiplication
factor is exterior multiplication paired with a polynomial derivative
divided by Euler degree, hence commutes with every unitary rotation.
The same is true of the dual contraction. For self morphisms put
multiplication to the left of interior products and use this contraction
on the multiplication factor. These are simultaneous statements for a
single choice of homotopies.

Polarize each homogeneous scalar tag coefficient separately as a sum
of powers of linear forms, keeping its matrix unchanged. In any
subtree containing at most two such tags choose a normal line killed
by both linear forms. Both tags have weight zero under rotation on
this line. If the subtree has $s$ arrows of type $S$, its output
weight is at most $-s$. This applies to each weight component after
decomposing the D3 letters in the chosen frame. The minimum in the
table now requires
$$
 s\le{\bf1}_{\{\text{starting object is }D\}} .
$$
The line may depend on the subtree and the polarized summand because
the homotopies are equivariant for all these rotations.

Each uninterrupted auxiliary run of a composable path contains at
most one tag. Two changes in the same direction on the auxiliary
block give zero, also when the path is cut inside the run. Internal
homotopies act trivially on the block labels.

First, a subtree with two mixed leaves and output $A\to A$ traces
the path $A\to D\to A$. It has at most two tags, but $s=1$
violates the bound. With three mixed leaves the paths
$D\to A\to D\to A$ and $A\to D\to A\to D$ each have at most two
auxiliary runs. They have $s=2,1$ respectively, both impossible.

For a larger tree, choose a minimal binary subtree with at least
three mixed leaves. Its children have at most two mixed leaves
each. The sole case still to consider is $2+2$. Each child must
then go from $D$ to $D$, by the two-leaf test. Each has only one
auxiliary run. Their composite has at most two tags and $s=2$,
again impossible. This proves vanishing for any rooted tree with
at least three ordinary mixed inputs. For $r\ge2$ pairs the compact
mixed root leaves $2r-1\ge3$ ordinary mixed inputs. The bound never
uses the ordinary weight table on that compact root.

For one pair the auxiliary run permits at most one tag. With a
compact row the [Koszul recursion](tachyon.md#2-eliminating-the-nonzero-mixed-modes)
gives the displayed mass. The compact column choice agrees. On a
pure power $\ell(w)^d$ the dual contraction removes successive
copies of $\ell$ and produces only the matrix $\gamma(\ell)$
repeated $d$ times. A scalar displacement evaluates the polynomial at
$-\gamma$, fixing its sign relative to the unit cubic. Polarization
recovers the same symmetrized word. The [dual proof](../../../../notes/reviews/2026-12-13-tachyon-tree.md)
checks the signs directly.

## Local loop terms and convex separation

Let $t$ count tags, $r\ge1$ count mixed pairs and $h\ge1$ count
loops. The [local character equations](tachyon.md#1-counting-the-possible-point-terms)
give $t\le r$ and
$$
 d_i=r+h-1+k_i
$$
for total coordinate powers $d_i$ and normal contraction counts
$k_i\ge0$. With at most two tags polarize as above. In the
unused direction $d_i=0$, an immediate contradiction. With a common
weight vector and $t>0$ the input has weighted degree strictly less
than $t\sum b_i$, while the right side has weight at least
$r\sum b_i$. Without tags the contradiction is immediate as well.

For a fixed frame there is an exact test for the strict weighted
condition. Take the convex hull of the finite set of exponents with
nonzero matrix coefficients. It must be disjoint from
$[1,\infty)^3$. In one direction take weighted averages. In the
other, the compact hull and the closed orthant admit a strict
separating linear functional. Its coefficients are nonnegative
since otherwise its infimum on the orthant is unbounded below.
Perturb to strictly positive rational coefficients using the strict
gap at the finitely many exponents. The empty support needs no test.

If the intersection is nonempty, choose a rational convex combination
in it by solving the rational inequalities. Clear denominators to
obtain $t$ exponents whose sum has each coordinate at least $t$.
Setting $r=t,h=1,k_i=d_i-t$ solves the three normal equations
numerically. This converse concerns just those equations. The
polarized two-tag test and the trace or field equations may still
exclude a diagram.

## Exact examples

Use the three traceless, pairwise noncommuting color matrices
$$
 \gamma^1=E_{11}-E_{22}+E_{12},\qquad
 \gamma^2=E_{22}-E_{33}+E_{23},\qquad
 \gamma^3=E_{11}-E_{33}+E_{31},
$$
where $E_{ij}$ is the matrix unit. Take two auxiliary copies of each
parity. The nine coefficient matrices of [the example](all_tags.py)
have monomials
$$
 1,\ w_1,\ w_2,\ w_3,\ w_1w_3,\ w_2w_3,\ w_1w_2,\ w_1^6,\ w_2^6 .
$$
For the first seven use equal weights. For all nine use $(1,1,5)$.
Their maximum weighted degrees are respectively two and six, below
three and seven. Expanding the exterior exponential on the twelve
odd variables independently gives
$$
 \det M_{\rm quadratic}=2599/8,\qquad
 \det M_{\rm full}=-20891/16 .
$$
Replacing the symmetrized words by increasing index order gives
$578$ and $-1143$ instead.

[The replay](all_tags.json) tests 285 nonconstant normal monomials
through degree ten. A binary recursion counts ordered trees through
32 mixed inputs from either starting object. It uses the maximum
number of possible tags on each path, so eliminating the path works
for every distribution of the self letters. Finally, for all
one-, two- and three-element subsets of the 35 monomials through
degree four, the code tests strict weights against a second calculation
of convex feasibility. Of 7,175 supports exactly 3,868 pass the
strict weight test. In both tests the variables are normalized to
a simplex. Intersections of its constraint planes give all vertices.
Strict feasibility is equivalent to strict feasibility at the
average of the vertices when the feasible polytope is nonempty.

~~~sh
python3 -B all_tags.py | cmp - all_tags.json
~~~
