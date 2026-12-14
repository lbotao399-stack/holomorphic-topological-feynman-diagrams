# One Pfaffian for the whole trivalent numerator

Set the density fluctuation to zero, take $g\ne0$, and fix a graph,
its external positions, and all its momentum currents. Use the two
[original cubic vertices](../../../collaboration/gamma_ward.md).
Throughout this note a numerator includes **all** letter assignments
and edge directions in the Wick contraction. The external vectors are
divergence-free. The following results hold at arbitrary loop order.

* The constant two-form equations hold at these fixed currents.
  The two-loop [sector determination](README.md) therefore holds
  separately for each shape and labelled placement at generic momenta,
  before using the master equation.
* There is an exact test for vanishing of the entire polarized
  numerator. For noncollinear momenta at each vertex, vanishing is
  equivalent to existence of a nonzero conserved internal three-form
  flow whose value on each edge is divisible by that edge momentum.
  The scalar theta determinant excludes such flows whenever it is
  nonzero.
* Every nonzero numerator is a pure spinor. Here this means that
  exactly half of the independent local Clifford generators annihilate
  the tensor, and these linear equations fix every coefficient given
  any one nonzero coefficient. In compatible bases every individual
  coefficient is a product of local scalars times a **single Pfaffian**.
  Its matrix comes from the graph using only constant and quadratic
  terms at each vertex. A theta graph uses a matrix of size at most 66.
* For the five theta shapes **all 2,560 parity-allowed choices of
  external letter types are generically nonzero** at fixed placements
  and positive Schwinger times. The proof gives one common set of
  momenta and polarizations per shape, with all 512 values nonzero
  simultaneously.

The pointwise statement is about the polarized tensor. A chosen
evaluation can still vanish. Neither adding different placements nor
averaging over currents is assumed to preserve the pure spinor condition.

## The two-form operators pass through a contraction

Use the [coefficient spaces and actions](endpoint.md#operators).
At a flag with nonzero incoming covector $p$ write $W=\ker p$ in
the five-dimensional space $V$. An odd coefficient $X(c)$ evaluates a
vector $u\in W$ by $c(u)$, and an even coefficient $F(v)$ evaluates a
potential $\alpha$ modulo $p$ by $\alpha(v)$ for $v\in W$. On tensor
products, moving an odd operator past an odd coefficient costs a minus
sign. With square brackets denoting the top exterior coefficient,
the odd action of $f\in\Lambda^2 V^*$ is
$$
 D_fX(c)=gF(k),\quad \alpha(k)=[c\wedge f\wedge p\wedge\alpha],
 \qquad D_fF(v)=X(f(v,-)).
$$
Only $f|_W$ matters. The anticommutator of $D_f,D_h$ is the scalar
$g[p\wedge f\wedge h]$, a nondegenerate pairing on the six local
generators $\Lambda^2 W^*$. This is the Clifford relation used below.

Every potential at every trivalent vertex occurs modulo its own
momentum. To see this, give the three flags incoming momenta
$p_1+p_2+p_3=0$ and put $F_i=p_i\wedge\alpha_i$. In the order of the
flags, the full even vertex tensor has values
$$
 T(u_1,u_2,\alpha_3)=F_3(u_1,u_2),\qquad
 T(\alpha_1,\alpha_2,\alpha_3)=g[\alpha_1\wedge F_2\wedge F_3],
 \tag{1}
$$
and their graded permutations, with other values zero. The first
formula is the two odd letter orders. In the second, conservation
makes all six terms equal and cancels $1/6$. Thus the potential leg
of every internal pairing kills the longitudinal direction. The dual
vector leg can always be restricted to $W$ without changing the original
contraction. At a zero-momentum internal edge the potential leg vanishes
altogether. The two remaining momenta are opposite and their wedge
vanishes. The numerator is zero in this case.

The diagonal $D_f$ kills (1). On three vectors this follows by
expanding
$$
 \sum_{\rm cyclic}(p_i\wedge\iota_{u_i}f)(u_j,u_k)=0.
$$
Each coefficient of $f(u_i,u_j)$ contains
$(p_i+p_j)(u_k)=-p_k(u_k)=0$. On $u_1,\alpha_2,\alpha_3$ put
$v_i=(f\wedge F_i)^\sharp$ where $c(v_i)=[c\wedge f\wedge F_i]$.
After dividing by $g$ the action is
$$
 F_3(v_2,u_1)+F_2(v_3,u_1)-[(\iota_{u_1} f)\wedge F_2\wedge F_3]=0,
$$
the negative of the top coefficient of
$\iota_{u_1}(f\wedge F_2\wedge F_3)$. These are all cases by parity.

At an internal edge with momenta $p,-p$, the odd pairing is
$$
 K(X(c),F(v))=K(F(v),X(c))=c(v)
$$
with like types paired to zero. It kills the sum of the actions at
the two ends for any common $f|_W$. Indeed, on two vectors the
two terms add to
$g[c\wedge f\wedge p\wedge d]+g[d\wedge f\wedge p\wedge c]=0$.
The second plus sign uses both the preceding odd slot and the opposite
momentum. On two forms the sum is $f(v,w)+f(w,v)=0$.
Consequently **one may choose a separate two-form at each vertex**
provided the restrictions match on every internal $W$. The resulting
external action kills the contraction. Choosing the same two-form
everywhere proves the ordinary Ward equations at once. For two-loop
sector determination only these equations and generic external momenta
enter the [forward](README.md) and [backward](reverse.md) rank tests.
There is no need to impose closure under the full differential on each
summand.

## Dimension and the exact zero criterion

Assume each vertex has two independent momenta. If instead they lie
on one line, (1) vanishes on the restricted spaces. The zero-momentum
case for an external slot is excluded here, as the plane-wave description
of the form test uses $p\ne0$.

Let there be $v$ vertices, $e$ internal edges and $n=3v-2e$ external
slots. In the direct sum of all local generator spaces, let $L$ be the
sum of the diagonal vertex actions above. At a vertex the only
two-forms acting trivially on all three flags are the multiples of
$p_1\wedge p_2$. The vertex image therefore has dimension nine and is
isotropic by conservation, meaning its pairing vanishes identically.
It is half the generator space of those three flags. Its joint kernel
has dimension $8^3/2^9=1$ by the Clifford relation. Indeed each
independent isotropic generator halves the preceding kernel, since a
dual generator orthogonal to the preceding ones takes each killed
element to a preimage. Formula (1) supplies a nonzero element because
$p_2,p_3$ are independent. Thus $\dim L=9v$, $L^\perp=L$ and its
joint kernel is spanned by the vertex product.

Let $I$ be the diagonal generator spaces on the two ends of each
internal edge, with zero external part. Then $\dim I=6e$, and
$I^\perp$ consists of the same internal diagonals together with all
external generators. Restrict $L\cap I^\perp$ to the external flags.
The result is isotropic and has dimension
$$
 \dim(L\cap I^\perp)-\dim(L\cap I)
 =9v-6e=3n.
$$
Indeed the map $L\to I^*$ has rank $\dim I-\dim(I\cap L^\perp)$.
The induced external equations have a one-dimensional joint kernel by
the same halving argument. No larger space of generators can kill a
nonzero solution, by the anticommutator.

The contraction is nonzero exactly when $L\cap I=0$. If $u$ is a
nonzero common generator choose a dual $w$ on the internal flags.
The vertex product $T$ satisfies $T=uwT$, so every complete edge
pairing kills it. Conversely if the intersection is zero take a basis
$u_1,\ldots,u_{6e}$ of $I$ and dual elements $w_j\in L$.
Then $u_1\cdots u_{6e}T\ne0$ by acting back with the $w_j$ in reverse
order. Reorder the factors with the internal slots first, using the graded
permutation. On those slots the product of the $u_i$ has rank one
and its row is a multiple of the full edge pairing. In fact its
image is killed by every $u_i$ and its row kills every $u_i$ on the
right. Both conditions specify lines by halving, also on the dual
space. The nonzero product of the edge pairings satisfies the second
condition. This proves the converse.

To compute $L\cap I$, assign to a flag the three-form
$\eta=p\wedge f$. The map from $f|_W$ to three-forms divisible by
$p$ is an isomorphism. At a vertex the three resulting forms sum to
zero, and **any** triple of divisible forms summing to zero arises.
Indeed their space has dimension $18-9=9$ since
$p_1\wedge\Lambda^2V^*+p_2\wedge\Lambda^2V^*$ has dimension $6+6-3=9$.
At opposite edge ends the forms are negatives of each other. External
values must vanish in $I$. This gives precisely the internal flow
criterion.

For a useful sufficient test, orient the edges and let $b_e$ be the
column of that edge in a cycle basis of the graph with $h$ independent
cycles. Every conserved internal flow has the form
$\eta_e=\sum_{j=1}^h b_{je}\eta_j'$ with constant three-forms $\eta_j'$.
If the columns $b_e\otimes p_e$ span a space of dimension $5h$, then
$p_e\wedge\eta_e=0$ implies $p\wedge\eta_j'=0$ for every $p$ and $j$
by linearity. Hence all $\eta_j'$ vanish. For a theta graph the cycle
columns on the three directed paths can be taken as $(1,0),(-1,-1),(0,1)$.
Subtracting successive momentum columns on each path gives exactly
the ten columns of the [theta determinant](../../../collaboration/endpoint_moment.md)
up to signs. Full determinant rank thus suffices at **every** choice
of the initial currents with noncollinear vertex data.

## Consequence for the scalar graph support at all loop orders

Consider a connected trivalent graph with its external positions fixed.
Allow independent balanced external momenta and positive resistances,
and use the holomorphic Kirchhoff currents. Whenever the bare scalar
density is nonzero as a function of these data, **multiplication by
the full polarized numerator cannot make it identically zero**.
This refers to the unintegrated density, before symmetrizing the
external positions. In particular the three-form test does not give
extra identically vanishing graphs on the scalar support.

Indeed the [exterior extraction](../../../VERIFY.md#b2--reduced-density)
uses, for each holomorphic coordinate $i$, the edge one-forms
$d\bar z_e^i-4y_e^i\,dt_e$, where $d\bar z_e^i$ denotes the vertex
difference and $y_e$ the edge current. Summing them over the cycles
eliminates the vertex differences. Thus nonzero exterior density
requires all $5h$ rows
$\sum_e b_{je}y_e^i\,dt_e$ independent, even before choosing the
projective gauge. Dependence already kills the exterior product,
regardless of the real-coordinate factor. This is the full-rank
condition of the preceding section with $p_e=\pm y_e$.

It remains to justify generic noncollinearity. Join the free ends of
all external flags to a common auxiliary ground. For every nonempty
set $S$ of original vertices with $\delta$ edges from $S$ to its
complement including ground, the induced graph has
$$
 e_S=(3|S|-\delta)/2,\qquad h_S\ge e_S-|S|+1
$$
edges and independent cycles, respectively. Extend a basis of those
cycles to one for the full original graph. Their $5h_S$ independent
rows are supported on only $e_S$ coordinates. Thus $e_S\ge5h_S$.
If $\delta\le2$, this would require $3|S|/2\ge5|S|/2$.
Every cut to ground therefore has size at least three.

By the edge version of the disjoint paths theorem, any chosen vertex
has three edge-disjoint paths to ground. Trivalence makes their
interiors vertex-disjoint, and their last flags distinct. Delete the
auxiliary ground. On these three arms take unit resistances and let
every other internal resistance increase to infinity. Inject a
dipole on the first and third terminal flags and another in a
different holomorphic coordinate on the second and third flags.
An arm can consist just of the starting external flag.
For each dipole the path flow gives a competitor of bounded energy,
so the minimizing currents outside the arms tend to zero. Conservation
on the remaining tree then forces the unique path flows. The two
local currents at the chosen vertex are independent in the limit,
and hence already at some finite resistances.

The required minors are rational functions of the data, so the
noncollinearity conditions at the finitely many vertices hold
simultaneously on a dense open set. It meets the open set of
nonvanishing scalar density. The zero criterion now proves the claim.
A special assignment with a collinear vertex remains excluded even
when the scalar factor is nonzero.

## Exact zero test for an individual polarization

One can check a **particular** assignment of nonzero tests without
constructing the vertex tensors. Continue to assume two independent
momenta at each vertex. Allow the three-form flow above to have
external values, still with sum zero at every vertex. On each external
flag constrain $\eta=p\wedge f$ as follows.

* For a vector $u$, require $\iota_u f=0$ on $W$.
* For a potential $\alpha$, require $f|_W$ divisible by $\alpha|_W$.

Then the evaluated numerator vanishes **if and only if** this system
has a nonzero solution. Indeed, each rule prescribes a three-dimensional
isotropic subspace of the six flag generators. These are exactly the
operators killed on the left by the local evaluation, by applying
$D_f$ to the opposite coefficient type. The second condition uses the
fact that $[c\wedge f\wedge p\wedge\alpha]=0$ for all $c$ precisely
when $p\wedge f\wedge\alpha=0$. Enlarge $I$ by all these external
subspaces to obtain $I'$ of dimension $9v$. The product of the edge
pairings and tests spans its left kernel. The preceding rank-one proof
applied to $L,I'$ gives the assertion.

In fact the dimension $d$ of the solution space satisfies
$$
 d\equiv e+\#\{\text{vector tests}\}\pmod2 .
$$
To see this, take complements to $H=L\cap I'$ in $L$ and $I'$. The
two complements pair perfectly. In their orthogonal complement choose
an isotropic space dual to $H$, by taking any dual basis and subtracting
half its pairings in the original basis of $H$. Apply the product of
these $d$ dual operators to the vertex product. This gives a nonzero
element, as seen by applying the original operators back. Its
annihilator consists of the original complement in $L$ and the new
dual space. Their sum intersects $I'$ trivially, so the edge and test
row pairs with this element nontrivially. Its parity $d$ must therefore
equal that of the row. This argument also works in every field of odd
characteristic where the displayed tests and nondegeneracy conditions
hold.

## The scalar and matrix of the Pfaffian

For each flag choose a basis $w_0,w_1,w_2,w_3$ of $W$, with dual
covectors $c^0,c^1,c^2,c^3$ read modulo $p$. Put
$$
 \lambda=g[p\wedge c^0\wedge c^1\wedge c^2\wedge c^3].
$$
Introduce three anticommuting variables $\xi_1,\xi_2,\xi_3$. The
following assignments identify the eight coefficient basis elements
with their exterior polynomials. In the last entry $(i,j,k)$ is a
cyclic order of $(1,2,3)$.
$$
 F(w_0)\mapsto1,\quad X(c^i)\mapsto\xi_i\ (i=1,2,3),
 \quad X(c^0)\mapsto\xi_1\xi_2\xi_3/\lambda,\quad
 F(w_k)\mapsto-\xi_i\xi_j/\lambda.                       \tag{2}
$$
Indeed the operators $D_{c^0\wedge c^i}$ generate these monomials
from $F(w_0)$ by left multiplication by $\xi_i$. For example the
product of operators $i,j$ sends $F(w_0)$ to $-\lambda F(w_k)$
and the product $1,2,3$ sends it to $\lambda X(c^0)$. The three
operators dual to these under the Clifford pairing, taken in the span
of the $D_{c^i\wedge c^j}$ with $i,j>0$, kill $F(w_0)$. By moving
them past the multiplication operators they act by left differentiation.

Use nine variables at each vertex, ordered by flags. Let $t$ be the
constant part of (1) under (2) and $B$ its quadratic part, so
$$
 t=g[c_1^0\wedge p_2\wedge c_2^0\wedge p_3\wedge c_3^0].
$$
Here the subscript on each covector names the flag and the superscript
is its basis label. The quadratic terms can be read directly.

* For variables in flags $a<b$ use the two-vector value in (1) on
  $w_{a,i},w_{b,j}$ and $c^0$ on the remaining flag.
* For a pair $\xi_i\xi_j$ in one flag, in cyclic order as in (2),
  replace that flag's $c^0$ in $t$ by $c^k$ and multiply by
  $-1/\lambda$ on the same flag.

For $t\ne0$ the entire polynomial is $t\exp(B/t)$. In fact the
nine independent annihilating generators have independent derivative
parts, since a pure multiplication killing a polynomial with nonzero
constant must vanish. Normalize the derivatives to the nine coordinate
derivatives. Each accompanying multiplier is forced by the linear
term of the equation to be $-\partial_i B/t$. The displayed exponential
solves these equations with the required constant, proving the claim.

Use the same bases on the two ends of any edge, so their values of
$\lambda$ are opposite. Identify the first end's variables with the
edge variables and the second end's with their negatives. In this
order, $K$ is extraction of the coefficient of the three edge
variables in order times the **first** $\lambda$. Equation (2) gives
$1/\lambda$ on each of the eight paired basis elements before this
multiplication and zero otherwise. The order of the two flags can be
changed using graded permutations.

Order the variables by internal edges first in contraction order, then
external flags in the desired order, always keeping the order $1,2,3$
within a block. Perform the edge substitutions and write
$$
 \sum_{\rm vertices} B/t=\sum_{i<j} A_{ij}\xi_i\xi_j,
 \qquad A_{ji}=-A_{ij},\quad A_{ii}=0 .
$$
For the external potential test $\alpha=c^0$ take no variables at its
flag. For the vector test $u=w_0$ take all three and multiply by
$\lambda$. Write $S$ for the ordered set of these selected variables
together with **all** internal edge variables. The desired numerator
in the convention of the [ordered Wick words](../../../collaboration/five_theta/check_physical.cpp) is
$$
 (-1)^{e(e-1)/2}
 \left(\prod_{\rm vertices}t\right)
 \left(\prod_{\rm edges}\lambda_{\rm first}\right)
 \left(\prod_{\rm vector\ tests}\lambda\right)
 \operatorname{Pf}(A_{S,S}).                              \tag{3}
$$
Here the Pfaffian is the alternating sum over pairings in the given
order, zero in odd size. This follows directly by expanding the
exponential. The sign in front converts to the convention that the
rightmost odd derivative acts first. Indeed (2) reorders the odd
letters to the edge list followed by the surviving odd letters.
Successive left derivatives applied in the reversed list give one
additional reversal of the $e$ contracted letters. For the explicit
theta code, within a vertex with two internal vector letters the
local word sign is opposite to their sign in (1). With one internal
vector letter the signs agree if the external letter is put last.
Across vertices the code sorts only the internal vector letters by
their tails. Thus if $m_a$ is the internal vector count at vertex $a$,
the difference in signs has exponent
$\sum_a\binom{m_a}2+\sum_{a<b}m_am_b=\binom e2$: the external
vector count at each vertex equals $m_a$ modulo two. At $e=13$ the
overall sign is positive.

These basis tests suffice for arbitrary coefficients by choosing the
basis at each external flag. For noncollinear vertex data, $t\ne0$ at
every vertex for generic bases, because $p_2,p_3$ in (1) are
independent. The two ends of an edge share a basis, yet neither
nonzero condition is identically false when the bases vary. A
self-loop would force a zero momentum on its third flag and is
excluded here. If a selected test forces a zero constant, deform the
tests by an indeterminate in generic directions, use (3), cancel
common factors, and specialize. The result is regular by the original
polynomial contraction. Equivalently one can take all coefficients
in a single generic chart by replacing the external selections using
(2), followed by multilinearity.

## Checks against the cubic words

The [replay](pointwise.py) chooses a conserving integer momentum list
and positive Schwinger times on each shape, uniform on each path with
the same total time on all three paths. It keeps the first such seeded
sample satisfying the nondegeneracy, external chart and arithmetic
conditions in the script. At each external slot the test vector and
potential share the same transverse coordinate label. The computation
uses two independently drawn sets of internal and external basis
completions. Each of the 512 choices having odd form count is compared
with the [original letter sums](pointwise.cpp) modulo 1009. The
[receipt](pointwise.json) gives the nonzero counts in order of one,
three, five, seven and nine forms. This checks the signs and factors
in 5,120 comparisons, independent of the general proof.

The script separately builds the three-form divergence matrix with
$12\cdot 10=120$ rows and $13\cdot 6+10\cdot 3=108$ columns. Its
nullity test covers all 1,024 choices on each graph, including the
other parity. Among the 2,560 odd form counts across the five graphs,
2,506 have nullity zero and 54 have nullity two. The zero or nonzero
decision agrees with the original Wick contractions in every case
over the chosen field. A zero residue alone does not imply a rational
zero.

### Simultaneous nonvanishing over the rationals

Keep those same momentum lists and Schwinger times. Use general
external bases in place of the coordinate tests. On each shape the
script finds a single chart with all 512 Pfaffians nonzero modulo
1009, also checking their squares by ordinary determinants. The
potential test at each slot is its new $c^0$, the vector test its
new $w_0$. To lift the data, retain the integer momentum list and
the integer representatives of the generated covectors $c^i$, then
take the dual basis over the rationals. All basis and vertex
denominators are units modulo 1009, so reduction recovers exactly
the tested data. The nonzero residues therefore prove simultaneous
rational nonvanishing, hence generic nonvanishing. The five cases
with one, three, five, seven and nine form counts on each shape give
$10+120+252+120+10=512$ numerator values. Multiplying by the scalar
density preserves nonvanishing since the theta determinants are
nonzero. The other 512 choices per shape vanish by parity.

Run with C++17, Python, NumPy and python-flint from this directory.

~~~sh
g++ -std=c++17 -O3 -ftrapv pointwise.cpp -o /tmp/fixed-words
OPENBLAS_NUM_THREADS=1 python3 -B pointwise.py /tmp/fixed-words | cmp - pointwise.json
~~~

The [independent calculation](../../../../../notes/reviews/2026-12-13-pointwise.md)
identifies the flow dimension with the exact nullity of the matrix in
(3), compares 224 rational tree evaluations and checks all 5,120
dense-frame incidence ranks.
