# Three inputs realize the full four-loop period span without an input jet

In the [bare fivefold convention](../../ward.md#orientation-and-the-normal-word),
use the defining trace pairing for $\mathfrak{gl}_N$ or $\mathfrak{sl}_N$.
For every $N\ge15$ and **every** prescribed total number of holomorphic
derivatives, including zero, the full three-input matrix elements of
$Q_4$ on rational data span
$$
 \mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5).
$$
Here $\zeta(s)=\sum_{k\ge1}k^{-s}$. The
[integer-pole bound](../../../../circuit-general/k5-boundary/four_dimensions.md#the-four-loop-cores-and-sharpness)
gives the inclusion in this space, also with original-edge current
marks by the [monomial convergence argument](../README.md#exact-integration-and-general-bounds-for-the-operator-and-square).
The following matrix elements prove the reverse inclusion. No linear
independence of the real numbers is assumed.

## Full matrix elements

Use the ordered product $\prod_{j=0}^2\operatorname{tr}(D_jc)$ with
$(D_0,D_1,D_2)=(E_{12},E_{23},E_{31})$, where $E_{ij}$ has entry one
at row $i$, column $j$ and all other entries zero. Take eleven wave
colours $S_0,\ldots,S_{10}$ around the directed cycle
$4\to5\to\cdots\to14\to4$ and $S_{11}=E_{15,15}$. For traceless
matrices take $S_{11}=E_{15,15}-I/N$. All cubic brackets kill the
central summand, also on internal contractions with the inverse
trace. Multiply the waves by independent odd parameters and read the
coefficient in their displayed order at the origin. Every unhit
input pairs to zero with every wave, including after holomorphic
differentiation. This isolates the entire contribution with three
spokes.

The entries of the wave row index **zero-based** coordinate covectors
in order $S_0$ through $S_{11}$. A covector $\lambda$ means the
exponential $\exp(\lambda\cdot x)$. The three columns are the
coefficients of $1,\zeta(3),\zeta(5)$ at zero input derivatives.

| Wave row | Rational | $\zeta(3)$ | $\zeta(5)$ | Sign |
|---|---:|---:|---:|:---:|
| $2,2,0,1,1,4,3,0,1,0,0,1$ | $-192278611329437/4519322615808000000$ | $-2380891561/20922789888000$ | $201029/1162377216$ | $+$ |
| $1,1,0,3,1,0,4,2,2,0,0,1$ | $-1460254859779/368924295168000000$ | $-9844301/929901772800$ | $1039/64576512$ | $+$ |
| $1,2,1,0,2,0,0,1,0,4,3,1$ | $10133357756309/753220435968000000$ | $11950109/332107776000$ | $-1009/18450432$ | $-$ |

The [receipt](check.json) gives the inverse rational matrix. Its
original determinant is
$$
 -\frac{23333772641}{1725266865358747177379168256000000000}.
$$
The signs follow from the [rational Euler bounds](../../../../circuit-general/high-four/lifts/README.md#recovering-all-170-cancellations).
For any larger prescribed derivative count apply the total derivative
in coordinate four that many times to the input product. At the
level of the integrand the sum of all three original spoke currents
in that coordinate equals one, by conservation and the wave row.
The Leibniz expansion therefore gives the same three numbers as
rational combinations at the prescribed count.

## From all interaction graphs to three paths

There are seventeen cubic vertices, eighteen internal edges and three
spokes. By the [sparsity bound](../../ward.md#orientation-and-the-normal-word)
deleting the root leaves a connected graph. Two parallel edges are
forbidden. A bridge in the augmented graph is impossible since removing
it keeps all four cycles on only twenty edges. An interaction vertex
with only one internal edge therefore has one input and one output.
Their disjoint supports make the bracket vanish. Thus the internal
degrees are two at fifteen marked sites and three at two branches.

At each vertex expand $\operatorname{tr}(X[Y,Z])$ by its two cyclic
orders. Reversing an order flips the tensor sign and the exterior sign.
Equivalently, for each choice use the vertex flag order of that term
itself with positive colour coefficient. Contracting a pair by the
inverse trace joins the two index lines in opposite directions.
Reading each resulting face therefore gives a defining trace in the
cyclic order of its marks. A nonzero face touching one of the three
disjoint directed cycles must contain that full cycle and no other.
Thickening the connected graph and capping the faces gives a closed
oriented surface with $17-18+F=2-2g$, where $g$ is the genus and $F$
the face count. Consequently $F=3$ and $g=0$. Every face contributes
one and no empty index loop occurs.

After suppressing the marked sites there are either three parallel
paths or two loops joined by a stem. In the second case each lobe must
carry an input, or an edge of the stem is a bridge. Hence the input
face has to be the exterior one. The lobe bounding the singleton face
then has at most one branch, three inputs and one output, violating the
minimum cycle length six.

In the remaining case the three paths are distinguished by their two
adjacent faces. Call the input face $D$, the eleven-wave face $L$ and
the singleton face $S$. The paths $A,B,C$ separate respectively
$(D,L),(D,S),(L,S)$. The branch $u$ with cyclic order $(A,C,B)$ and
the other branch $v$ with order $(A,B,C)$ are intrinsic. Orient every
path from $u$ to $v$. The directed faces traverse
$$
 D=A^+ B^-,\qquad L=A^- C^+,\qquad S=B^+ C^-,
$$
where a minus denotes reverse traversal. This parametrizes the ribbon
terms once. Indeed the three labelled faces fix every path and both
branches, so the stabilizer preserving the cyclic orders is trivial.
Summing over such labelled ribbon representatives incorporates the
automorphism divisor in the original graph sum.

## Enumeration and signs

Let $p$ count inputs on $A$, so $3-p$ lie on $B$. Split $A,B,C$ at
the inputs and list the six resulting chains in forward path order.
Write $w_e$ for the number of outputs along each. The six counts sum
to twelve. Each is at most four because deleting one complete chain
keeps at least three cycles on at least sixteen edges. On $A$ every
output is on $L$ and on $B$ every output is on $S$. If the singleton
is on $C$ specify its position among the outputs there. No other face
assignment remains.

Append the three spokes to this six-chain skeleton. For each nonempty
subset $I$ of these nine edges with cycle rank $h$, require
$$
 |I|+\sum_{e\in I\text{ internal}}w_e\ \ge\ 5h+1 .
$$
These tests suffice since omitting part of a chain makes its retained
parts acyclic attachments, unable to raise cycle rank. The
[enumeration](check.py) gives 53 choices at $p=2$, 39 at $p=3$ and
none otherwise. For each, the initial label on $L$ has eleven choices
and the initial label on $D$ three, giving 3036 labelled terms. The
three input rotations agree since their permutation is even and the
inputs carry no jet. This supplies a multiplier three.

Order the branches as $u,v$, then inputs in path order, then outputs
in path order and finally the root. Orient each spoke toward the root.
Use the positive cycle convention of [the repository](../../../../../code/htk/CONVENTIONS.md).
This gives the geometric factor $(-1)^4 K=K$. At the branches take
the cyclic orders above. At each marked site take the incoming edge,
mark and outgoing edge in that order if the mark lies on the forward
face. For the reverse face swap the last two slots. Let $\chi$ be
the permutation sign taking these seventeen successive triples to the
internal tail-head pairs in path order followed by the twelve outputs
in label order and three input derivatives in label order. The
[normal multiplier](../../ward.md#orientation-and-the-normal-word)
is $(-1)^{21}\chi$ and the left derivatives on the ordered product
give $(-1)^3$. This leaves precisely $\chi$ multiplying the positive
cycle cofactor, before the threefold input rotation.

## Exact polynomial reduction

In the [voltage cofactor](../../../../circuit-general/high-four/lifts/README.md#removing-four-subdivision-vertices-at-a-time),
subtract the preceding column at each output from the next, using
simultaneous differences along every chain. A difference column is the
cycle column of its chain in the four rows of the wave coordinate,
zero elsewhere. Hence in any one coordinate the selected chains must
be distinct and deleting them must leave the skeleton connected.
Indeed, for $k$ distinct selected chains the cycles vanishing there
are exactly the cycles in the deletion. They have dimension $4-k$
precisely when the deletion is connected. Equivalently evaluation
on the chosen chains has rank $k$.

For each wave row this leaves six candidates before input rotation.
In each of coordinates zero and one, four differences saturate the
four rows. The other three current coordinates are constant through
these eight output sites. The numerator at pole nine depends only
on thirteen time sums, one per group obtained by merging across those
sites. The [check](check.py) computes the full signed polynomial by
retaining the first time per group and setting all others to zero.
Polynomiality justifies this substitution. Two evaluations on the
original positive times per candidate check the full oriented cofactor.
Exactly one candidate in each row has identically zero numerator.
Each of the fifteen remaining candidates has prism skeleton.

For a monomial with group exponents $b_i$, let $g_i$ count times in
group $i$ and $\alpha_e=\sum_{i\text{ on }e}(b_i+g_i)$ for each of
the nine skeleton edges. The coefficient multiplies the
[ordinary prism period](../../../../circuit-general/assembly/periods.py)
at pole nine and powers $\alpha$ by
$$
 \frac{\prod_i(b_i+g_i-1)!/(g_i-1)!}{\prod_e(\alpha_e-1)!}.
$$
This is the Dirichlet integral first at fixed group total and then at
fixed chain total. The period table uses ordinary powers without
factorials. The [receipt](check.json) lists all surviving candidates,
including the zero polynomial in each row, with their signs and
individual fractions before the threefold multiplier.

From this directory reproduce with

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check.py | cmp - check.json
~~~
