# Independent rank-two check of the first quantum kernel

The [endpoint theorem](../../explore/twisted-holography-N4/finiteN_k2/quantum-brane/onset.md)
uses the distinction between cohomology of the chain kernel and
the kernel on cohomology. I checked the entire possible incoming
zero-jet space, with explicit closed free trace lifts of its cycles.
[Independent verifier](2026-12-13-quantum-endpoint.py) ·
[Exact preimages](2026-12-13-quantum-endpoint.json)

## The connecting map

Take $k$ positive auxiliary flavours, put $r=k+1$, and let
$L=r(2+r)$. At level $2L$ let $K$ be the kernel of the integration
map on chains and let $K_+$ be its subspace with at least one
holomorphic derivative. Positive-order terms increase each jet
count by their order. Thus $K_+$ is a subcomplex and the quotient
retains just the zero-jet differential $Q_0+\Delta$.

Every term of $K_+$ has fewer than $L$ physical letters. Filter by
increasing odd weight, then within a fixed weight by decreasing
letter count. These are bounded filtrations at fixed level.
On the final graded space only $\Delta$ acts. The
[auxiliary comparison](../../explore/twisted-holography-N4/finiteN_k2/determinant-sector/general-flavour-endpoint/recovered_comparison.md#10-exact-onset-all-degree-boundary-case-and-physical-range)
gives zero cohomology for this graded kernel. Here integration is
onto at each letter count by the normalized determinant vacuum and
trace generation. It follows that $K_+$ is acyclic and setting positive
jets to zero induces an isomorphism on $H(K)$.

The only surviving auxiliary kernel at the given level uses $L$
scalar letters and has ghost number $1-r^2$. For a physical quantum
cycle, take its zero-jet part. It is $Q_0$-closed, separately at
every power of the loop parameter. A contribution to the connecting
map can only come from ghost number $-r^2$ in this zero-jet problem.
Indeed its differential would raise the ghost number by one. If
$n$ is the number of letters, at total odd weight $L$ their ghost
number is $n-L$. Hence $n=2r$. This reduction also works with a
numerical loop parameter by separating the classical ghost degrees
after taking zero jets.

If every such physical cycle is the evaluation of a closed free
trace combination, take the latter times the normalized empty
determinant vacuum as its preimage. The classical differential kills
it. Choose any lift of the remaining positive-jet terms in positive
jet degrees. The differential of the combined lift belongs to $K_+$
and is therefore exact in $K$. This proves that the connecting map
is zero. Exactness gives surjectivity of the quantum map and identifies
its kernel on cohomology with the full rectangular auxiliary space.

## Independent trace calculation

At zero jets use the seven nonempty subsets of $\{1,2,3\}$ as
letter labels. A label contributes one unit in each of its indicated
odd-weight coordinates. The two-index letters are odd and the other
four are even. In the [Taylor convention](../../code/holography/bg_words.py)
the single-index letters are closed and
$$
 Q_0 X_{ij}=[X_i,X_j]\quad(i<j),\qquad
 Q_0 X_{123}=-[X_1,X_{23}]+[X_2,X_{13}]-[X_3,X_{12}].
$$
Here the commutators use ordinary matrix multiplication because each
has an even first argument.

The verifier uses no producer code. For each possible multiset it
labels all $n$ occurrences and runs over the permutations of the
index contractions. The cycles of a permutation give the traces.
This spans all physical invariants by polarization and the invariant
contraction theorem. To obtain the free basis the code canonicalizes
each cycle with the sign of moving its odd prefix letters past its
odd suffix letters. It discards cycles with a negative stabilizer,
then orders the trace factors with the graded sign and drops repeated
odd factors. The free differential $d$ replaces one letter at a time
by its two-letter commutators, using the parity of the preceding
letters.

Independently, to form evaluation $E$, assign one of two colours to
each occurrence. In every trace, each letter has the colour of its
own position as row index and the next position's colour as column
index. Restore graded order on the matrix entries and discard
repeated odd entries. The physical derivative expands each matrix
commutator with an independent summed middle colour. On every
basis element this gives $Q_0 E=E d$.

For each integer matrix $M$, the Gram matrix $M^{\mathsf T}M$ has
the same rational kernel, by the sum of squares identity. The code
computes both ranks in the identity
$$
 \dim E(\ker d)
 =\operatorname{rank}(d^{\mathsf T}d+E^{\mathsf T}E)
   -\operatorname{rank}d
 =\operatorname{rank}E-\operatorname{rank}(Q_0 E).
$$
The first equality follows by subtracting $\dim(\ker d\cap\ker E)$
from $\dim\ker d$. The second is the exact lift test.
The code also takes an integer nullspace of $d^{\mathsf T}d$,
removes common factors, checks each vector directly under $d$ and
selects independent evaluated columns. These preimages therefore
span all the physical cycles, including boundaries.

| Flavours | Weight | Free dimension | Free rank | Physical dimension | Physical rank | Closed lifts selected |
|---:|:---|---:|---:|---:|---:|---:|
| 1 | 4,4,0 | 1 | 1 | 1 | 1 | 0 |
| 1 | 4,3,1 | 13 | 12 | 8 | 7 | 1 |
| 1 | 4,2,2 | 40 | 31 | 24 | 16 | 8 |
| 1 | 3,3,2 | 82 | 65 | 48 | 33 | 15 |
| 2 | 6,6,3 | 20 | 20 | 4 | 4 | 0 |
| 2 | 6,5,4 | 118 | 115 | 28 | 25 | 3 |
| 2 | 5,5,5 | 306 | 291 | 76 | 65 | 11 |
| 3 | 8,8,8 | 22 | 21 | 5 | 4 | 1 |

The first seven rows agree with the
[original table](../../explore/twisted-holography-N4/finiteN_k2/quantum-brane/endpoint.json).
Each component of a possible weight is at most $2r$ and their sum
is $r(2+r)$. Permutations of the three odd coordinates preserve
the differential with the induced exterior signs, so the displayed
weights suffice. Counting all such permutations gives physical
cycle dimensions $75,29,1$ at the three indicated incoming degrees.
These counts are before quotienting by physical boundaries.

At $k=3$ only the even top letter $b=X_{123}$ can appear. Vanishing
of $Q_0 f(b)$ forces the derivative of $f$ to vanish along every
matrix commutator by varying the independent one- and two-index
entries. Commutators span the traceless matrices, so $f$ is a
polynomial in $\operatorname{tr} b$. The homogeneous incoming lift
is a multiple of $(\operatorname{tr}b)^8$, also obtained in the
last row. For $k>3$ one has $r(2+r)>6r$, excluding any incoming
weight.

## Reading the lift receipt

Each selected preimage is a list of integer coefficients paired
with trace words. Spaces separate trace factors and dots separate
letters within a trace. For example `1.12 12 123` denotes
$\operatorname{tr}(X_1X_{12})\operatorname{tr}(X_{12})\operatorname{tr}(X_{123})$
in that order. Run from this directory with python-flint installed.

~~~sh
python -B 2026-12-13-quantum-endpoint.py
~~~
