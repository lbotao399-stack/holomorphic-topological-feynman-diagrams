# The two-loop gauge equation on a balanced IIB stack

Use the [open signs](../../ce/README.md#the-inhomogeneous-ward-identity) and [annulus normalization](../README.md#the-two-disk-vertex) on $\mathbb C^5$. For $\mathfrak{gl}_{M|M}$ the defining trace below is the supertrace. The eight-open component at string order two is
$$
 O_2+\mathrm{mixed}_{2+4}+\mathrm{mixed}_{3+3}=Q_0P+\delta H .
$$
Here $O_2$ is the bare sum of the four theta graphs. On the odd gauge field $c$, $Q_0c=-c^2$. The differential $\delta$ contracts one closed field against the first disk through holomorphic divergence. The action uses $-P,-H$ in this projection. The [local recursion](recursion.md) extends the solution through the coupled equations, allowing higher disk couplings to vary. The [closed descendants](descendants.md) can be included while preserving this solution on restriction.

## One closed edge

The [order count](recursion.md#order-of-a-contact) leaves the four pure theta graphs and wheels with one closed edge. Indeed for a positive-loop contact made from classical disks and spheres, with only open outputs, the order is $L+c-v$ for $L$ geometric loops, $c$ closed edges and $v$ spheres. Any sphere on a contributing wheel needs at least three internal edges. At $L=1$ the absence of bridges forces every internal degree to be two. Thus there are six vertices, two first disks and four gauge cubics. A disk with only its two internal legs has zero momentum and kills the determinant. Higher-order tree terms are the right side of the equation.

Each disk has one internal **open** leg. Let $j$ be the number of its external gauge legs on the left, $1\le j\le3$, and $4-j$ the number on the right. Write $L,M,R$ for the lists of labels $0,\ldots,j-1$, $j,\ldots,j+3$ and $j+4,\ldots,7$ respectively in path order. For wave $i$, let $p_i$ be the incoming holomorphic momentum and $X_i$ the colour. A list in a determinant inserts its momenta in order. In a trace $X_L,X_R$ denote the corresponding ordered products. Alternate over the eight labels **without division** the following expression, taking $j=1$ for $2+4$ and $j=2$ for $3+3$.
$$
\begin{aligned}
 &\frac{\operatorname{tr}\!\left(
 [X_{j+3},[X_{j+2},[X_{j+1},[X_j,X_L]]]]X_R\right)}
 {720\,j!\,(4-j)!\,(1+\delta_{j,2})}\\
 &\qquad{}\times
 \det\!\left(\sum_{\substack{i\in L\\\mathrm{left\ disk}}}p_i,p_M\right)
 \det(p_L,4p_j+3p_{j+1}+2p_{j+2}+p_{j+3},p_R).
\end{aligned}
$$
Here the Kronecker delta counts the extra symmetry exchanging equal disks. Taking $j=3$ gives the same alternating cochain as $j=1$. Include it only once.

To derive the sign, order the six open legs on the disks as the lists $u,v$, each with internal leg last. The closed momentum $q$ is minus the sum of $u$ and the sum of $v$. In the divergence pairing, omit one undifferentiated leg from each disk. Number the legs locally from zero. The term omitting the first legs is
$$
 \det(q,u_1,\ldots,u_j,v_1,\ldots,v_{4-j})
 =(-1)^{5-j}\det(u_0,\ldots,u_j,v_0,\ldots,v_{3-j}).
$$
All permutations of the two lists give the same kinematic factor after their exterior signs. This leaves the symmetrized trace on each disk. The tree heat pullback has sign $-1$, giving precisely the fixed annulus split $(-1)^j$. The [hexagon heat factor](../../../../type-i/README.md#the-hexagon) has the same minus and volume $1/120$. Place the four cubic flags in external, incoming, outgoing order between the two disk words. Moving the five internal open pairs past the external flags gives $(-1)^j$. The signs therefore multiply to $+1$. The trace contraction propagates the left product by four commutators. The external permutations absorb the trace symmetrizations, leaving the two spectator factorials.

For the six consecutive sources (left total, four single momenta, right total), let $S_i$ be their partial sum through vertex $i$, starting at zero. At edge fractions $x_i$ summing to one the outgoing current is
$$
 y_i=S_i-\sum_{\substack{k=0,\ldots,5\\\mathrm{cycle\ edges}}}x_k S_k .
$$
The last element of $u$ is $-y_0$, that of $v$ is $y_4$, and $q=y_5$. The second determinant uses only $-y_0$. The uniform simplex mean gives its displayed momentum divided by six modulo the left span. [disks.py](disks.py) checks the two disk alternations, all five tree splits, all six heat markings and the six simplex corners. [Results](disks.log).

## Local primitives

For each row, split consecutive labels into traces of the indicated lengths, multiply by the determinants on the indicated ordered sets, then alternate the labelled waves without division. The three rows of $P$ are

| Lengths | First minor | Second minor | Coefficient |
|---|---|---|---:|
| 7 | 01234 | 01256 | $-347/103680$ |
| 7 | 01234 | 01356 | $-107/69120$ |
| 2,2,3 | 01245 | 02346 | $-1/10368$ |

The following rows give $\delta H$. For $H$ itself, replace $p_0\operatorname{tr}(X_0)$ in the first minor by the one-form $\iota_\mu\nu$ divided by its disk coefficient $\kappa_1$. Here $\mu$ is a divergence-free four-vector, $\nu$ the holomorphic volume form and $\delta(\iota_\mu\nu)=\kappa_1\operatorname{tr}(dc)$. Keep this even closed field first, then alternate the remaining seven labels. The product rule for polarization sums over all eight choices of the sewn singleton. There is no further factorial.

| Lengths after sewing | First minor | Second minor | Coefficient |
|---|---|---|---:|
| 1,1,6 | 01234 | 12567 | $1/5760$ |
| 1,1,6 | 01234 | 24567 | $-1/11520$ |
| 1,1,6 | 01236 | 23457 | $-1/34560$ |
| 1,1,6 | 02345 | 13467 | $1/8640$ |
| 1,2,5 | 03456 | 12457 | $1/6912$ |
| 1,2,5 | 01234 | 34567 | $-1/6912$ |
| 1,2,5 | 03456 | 12347 | $1/3456$ |
| 1,3,4 | 01245 | 34567 | $1/3456$ |
| 1,3,4 | 01246 | 13457 | $-1/3456$ |
| 1,3,4 | 01245 | 13467 | $1/1728$ |

[sewing.py](sewing.py) computes the [theta kernels](../../../../type-i/open_theta.py) and [oriented colour contractions](../../../cs-class/colour.py). Each empty trace contributes zero. The divisor for paths of lengths $p,q,r$ is twice the product of the multiplicity factorials of the distinct lengths. Map every product of cyclic words to consecutive traces by all rotations and all assignments of equal lengths. Eliminate the last momentum, then identify each five-minor with its signed complement in seven columns. For two-column minors $m_{ij}$ straighten nested pairs by
$$
 m_{i\ell}m_{jk}=m_{ik}m_{j\ell}-m_{ij}m_{k\ell},
 \qquad i<j<k<\ell .
$$
The resulting standard monomials are independent by their leading terms on a generic two-row matrix. The complementary minors sweep the same cone by taking the annihilator of a five-plane. Trace permutations are independent on arbitrarily large even blocks by matrix-unit cycles. This proves a polynomial identity in formal traces and hence at every balanced rank.

Inserting a product into slot $i$ of a seven-letter row carries $(-1)^{i+1}$ and replaces its momentum by the sum of the two momenta. The differential preserves trace count. The $2,2,3$ row maps entirely into $2,2,4$. For the one-trace sector, invariant symbols at derivative degree ten are spanned by products of two determinants. Before balancing, 105 pairs cover all seven labels. Allowing undifferentiated fields gives 21 pairs after eliminating the last momentum. Exact column reduction gives

| Gauge image | Rank | With both mixed terms | Required coefficients |
|---|---:|---:|---:|
| Every gauge input differentiated | 2 | 4 | $1,1$ |
| All local gauge terms | 3 | 5 | $1,1$ |

Thus the single-trace test forces both exchange weights. A closed-to-gauge replacement can produce at most five gauge letters in a new trace. It cannot contribute a lone eight-letter trace. The [replay](sewing.log) checks the residual in every monomial, including all three-trace rows.

## The missing eleven-wave response

Apply the rooted hexagon $Q_1$ on the [same eleven inputs](../README.md#a-nonzero-balanced-ward-response). The singleton terms give zero. An exterior singleton has traceless colour and an internal singleton ends in a commutator. For the other traces the centralizer is killed by the first adjoint action. Both spokes in the two-dimensional block give zero by the [eight-cochain character calculation](../../sl2/README.md#why-the-middle-term-vanishes). On every complementary index the two spokes must be adjacent on the same trace, since the other six letters are supported on the block. The [root integral](../../small-matrices/README.md#inserting-the-theta-graphs-into-the-hexagon) therefore needs just one off-diagonal block multiplied by $N-2=-2$ at superdimension $N=0$.

| Input to $Q_1$ | Result divided by $82489/1080$ |
|---|---:|
| $O_2$, one trace | $-11$ |
| $O_2$, three traces | $8$ |
| Mixed $2+4$ | $-224$ |
| Mixed $3+3$ | $32$ |
| $-Q_0 P$, one trace | $203$ |
| $-Q_0 P$, three traces | $-8$ |
| $-\delta H$ | $0$ |

In particular
$$
 Q_1O_2=-\frac{82489}{360},\qquad
 \frac{82489}{1080}(-11+8-224+32+203-8)=0 .
$$
[insert.py](insert.py) integrates the components separately. In its integer arrays each matrix is a signed partial permutation. The spoke trace has magnitude at most one, and each other trace at most two. The code bounds the sum of absolute integer coefficients times the trace bound and the number of placements before accumulation. It checks the bounds on momentum elimination and the remaining grouped sums before arbitrary-precision evaluation. [Exact values](insert.log).

## Replay

Use Python 3.10 or newer with NumPy, SymPy, NetworkX and python-flint in this directory.

~~~sh
./replay.sh
~~~
