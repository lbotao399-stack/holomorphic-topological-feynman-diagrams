# The constant rank coefficient at order six and every higher order

Use the [five-dimensional local equation](../../../../notes/5d-cs-all-orders/README.md) for the defining trace on $\mathfrak{sl}_N$ and the [sixth-order normalization](../README.md). The result for the constant power of the **formal rank variable** is
$$
 \boxed{[N^0]\frac{i_6}{(\epsilon\pi\nu)^3}
       =-\frac1{720}[p_0p_1]^6 f .}
$$
Equivalently the rank-independent coefficient of the unnormalized cubic is $1/(188743680\pi^{12})$. This statement extracts a coefficient of a polynomial valid on the ordinary matrix algebras. No gauge algebra at rank zero is required.

The result gives an exact signed sum over the previously pending assignments, even though no individual new scalar integral has to be evaluated. The other powers $N^2,N^4,N^6$ in the sixth-order coefficient are outside the result.

[Direct color and tree check](zero.py) · [Exact receipt](zero.json)

## 1. The determining inputs and the normalization

Write $\mu=\epsilon\pi\nu=-1/(64\pi^4)$. As in the original local equation, $f$ is the commutator trace, $D$ the anticommutator trace, $[pq]$ the holomorphic momentum determinant, and $a$ the first-order cubic coefficient with $a^2/\mu=-N^2/4$. Fix a square root of $\mu$ for bookkeeping and put $b=a/(N\sqrt\mu)$, so $b^2=-1/4$.

After factoring the indicated tensors, define the even and odd scalar coefficients by
$$
 i_{2j}=\mu^j C_{2j}(N)[p_0p_1]^{2j}f,
 \qquad
 i_{2j+1}=a\mu^j S_{2j+1}(N)[p_0p_1]^{2j+1}D.
$$
Then $C_0=S_1=1$. The complete coefficients through degree five in [the manuscript](../../../../notes/5d-cs-all-orders/README.md) and [the fifth-order calculation](../../order-five/README.md) are regular at $N=0$. Their constant terms in ascending order are
$$
 1,\quad 1,\quad -1/2,\quad -1/6,\quad 1/24,\quad 1/120.
$$
At sixth order regularity follows already from the original cyclic detector. The bare six-loop colors have no denominators in $N$, and the complete lower-loop contribution is polynomial in $N$ by [the finite assembly](../quadratic/assembly.json). Dividing by its determining differential $64$ introduces no rank denominator. This justifies using another input to extract the constant term of the full equation. The all-order proof below gives regularity separately.

Use now the ordinary matrix inputs and momenta
$$
 J=E_{11}-I/N,\qquad
 (X_0,X_1,X_2,X_3)=(J,J,E_{12},E_{21}),\qquad
 (p_0,p_1,p_2,p_3)=((1,0),(0,1),(0,1),(-1,-2)).
$$
In particular $[01]=[02]=[13]=[23]=1$, $[12]=0$, $[03]=-2$. Here $[ij]$ abbreviates $[p_i p_j]$ only. Each matrix is traceless for every ordinary $N\ge2$. The QME is used as an identity for **all inputs** after solving the preceding orders. This follows from [closedness and exactness in the local sector](../../order-five/README.md#why-the-finite-evaluation-determines-the-full-cubic). The two equal colors have distinct momenta. The two equal momenta have distinct colors.

## 2. A direct finite cancellation for every sixth-order loop placement

All relevant color records have either a single cyclic word or two traces of length two. Put $E=E_{12}$ and $F=E_{21}$. If the single word has $k$ copies of $J$ between $E$ and $F$ in cyclic order, the trace is
$$
 \operatorname{Tr}(EJ^kFJ^{2-k})=(-1/N)^k(1-1/N)^{2-k}.
$$
The two-trace value is $1-1/N$ for the pairing $(JJ)(EF)$ and zero otherwise. This uses ordinary matrix multiplication and $\operatorname{Tr}I=N$. For each order assignment multiply by $N$ **once per odd vertex**, as required by $a=bN\sqrt\mu$. All remaining vertex coefficients have no poles.

Evaluating the fixed colors and collecting powers gives the following exact check. Each assignment has twelve distinct placements of $E,F$ and two interchangeable copies of $J$.

| Geometric loops and decoration | Color placements tested | Nonzero polynomials | Smallest surviving exponent of $N$ |
|---|---:|---:|---:|
| Six, bare | 53,040 | 51,448 | 1 |
| Four, one order-two vertex | 6,000 | 5,600 | 1 |
| Four, two order-one vertices | 27,000 | 16,896 | 2 |
| Two, all decorations | 3,024 | 2,816 | 1 |

The replay uses [every original six- and four-loop color](../census/README.md) and computes the two theta colors by [the original inverse trace pairing](../calculate.py) for every weak composition of four. It checks the absence of **all nonpositive powers**, on each placement before collecting any graphs or applying any scalar integral. Restoring the two possible labelings of $J$ covers $178{,}128$ ordered placements. Neither momentum dependence nor symmetry weights can restore the missing rank coefficient. This is a direct finite proof of the cancellation at order six, independent of the general argument in Section 5.

## 3. Three tree terms

At the constant power put
$$
 C(x)=\sum_{j\ge0} C_{2j}(0)x^{2j},\qquad
 S(x)=\sum_{j\ge0} S_{2j+1}(0)x^{2j+1},
 \qquad x=\hbar\sqrt\mu.
$$
For the finite sixth-order argument truncate at degree six. For a pair of traceless matrices $A,B$ at momentum determinant $d$ the contracted cubic supplies
$$
 C(dx)[A,B]+bN S(dx)\left(AB+BA-\frac2N\operatorname{Tr}(AB)I\right).
$$
In deriving the pairing formulas one may initially retain $C_j(N),S_j(N)$. The multipliers below are regular, so their constant terms use just the displayed series. The three signed pairings are $(01)(23)$, $-(02)(13)$ and $(03)(12)$, with the ordinary trace on their outputs. The common tree sign does not affect the equation.

For $(01)(23)$, $[J,J]=0$ and the contractions of the traceless part of $2J^2$ with $[E,F]$ and $EF+FE-2I/N$ are respectively $2-4/N$ and $2-8/N+8/N^2$. Thus the first term is
$$
 (2N-4)b C(x)S(x)+(2N^2-8N+8)b^2 S(x)^2 .
$$
Since $[J,E]=E$, $[J,F]=-F$, $JE+EJ=(1-2/N)E$ and $JF+FJ=(1-2/N)F$, the other two terms are
$$
 C(x)^2-(N-2)^2 b^2 S(x)^2,\qquad
 -C(2x)-(N-2)b S(2x).
$$
The constant part of the sum therefore vanishes precisely when
$$
 T(2x)=T(x)^2,\qquad T(x)=C(x)-2b S(x).
$$
In degree $n>1$ the multiplier on the unknown coefficient is $2^n-2$. With $[x^j]T=t_j$, $t_0=1$ and $t_1=-2b$, this gives
$$
 (2^n-2)t_n=\sum_{j=1}^{n-1}t_j t_{n-j}.
$$
At degree six the right side is $-1/60-1/24-1/36=-31/360$. Division by $62$ gives $C_6(0)=-1/720$. The sign of $a$ cancels from this result.

## 4. Signed value of the unintegrated part on the original cyclic input

Return to the original matrix units $E_{12},E_{23},E_{34},E_{41}$ and the original four momenta in [the detector](../README.md). The scalar is the same because the cubic primitive is unique. In the convention of [the full determinant series](../logarithmic/README.md), write $I_a$ for the geometric period and $w_{a0}$ for its weight in the constant power. Subtracting the [completed finite channels](../links/repeated.json) gives
$$
 \boxed{\frac1{64\pi^3}\sum_{a\ \mathrm{pending}} w_{a0} I_a =
 -\frac{43768763687661569}{67404669696000000}
 +\frac{59602415144892031}{903864523161600000}\pi^2
 -\frac{1362008267}{98379812044800}\pi^4.}
$$
This sum uses the pending stream of 37,126 assignments on 4,024 graphs including the eight mixed assignments. The value is strictly positive. It lies between $127293593/10^{12}$ and $127293594/10^{12}$. The receipt proves the bounds by the alternating series through ten and eleven terms for each arctangent in $\pi=16\arctan(1/5)-4\arctan(1/239)$.

Alternatively remove only the complete trees, theta and decorated four-loop contributions. [The quadratic table](../quadratic/assembly.json) includes three bare ladders, which must be added back when making this subtraction. The **entire bare six-loop contribution** at $N^0$ before the detector division by 64 and after removing $\mu^3$ is
$$
 -\frac{330357414695983}{7945938000000}+\frac{2998089548227}{711659520000}\pi^2 .
$$
No separate value for a geometric period is inferred from either identity.

## 5. Why the cancellation persists at all orders

The same argument determines the constant terms for **every** even and odd cubic,
$$
 \boxed{C_{2j}(0)=\frac{(-1)^j}{(2j)!},\qquad
 S_{2j+1}(0)=\frac{(-1)^j}{(2j+1)!}.}
$$
We give a graphwise proof of the rank divisibility needed to apply Section 3 at every degree. It concerns the formal defining-trace solution of [the all-order local theorem](../../../../notes/5d-cs-all-orders/README.md).

### Counting scalar contractions and regularity

Assume regularity of the normalized coefficients at lower orders. A loop contribution to the new equation uses only those coefficients. On a positive geometric loop graph the four external inputs are on distinct bivalent vertices. Indeed deleting a vertex of internal degree at most one violates the internal bound $2e\le3v-4$ on the remaining vertices, since the complete graph counting the contact is tight. Self-contractions vanish and the original graph has no parallel internal pair by the same bound on two vertices. These exterior restrictions are unchanged by the holomorphic derivatives. Odd loop numbers vanish by the single real Gaussian parity, so a nonzero positive-loop graph has at least six vertices.

Let $k$ be the number of anticommutator vertices. Their coefficients supply $N^k$ before the remaining normalized couplings. On each internal edge expand the inverse pairing as the full matrix contraction minus the scalar term $I\otimes I/N$. Select the latter on $r$ edges. In the external inputs of Section 1 expand $J=E_{11}-I/N$, selecting the scalar subtraction on $s$ of the two occurrences. For the original cyclic matrix units take $s=0$. A selected identity at any commutator vertex gives zero. A surviving term starts with a factor $N^{k-r-s}$ and $2r+s$ incident identity flags.

Eliminate any anticommutator vertex with a marked identity. With one such flag its remaining two slots contract by twice the trace form, so join them. With two such flags the last slot receives twice the trace, so propagate an identity to the other end of that edge. With three flags the result is $2N$. These are just $D(I,X,Y)=2\operatorname{Tr}(XY)$, $D(I,I,X)=2\operatorname{Tr}X$ and $D(I,I,I)=2N$. If a propagated identity reaches a commutator or a traceless external matrix it gives zero. It can terminate nontrivially on an unselected $E_{11}$, at most $2-s$ times. A closed strand of trace-pairing contractions costs no negative power, since its value is the dimension $N^2$.

Write $d_1,d_2,d_3$ for the counts of the three eliminations, $q$ for the number terminated at an unselected $E_{11}$ and $m$ for the number of untouched anticommutator vertices. Counting marked flags by their **net removal** gives
$$
 2r+s=d_1+d_2+3d_3+q,\qquad
 k=m+d_1+d_2+d_3 .
$$
Consequently the remaining term carries at least the power
$$
 p=k-r-s+d_3=\frac{k+m-s-q}{2}.
$$
All contractions left use the ordinary full matrix pairing and unshifted matrix units. Expanding into traces gives only nonnegative additional powers of $N$, each empty trace being $N$.

First use this on the original cyclic determining input. Here $s=q=0$, and hence the result is regular, with an extra factor of $N$ whenever $k>0$. The tree graphs contributing to the induction obey this argument too, with $s=q=0$. At an odd formal order $k$ is odd since the geometric loop order is even. Thus after the constant detector division $2^w+(-1)^w-1$ at order $w\ge2$, the new odd coefficient can be divided by $a$, which is a nonzero constant times $N$, without introducing any pole. This establishes regularity for both normalized coefficients by induction. Scalar graph periods do not depend on $N$.

Now use the two $J$ inputs on a positive-loop graph. If $k\ge2$ then $s+q\le2$ gives $p\ge0$, with equality possible only for $k=2$ and $m=0$. For $k=1$ the single anticommutator vertex is incident to at most one external slot and no scalar internal edge, so $r=q=0$ and $s\le1$. Equality then requires $s=1$ and again $m=0$. The case $k=0$ has no scalar terms at all. Thus any candidate for the constant term has removed all anticommutator vertices, leaving at least $6-2=4$ commutator vertices and at most two external diagonal matrices.

### The remaining commutator contractions

We detail the trace test for the constant term of such a matrix network. All its internal pairings are full matrix pairings. Its external matrices are taken from two $E_{11}$, one $E_{12}$ and one $E_{21}$. Allow also direct traces between external slots created when vertices were removed.

Evaluate the same trace contraction on a vector space with one even basis vector numbered 1 and one odd basis vector numbered 2. Use the supertrace $\operatorname{str}A=A_{11}-A_{22}$, the graded commutator and the permutation sign $-1$ each time two odd factors pass one another. This is a device for evaluating a polynomial coefficient. The following verifies exactly which coefficient it computes.

Expand the ordinary tensor contraction into trace words by writing the commutators as differences and contracting matrix units. The graded calculation gives the same trace diagrams with the graded permutation signs. Indeed a matrix unit $E_{ij}$ has parity $|i|+|j|$ modulo two, with $|1|=0$, $|2|=1$. The inverse tensor for $\operatorname{str}(AB)$ is
$$
 \sum_{i,j}(-1)^{|j|}E_{ij}\otimes E_{ji}.
$$
It joins two slots by the same two index strands as the full matrix pairing. Moving homogeneous factors past one another uses the graded permutation. Equivalently, write each matrix unit as a column tensored with a dual row. Joining a row to a column gives the index delta, and closing an index strand uses one graded interchange, giving $\sum_i(-1)^{|i|}=0$. The inverse tensor above is precisely the insertion of the two oppositely paired strands. The graded permutation composes by ordinary permutation multiplication with the signs assigned to odd inversions, so expanding a trace bracket and following strands to their ends leaves just the supertraces and the permutation of the external inputs into trace order. This calculation replaces every empty trace $N$ by zero.

For the remaining traces take the exterior odd labels in the order $E_{12},E_{21}$. A different initial order changes only the common sign. In a nonzero trace word the odd matrices must occur together. If $E_{12}$ precedes $E_{21}$ the surviving diagonal index at the start of that word is 1, giving the ordinary trace. In the reverse order it is 2 and the minus of the supertrace cancels the odd interchange. A trace of $E_{11}$ factors has unchanged value. Thus the graded result is precisely the ordinary constant term up to the common sign, including products of traces.

In this two-dimensional graded space the diagonal basis may be taken to be $I$ and $H=(E_{11}-E_{22})/2$. The full pairing on them has matrix
$$
 \begin{pmatrix}0&1\\1&0\end{pmatrix}.
$$
A nonzero commutator trace needs exactly one $H$ and two off-diagonal inputs. A central slot kills the bracket, all diagonals commute, and an odd number of off-diagonal slots gives zero trace. But an internal edge at $H$ must pair it to $I$, which kills the other vertex. Therefore **each** commutator vertex needs a separate external diagonal input. There are at most two for at least four such vertices. This proves the vanishing of the remaining constant term graph by graph.

The order-by-order tree equation in Section 3 therefore holds as a formal identity. Since $t_1=-2b$ and $(2^n-2)t_n$ is prescribed for every $n>1$, its unique solution is $T(x)=\exp(-2b x)$. Separating the even and odd coefficients gives the claimed two formulas, equivalently $C(x)=\cos x$ and $S(x)=\sin x$. This argument uses no all-rank trigonometric ansatz for the physical coupling.

## Replay

From this directory, with Python, SymPy and python-flint:
~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B zero.py | cmp - zero.json
~~~
The test retains every rank term of every color before extracting its lowest exponent. It also recomputes the ordinary three signed tree contractions with the full rank-dependent trace correction, checks the recurrence through degree 100, and subtracts the two independent archive checkpoints. The linear combination in Section 4 is the only period information inferred here.
