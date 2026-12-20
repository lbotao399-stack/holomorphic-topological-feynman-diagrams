# Saturation in one simple gauge algebra

The [upper bound](README.md) is uniform in rank and component. The following family reaches it without any spatial jets in the input traces. It uses lengths growing at one distinguished pair of inputs. An [independent calculation](../../verification/v12graviton/README.md) uses quadratic operators at all the other inputs and gives the full coefficient for that family.

## Selecting one contact graph

Let $k=m-1$, so the required order is $n=2k-1$. Take
$$
G_m\star\big(G_{m-1}\star(\cdots\star(G_2\star G_1))\big)
$$
with the evident single product when $m=2$. Use fundamental traces. In each row take the indicated coefficient of $\operatorname{Tr}(\partial_L C/\partial\theta_I)^p$ in the independent triple for that trace.

| Input | $I$ | $p$ | Coefficient |
|---|---|---|---|
| 1 | 1 | $k+(k\bmod 2)$ | constant |
| 2 | 2 | $k+1$ | $\theta_3^{(2)}$ |
| $j=3,\ldots,m$ | 3 | $4$ | $\theta_1^{(j)}\theta_2^{(j)}$ |

At the upper bound no internal edges can occur. Keep $n$ ghosts, all first derivatives $\chi=\partial_{+\dot+}c$. None can come from the external traces. Each interaction supplies exactly one. The odd integrals give one row per edge from the [pair formula](README.md). Repetitions vanish, as do pairs between inputs of type 3. Exactly $1+2(m-2)=n$ allowed edges remain:
$$
12,\qquad 1j,\ 2j\quad (3\le j\le m).
$$
The coefficient requested in the table uses the $2$ end of the first edge and the $j$ end of every subsequent edge. It has absolute value one. Every exchange of two contacts swaps both two odd rows and two ghosts. In particular, permuting assignments of identical legs cannot cancel this coefficient by a sign. In components the first contact consumes $\gamma^1,\beta_1$. At each new trace the two contractions consume $\beta_1,\beta_2$ there and the matching scalars on the two old traces. The term with $b$ in this coefficient would need a second interaction vertex incident on the same ghost, or a ghost input. Both are excluded.

## Spatial kernel

For a colour specialization let $X,Y,Z$ denote the values given respectively to the undifferentiated $\gamma^1$ (only for $k$ odd), $\partial_{+\dot-}\gamma^2$ and $\partial_{+\dot-}\gamma^3$, using the supplied invariant form to view scalars as matrices. Set all other scalar jets to zero. There are $k$ contracted slots at each of the first two traces, one surviving scalar at trace 2 and two at each later trace.

At every node of the chosen bracketing the new trace is on the left. All ghost waves are parallel. The [singleton kernel](../chiral/products.md) has one determinant per ghost against the total remaining momentum on the left. The one-contact and two-contact simplex integrals are
$$
\int_0^1 (1-s)\,ds=\frac12,\qquad
\int_0^1 ds\int_0^{1-s}dt\,(1-s-t)=\frac16.
$$
The first derivative in direction $+\dot-$ must hit the surviving scalar on trace 2. If it hits a future contraction instead, the surviving scalar remains undifferentiated forever. Indeed it is in the right operand at every later node. A jet on a contracted right letter differentiates just its own displacement, whose current depends only on the new left operand and the new ghosts by current conservation. It cannot reach a different right spectator. Inductively the two new derivatives at each subsequent node hit the two surviving scalars on that trace, one apiece, with multiplicity two. The branch labellings cancel the factorial of the labelled vertices. The remaining spatial factor is therefore nonzero. This step excludes cancellation by terms in which a differentiated scalar is contracted again.

## Colour tensor

Let $d=2k+(k\bmod2)$ and use $SU(d+1)$, complexifying to evaluate the polynomial. With matrix units $E_{ij}$ and independent odd parameters $\xi_j$, take
$$
\chi=\sum_{\substack{1\le j<2k\\\mathrm{chain\ links}}}\xi_j E_{j,j+1},
\qquad
Z=\operatorname{diag}(\underbrace{1,\ldots,1}_{d},-d).
$$
For even $k$ take $Y=E_{2k,1}$. For odd $k$ take $X=E_{d,1}$ and $Y=E_{2k,d}$. These are traceless specializations. The extra diagonal entry in $Z$ enforces tracelessness even when $d$ is odd.

For two matrix arguments $P,Q$, the Hessian of the quartic trace is
$$
D^2\operatorname{Tr}(Z^4)[P,Q]
 =4\operatorname{Tr}\big((Z^2P+ZPZ+PZ^2)Q\big).
$$
The linear map on $P$ here commutes with the adjoint action of $\chi$. With the graded commutator one has $[\chi,[\chi,P]]=[\chi^2,P]$. Thus after contracting both legs at each new trace the $k$ connections between the first two traces are:

* one ordinary commutator with $\chi$,
* $k-1$ commutators with $\chi^2$, each composed with $P\mapsto Z^2P+ZPZ+PZ^2$.

Indeed the antisymmetrization of the two odd colours subtracts the two orders of the ordinary matrix commutators. Inverse trace pairings may be expanded in $E_{ij},E_{ji}$. The identity part in the traceless projection vanishes at the commutator. All omitted factors in this **nonvanishing test** are common and nonzero for $g\ne0$. They are powers of the fixed inverse metric scalar, the cubic coefficient, the spatial factors above and the multiplicities of derivatives of a trace.

The first trace sums the orders of its $k$ connections, cyclically with $X$ for odd $k$, cyclically alone for even $k$. The second sums all their permutations with $Y$. This follows by differentiating the matrix powers in the table. The $k-1$ quartic traces are interchangeable. Fix their order on the first trace, sum over the $k$ positions of the ordinary commutator and sum over every permutation on the second trace. The common multiplicity suppressed in this ordering is $(k-1)!$ before cyclic identifications.

## Sign of the full sum

Temporarily put an extra odd parameter on the left of $\chi$ at the direct connection to make all inserted matrices even. We need the coefficient of this parameter and $\xi_1\cdots\xi_{2k-1}$ in that order. Evaluate a fixed permutation by matrix completeness **before** assigning numerical indices. The two strands of each connection run in opposite directions. The expansion is a product of traces, with a commutator placing its matrix on one or the other incident face with opposite signs. A face means one of the closed index lines obtained by gluing the two traces in this way. For example, the direct tensor before the added parameter is
$$
\sum_{\substack{1\le i,j\le d+1\\\mathrm{matrix\ units}}}
[\chi,E_{ij}]\otimes E_{ji}.
$$

A face containing positive powers of $\chi$ and only $Z$ besides has zero trace by strict upper triangularity. For even $k$ the entire chain must therefore lie on the face containing $Y$. For odd $k$ the two matrix units $X,Y$ must belong to the same face, with the entire chain **between** $X$ and $Y$ in that order. Indeed $X$ ends at 1, $Y$ starts at $2k$, and the other segment is fixed at $d$. A face with just one of $X,Y$ and chain matrices cannot close. Mark the chain segment. Every allowed ordering of the commuting even insertions on it has coefficient $+1$ from the consecutive matrix units, and $Z$ acts there as the identity.

For clarity, label the successive corners of the first trace by $v_0,\ldots,v_k$. Connection $i$ runs from $v_i$ to $v_{i+1}$ with $0\le i<k$. Consecutive connections $i,j$ on the second trace force $v_i=v_{j+1}$ on the underlying strands. For the first and last connections $i,j$ of that permutation, impose the following joins:
$$
\begin{array}{c|c|c}
 &\text{joins}&\text{marked segment}\\ \hline
 k\text{ even}&v_0=v_k,\quad v_j=v_{i+1}&v_j\\
 k\text{ odd}&v_k=v_{i+1},\quad v_0=v_j&v_0
\end{array}
$$
For odd $k$ the corner $v_k$ is on the fixed segment at $d$. If the strands had closed $X$ and $Y$ separately these joins would equate the two segments and the term would fail the test.

A connection with neither end marked gives zero. If both ends are marked the two commutator terms cancel since the inserted matrices commute on the marked segment. Thus the first trace must alternate marked and unmarked corners. The left end contributes positive sign, the right end negative. There are exactly $\lfloor k/2\rfloor$ negative signs, regardless of the permutation. The increasing permutation forces $v_i=v_{i+2}$ and admits this alternation, so at least one permutation contributes.

Finally let $b$ count incident weighted connections at an unmarked corner class. Each one supplies $1+z+z^2$ for an eigenvalue $z$ of $Z$ on that class. The weight after summing its index is
$$
 d\,3^b+(d^2-d+1)^b
$$
or $3^b$ on the fixed class at $d$. Both are positive. A freely summed index can take the same numerical value as an index on another face. Such a coincidence creates no new join. All surviving permutations consequently have the same nonzero sign. This proves sharpness.

[Two integer implementations](colour.py) use the corner test and the unreduced commutator expansion, respectively. The latter tiles the consecutive chain by one interval of length one and $k-1$ intervals of length two. It sums all orders on both traces by matrix-unit multiplication. The [signed sums](colour.log) agree at $m=2,\ldots,7$:
$$
1,\quad -100,\quad -27,\quad 2\,966\,544,\quad
175\,719\,375,\quad -6\,421\,511\,114\,928.
$$
These integers are the indicated colour sums before the common factors, not physical coefficients.
