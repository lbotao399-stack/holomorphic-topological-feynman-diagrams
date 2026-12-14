# Fixed matrix sizes for the 188 integrated bare graphs

Keep the physical alternation and original symmetry factors of the
[known six-loop terms](shift.md#exact-subtraction). Allow arbitrary
balanced momentum and traceless matrix inputs. The graph tensors span
the entire real contact space at **every fixed matrix size**, with
dimensions $4,7,8$ at $N=2,3,\ge4$ respectively. Their span using
only rational linear combinations has the following exact dimensions
conditional on a question about two real numbers.

Use the [period convention](../bipartite/README.md)
$$
 V=\operatorname{span}_{\mathbb Q}(1,\pi^2,\pi^4),\qquad
 Z=\zeta(3)-\tfrac{2}{21}\pi^2\log2,\qquad
 K=4\beta(4)+\tfrac{\pi^2}{6}\beta(2),
$$
where $\beta$ is the Dirichlet beta function. Bars denote cosets
in $\mathbb R/V$. When the two cosets span a line, put
$t=\overline K/\overline Z\in\mathbb Q$ if $\overline Z\ne0$
and $t=\infty$ otherwise. Define
$$
 t_1=\frac{175243264}{41170555},\qquad
 t_2=\frac{5257822208}{1301505545}.
$$

| Size | Both zero | Line, $t=t_1$ | Line, $t=t_2$ | Other line | Independent |
|---|---:|---:|---:|---:|---:|
| $2$ | 12 | 15 | 15 | 15 | 17 |
| $3$ | 21 | 24 | 25 | 25 | 26 |
| $\ge4$ | 24 | 28 | 28 | 29 | 30 |

At size one all answers are zero. The table makes no assumption
on which column describes the physical constants. These are results
on a specific integrated family. The other 4,232 graphs still enter
the sixth-order calculation.

## Direct coefficient extraction

The [script](known.py) evaluates the tensors by polynomial identities,
independently of the [finite matrix reconstruction](../../../../notes/reviews/2026-12-13-cartan-shift.md).
Take $x=[01],y=[02],z=[12]$ in the
[momentum convention](../tensor/README.md#1-how-to-read-the-answer).
These are algebraically independent since for $x\ne0$ one may use
$(1,0),(0,x),(-z/x,y)$ as the first three momenta. Thus one may
check sextics as vectors of 28 ordinary monomial coefficients.

Use matching one. For each of the 24 signed assignments $w$, the
original slots in positions $0,1$ of the new order are
$a=w^{-1}(0),b=w^{-1}(1)$. The original partner of zero in
this partition is $a+b$ when $ab=0$, and $6-a-b$ otherwise.
Apply this color to the permuted source polynomial in its archived
order, using $[03]=-x-y,[13]=x-z,[23]=y+z$. After summing,
take the coefficients of
$$
 xz^5,\quad xyz^4,\quad xy^2z^3,\quad x^3z^3.
$$
The matrix with rows $D,B,C,S$ of matching one on these four
monomials has determinant $-49152$. Invert it, reconstruct all
28 monomial coefficients, and check them against the original sum.
The [receipt](known.json) covers $188\cdot5\cdot7\cdot28=184240$
such scalar comparisons. The other matchings follow by alternation.
Restore the automorphism divisor. All five redundant color
coordinates also agree separately on every graph and period.

To generate each integrated tensor, run here with Python, SymPy,
python-flint and the dependencies of the [shift calculation](shift.py).

~~~sh
python3 -B known.py --rows /tmp/integrated188.jsonl | cmp - known.json
~~~

Each line gives the graph index and 23 rows, in order of powers
$0,2,3,4,5,6$, with columns $D,B,C,S$ omitting $S$ at power
zero. Each row lists the five coefficients in order
$1,\pi^2,\pi^4,Z,K$ in the common units $(\epsilon\pi\nu)^3$.
Expanding $Z$ into its two terms gives exactly the same
188-graph hash as the matrix calculation.

## The part with periods in the first three columns

The 182 graphs without mixed terms have rational coefficient
rank 67. On retaining only power six their rational rank is ten
by elimination. Thus the kernel at power six realizes all
$3\cdot19=57$ lower coordinates freely. In particular the three
coefficients at powers four and five can be independently
prescribed for all four momentum columns. The period basis of
$V$ is independent by transcendence of $\pi$.

At size $N$ let $a,b$ be the four columns of the even and odd
parts after evaluating the powers of $N$, respectively. By the
[trace identities](resolve.md#fixed-matrix-sizes) keep all eight
entries for $N\ge4$. At size three keep the first three entries
of each and the sum of the last entries. At size two keep the
first three entries of $b-2a$ and again the sum of the last
entries. Hence the unmixed family gives the first column of the
table and already suffices for the real ranks. To compute any
extra rational dimensions it suffices to reduce the other six
rows modulo $V$.

## The mixed rows at fixed size

Write $U,W$ for the six by 23 matrices multiplying $Z,K$ in
graphs $59,60,61,286,287,288$. Their stacked row basis $E$ in
reduced echelon form has six pivots, at zero-based indices
$0,3,6,10,11,12$. Put $U=AE,W=BE$ so $A,B$ are the pivot
columns. Before any size specialization the
[pencil computation](../../../../notes/reviews/2026-12-13-cartan-shift.md#sharp-rank-of-the-integrated-graph-family)
shows $A+tB$ has rank five except for rank four at $t_1,t_2$,
with $B$ used at infinity. The concatenation of $A,B$ has rank six.

Let $D_N$ be $E$ evaluated at size $N$ by the trace rules above.
For the moment use all eight entries before the low-size rules.
The left kernel is spanned by
$$
 k_N=(-96N^2,-32(N^2-3),N^2,-6,32,14)^{\mathsf T}.
$$
Indeed $k_N^{\mathsf T}D_N=0$ and the minor on zero-based rows
$0,1,2,4,5$ and columns $0,1,3,4,7$ equals $N^{18}/48$.
The actual reduced sizes three and two give ranks four and
three by substitution. At three $k_3$ remains in the left
kernel. At two we also have the left null vector
$k'=(768,-560,1,0,0,0)^{\mathsf T}$.

Solve for the quadratic polynomial column $h(t)$ satisfying
$(A+tB)h(t)=0$ by equating coefficients of degrees zero
through three. The resulting 24 equations in 18 coefficients
have nullity one. The primitive integer solution is recorded in
the receipt, with columns of increasing degree. The dot products
$k_N^{\mathsf T}h(t)/(N^2-4)$ and $(k')^{\mathsf T}h(t)$,
up to nonzero rational factors, are respectively
$$
 \begin{aligned}
 &41976655825t^2-367980911040t+805037932544,\\
 &52164937851120575t^2-435294371074928640t+908023196312141824 .
 \end{aligned}
$$
Both discriminants are positive nonsquares. Neither form vanishes
at a rational point, also at infinity by the leading coefficient.
Consequently at every ordinary pencil parameter the row hyperplane
of $A+tB$ together with the left kernel of $D_N$ spans all six
coordinates. Multiplication by $D_N$ therefore gives rank $5,4,3$
in descending size order.

For an exceptional parameter $t_i$, take the two right kernel
vectors of $A+t_iB$. Pairing each with $k_N$, the monic greatest
common divisor of the resulting polynomials in $N$ is $N^2-4$
at $t_1$ and $1$ at $t_2$. Thus for $N\ge4$ the row space never
contains $k_N^{\mathsf T}$, preserving rank four. At sizes two
and three direct multiplication gives ranks $(3,3)$ at $t_1$
and $(3,4)$ at $t_2$.

Finally suppose the two cosets are independent. For $N\ge4$
the argument at zero and infinity shows multiplication by $D_N$
is injective on the row spaces of $A$ and $B$ separately. The
concatenation of $AD_N,BD_N$ therefore retains rank six. At sizes
two and three its rank is five by direct multiplication. Adding
these dimensions to the unmixed contribution proves the table.
