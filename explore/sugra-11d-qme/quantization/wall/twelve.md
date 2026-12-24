# The actual twelfth wall equation

Keep the [common coefficients through nine field strengths](../odd/through-nine.md#the-bulk-term)
before the final bulk flows. Let $R_{n,h}$ denote the interior defect at
determinant order $n$ on $h$ vectors, and $H_n$ the actual wall defect.
The [grading](heat.md#solving-the-equations-in-the-order-detected-at-the-wall)
gives $h+2w=29$ and $h+w=m+4$ at $n=12$, for $w$ field strengths and
power $m$ of $t$. The ordinary complex includes five translations.
$$
\begin{array}{c|rrrr}
 h&1&3&5&7\\
 w&14&13&12&11\\
 m&11&12&13&14\\
 h+5&6&8&10&12\\
 5(m-3)&40&45&50&55
\end{array}
$$

## All lower bulk insertions

The first possible nonzero vector counts at ten and eleven are
$17$ and $11$, respectively. The earlier interior equations hold in
all counts. In the interior identity on $h+1$ vectors the tree
inserting $R_{n,x}$ against an input with $i$ vectors requires
$x=h+2-i$. For $n=11$ one has $i=0,4$. For $n=10$ one has
$i\in\{0,2,4,6,8\}$. Thus through $h=7$ both defects are zero on
every required input. Odd loop number vanishes by reflection. At
two loops the only possibility is $R_{10,x}$ with eleven vector
cubics and thirteen edges, giving $x+22-13=x+9$ vectors.
Consequently
$$
                 d_0R_{12,h}=0\qquad (h=1,3,5,7),
$$
where $d_0$ is vector transport. At one and three the
[extension theorem](extension.md) applies since $6<8$ and at degree
eight $13=9+4\le9+6$. Use the
[translation comparison](branch.md#translation-comparison-at-fixed-count)
and add the two primitives with cancelling sign. They have zero
and two vectors, respectively. At this determinant order each
changes only its own interior component.

At the wall a tree on $R_{11,x}$ would require a
[missing order-one wall vertex](initial.md). A tree on $R_{10,x}$
has only wall leaves, so at least $x$ vectors survive. At $l>0$
loops let $b$ be the number of bulk vertices including the marked
defect, and $p$ the number of other bulk vertices of positive order.
Every potential lies in the bulk. Only edges with both ends in the
bulk can consume a bulk vector. Their number is at most $b-1+l$,
even when the induced graph is disconnected. The retained count
is therefore at least
$$
               x+2(b-1-p)-(b-1+l)=x+b-1-2p-l .
$$
For $(n,l)=(11,1),(10,1),(10,2)$ respectively use
$p=0,1,0$ and $b\ge1+p$. The lower bounds are $10,15,15$.
Thus no earlier bulk defect enters even at nine vectors.
At $n=12$ the only operation on the interior defect is the original
tree substitution $\Phi$ with
$$
            F\longmapsto t\left(D-\tfrac12
                 \operatorname{tr}(\partial JX\wedge\partial JX)\right).
$$
Here $F$ is the field strength, $JX$ the vector Jacobian, and
$D=B(\partial A\wedge\partial A)/2$ uses the full exceptional
gauge field $A$ and [wall pairing](heat.md). The common power is
$t^{m+w}=t^{25}$.

## The actual identity and simultaneous changes

Use $d,T,T_2,T_3$ for orders zero through three of the wall derivative
on a wall input, with the mark first. On the full algebra $d$ includes
the spinor bracket. All wall defects through eight vanish. The
[heat identity](heat.md#the-two-identities) gives
$$
\begin{aligned}
 dH_9&=0,\\
 dH_{10}+TH_9&=0 &&(h\le10),\\
 dH_{11}+TH_{10}+T_2H_9&=0 &&(h\le9),\\
 dH_{12}+TH_{11}+T_2H_{10}+T_3H_9+\Phi(R_{12})&=0 &&(h\le8).
\end{aligned}
$$
The last line also holds at nine if $R_{12,9}$ is retained.
At eight and below the substitution needs only $R_{12,5},R_{12,7}$
after the two changes above. In the coefficients with eleven metric
substitutions the multipliers on $w=11,12,13,14$ are
$1,-6,39/2,-91/2$, by $\binom{w}{11}(-1/2)^{w-11}$.
This counts polarizations before imposing trace relations.

For a subtraction $U$ at order nine the changes at orders nine through
twelve are $-dU,-TU,-T_2U,-T_3U$. At ten and eleven take the corresponding
shorter lists. No two such changes can enter one contact before order
eighteen. The derivative coefficients on actual colours satisfy
$$
  dT+Td=0,\qquad dT_2+T^2+T_2d=0,\qquad
  dT_3+TT_2+T_2T+T_3d=0 .
$$
Indeed differentiating the heat identity once more on a wall input
leaves a Hessian on a lower defect, zero through order three.
All identities include the changes at ten with seven and eight
metric factors and their [induced changes at eleven](../odd/through-nine.md#the-bulk-term).
In particular changing the order-eleven bulk term requires
recomputing $R_{12}$ and $H_{12}$. None of these identities uses
a formal-colour replacement.

## Vector counts and internal spinors

For a wall mark with $x$ vectors consider the subgraph of closed
edges between the $b$ bulk vertices or from them to the mark.
If $j$ is its edge count and $p$ the number of positive-order
bulk vertices, at least $x+2(b-p)-j$ vectors survive. Always
$j\le b+l$. For $b<5$ one has $j\le b$. In fact a simple cycle
of length $k$ would give five differential rows on its $k$ times
annihilating their simultaneous dilation. To see this, take that
cycle as the first basis cycle in the [complex heat rows](heat.md#bounds-for-ordered-heat-times-on-the-half-space).
The row in each spatial direction before multiplication by the
inverse cycle matrix is the signed sum of the edge currents times
their time differentials. Its radial contraction is zero by the
cycle constraint. Hence $k\ge6$. For $p=0$ one also has $j\le b$
by the available potentials. On a tree with a wall mark at most
one of its vector arguments can be consumed. These bounds give
the following upper limits on $x-h$.

| Derivative | Tree | One loop | Two loops | Three loops |
|---|---:|---:|---:|---:|
| $T$ | 1 | 0 | | |
| $T_2$ | 1 | 1 | 0 | |
| $T_3$ | 1 | 2 | 1 | 0 |

On pure skew output the spinor subgraph has even valence at each
vertex by the central sign in the spin group. A mark with $2s$
internal spinor flags needs at least $s$ cycles. All these edges
are open. At one loop in a mixed graph an open cycle would give
separate open and closed time dilations, as in the
[second contact](paths/second-contact.md#which-graphs-can-consume-spinors).
The same exclusion applies if the spinor graph exhausts the loop
number in a mixed graph. All complex cycle currents would then
depend only on open ratios and the real rows only on closed ratios.

When every ordinary input is of order zero, each bulk vertex has
one potential and there are no real time rows. A bridge cannot supply
a complex row. A connected group of $b'$ bulk vertices would therefore
need at least $b'+1$ bulk edges, so all vertices are on the wall.
An open graph with the mark of internal valence $k$ has $5l+1$
edges and $4l+2$ vertices. All other vertices are bivalent or
trivalent internally, with $2l-k$ trivalent ones. For $l>1$ equality
$k=2l$ gives cycles meeting only at the mark, with separate dilations,
and vanishes. Thus at two loops $k\le3$ and at three loops $k\le5$.

For the pure restriction through eight vectors these arguments give
the following sufficient input cutoffs. A dash means that term cannot
enter. Only the skew and chiral spinor decomposition is used, with
all internal colours retained.

| Input | No spinors | Two spinors | Four spinors | Six or more |
|---|---:|---:|---:|---:|
| $TH_{11}$ | 9 | 8 | — | — |
| $T_2H_{10}$ | 9 | 8 | — | — |
| $T_3H_9$ | 10 | 9 | 8 | — |

For example the two-loop contribution in $T_3$ requires one
positive-order bulk vertex, so four spinors would exhaust its two
cycles in a mixed graph. At one loop an order-two wall vertex can
occur, with no loss of vectors. The four-spinor term in $T_3$ can
therefore occur only in the all-open three-loop contact.
The two-spinor equation at eleven can still involve the four-spinor
part of $H_{10}$. The preceding actual identities do not lift this
equation through the finite-colour kernel.

Run `python3 -IB twelve.py | cmp - twelve.log` for the
[cutoffs and coefficients](twelve.log). The [pure trace comparison](paths/twelve/)
uses the outgoing equation at eight.
