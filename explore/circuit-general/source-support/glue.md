# Multiplying periods at a shared dipole edge

At fixed holomorphic dimension $H\ge2$, glue any number of
admissible graphs along a common edge carrying a unit dipole
direction. Then the rational span of all finite integrated
current words is exactly the rational span of **products** of
one period per graph. There is also a signed product formula
at specified word lengths in the dipole direction.

In dimension two this gives a family at $3m$ loops whose first
nonzero word has length exactly $m$. At this first length and
every greater length the span over the indicated integer sources
on the same graph is
$$
            \operatorname{span}_{\mathbb Q}
                 \{1,\zeta(3),\ldots,\zeta(3)^m\}.
$$
This is an equality of spans without an independence assertion.

## Product formula

Use blocks numbered $i=1,\ldots,m$, with positive loop numbers
$n_i$ and $Hn_i+1$ edges. Identify the first edge $p\to q$ in
each, keeping that edge once. It is called direct. All remaining
edges of block $i$ form its branch. Keep the direct edge first
and append the branches in block order, preserving edge order
within each. Use vertex order $p$, internal vertices, $q$ in each
block and the same convention with the internal lists concatenated
in the union. For even $H$ any vertex permutation gives the same
orientation. Put a single unit dipole from $p$ to $q$ in direction
one. For the other directions choose balanced rational sources
on each block and add them at the identified terminals.

The union has $\sum_i n_i$ loops and remains admissible.
Indeed for any subset containing the direct edge, split into
block subsets including that edge. Their cycle ranks add and
their sizes minus one add. Thus the strict subgraph bounds add.
For a subset omitting the direct edge, if a branch joins the
terminals then adding the direct edge increases the rank by one
and the size by one. Otherwise the ranks of the separate branch
subsets add, so use their strict bounds. Each full branch is
connected because a bridge is impossible by applying strictness
to the complement of that edge.

Let $K_i$ integrate the product of $d_i$ chosen readings in
direction one on branch $i$ in its separate graph. Allow arbitrary
edge choices and repetitions, including the empty product.
Use $K$ for the same readings on the union together with $a$
copies of the direct reading in direction one. For positive
integers $r_j$ define the simplex factor
$\mathrm B(r_0,\ldots,r_l)=\prod_j(r_j-1)!/(\sum_j r_j-1)!$.
Then
$$
 \boxed{\displaystyle
 K=(-1)^{\binom H2\sum_{i<j}n_i n_j}
 \frac{\mathrm B(H+a,n_1+d_1,\ldots,n_m+d_m)}
      {\prod_i\mathrm B(H,n_i+d_i)}
 \prod_i K_i .}
 \tag{1}
$$

### Currents

Fix direct resistance one. Hold the terminals at equal potential
on branch $i$ and impose the internal charges. Write $Z_{ie}$
for its resulting current on edge $e$, and $\chi_i$ for the
net current leaving $p$ into this branch. Both have zero first
coordinate. Let $h_{ie}$ be the scalar flow of a unit dipole
from $p$ to $q$ through this branch and $g_i>0$ its effective
conductance. The quantities $Z,\chi,h$ are unchanged under
uniform scaling of branch resistances. They are bounded since
shorting the two terminals gives ordinary electrical flow on a
quotient graph, and tree flows bound each current.

Set $X$ equal to the total charge at $p$ minus $\sum_i\chi_i$,
so $X^1=1$. Normalize $1,g_1,\ldots,g_m$ to simplex coordinates
$u_0,u_1,\ldots,u_m$. Conservation and the common potential
drop give the direct and branch currents
$$
         Y_0=u_0 X,\qquad Y_{ie}=Z_{ie}+u_i h_{ie}X .
 \tag{2}
$$

### Orientation and measure

Take oriented integral cycle bases in the blocks and concatenate
them, extending by zero on the other branches. This gives an
integral basis, since a circulation on each branch completes
uniquely on the direct edge and these completions sum to the
given direct current. To compute the orientation, in the stacked
incidence and cycle determinant multiply the direct column of
the cycle rows only by a parameter from one down to zero.
The determinant stays nonzero since the cycle metric stays
positive definite, including at zero where no circulation can
be supported on the direct edge alone. At zero expand on the
first column. Grouping the incidence and cycle rows by block
then requires $\sum_{i<j}n_i(H-1)n_j$ transpositions, since the
internal vertex count in block $j$ is $(H-1)n_j$. This correction
is raised to the power $H$, giving positive sign.

Omit the direct column of the
[volume determinant](../../../code/htk/CONVENTIONS.md).
Moving from direction-first to block-first order costs the sign
in (1). Each diagonal block has columns given by the restricted
cycle column times the corresponding current entries. Subtract
$X^k$ times the first coordinate rows from the rows for direction
$k>1$. Equation (2) leaves $Z^k$ there and $u_i h$ in direction
one. The block determinant is therefore $u_i^{n_i}$ times the
determinant with rows formed from $h,Z^2,\ldots,Z^H$.

Let $M_i$ be the cycle metric on block $i$ omitting the direct
edge, using the restricted cycle columns. Write $c_i$ for its
direct cycle column before restriction. Then $c_i^{\mathsf T}
M_i^{-1}c_i=g_i$, by minimizing branch energy with unit net
current. Indeed the branch currents in the cycle coordinates
$w$ have net current $-c_i^{\mathsf T}w$, and the minimum
energy under this constraint is $1/g_i$. The union metric adds
one outer product to the block diagonal matrix, so the full
tree-complement polynomial is
$$
               U=u_0^{-1}\prod_i\det M_i .
$$
Use one resistance $s_i$ as scale per branch, and the ratios
to it as shape variables. The Jacobian gives
$s_i^{H n_i}\,ds_i/s_i$ times the ratio differentials.
The power of $s_i$ cancels against $(\det M_i)^H$.
At fixed shapes $g_i$ is inversely proportional to $s_i$,
so the logarithmic scale measures together become
$du_1\cdots du_m/(u_0\prod_i u_i)$ in absolute value.
Thus the oriented measure separates into the sign of (1),
the independent shape measures and the simplex density
$$
                     u_0^{H-1}\prod_i u_i^{n_i-1}.
$$
Each single block has the same shape measure and its own
two-entry simplex density. Integrate (2) in direction one and
divide by the single-block factors to obtain (1).
The same calculation with absolute values proves integrability
of the shape measures using the single-block integrals.

## All finite words

For a fixed choice of sources, denote the rational span of
all integrated current words by $\mathcal P$. Then
$$
   \mathcal P_{\rm union}
     =\operatorname{span}_{\mathbb Q}
         \left\{\prod_i z_i:\ z_i\in\mathcal P_i\right\}.
 \tag{3}
$$
Indeed in the union or a single block, expansion of (2) gives
polynomials in the simplex variables and shape functions $h,Z$.
Here $\chi_i$ is the signed incidence sum of the $Z$ currents
at $p$. Thus every coefficient after simplex integration is a
rational combination of products of shape moments.

Conversely, take a monomial of the shape functions. For every
factor $h_{ie}$ insert $Y_{ie}^1$. For every factor $Z_{ie}^k$
insert
$$
             Y_0^1Y_{ie}^k-Y_0^kY_{ie}^1 .
$$
These are respectively $u_i h_{ie}$ and $u_0 Z_{ie}^k$ by (2).
The resulting simplex factor is a positive rational. This realizes
every product of shape moments inside the word span. Applying the
same reasoning to each single graph proves (3).

There is a length bound **in both directions**. A union word
of length $d$ expands into products of single-block words of
total length at most $2d$, and conversely. In expanding a
union reading the only quadratic shape term is $h_{ie}\chi_j^k$.
In the separate graph for $j$, writing $\lambda_{p,j}$ for its
source at $p$, the factor $u_0\chi_j^k$ equals
$\lambda_{p,j}^kY_0^1-Y_0^k$. Thus one slot for $h$ and one for
$\chi$ suffice, also within products since the altered simplex
powers give known nonzero rational factors.

For the other direction, expansion of a single-block reading
only uses quadratic terms $h_{ie}\chi_i^k$ within that block.
Let $J_i$ be the signed sum of branch currents at $p$ in the
union. Then $J_i=\chi_i+u_iX$ and
$$
 Y_{ie}^1 J_i^k-Y_{ie}^k J_i^1
         =u_i(h_{ie}\chi_i^k-Z_{ie}^k).
$$
So expand the quadratic term as a sum of the expression in
parentheses and $Z_{ie}^k$. Both cost two readings by the two
determinants above. Again apply the simplex factor separately
to each summand. Shorter words can be padded using the unit
divergence of direction one.

## An exact threshold with a fixed two-dimensional source space

Use $m$ copies of the
[three-loop tetrahedron with one subdivided edge](../../nonSP/README.md#the-three-loop-graph-on-mathbbc2).
In each block choose
$$
  (03,01,02,14,42,13,23),\qquad
  \lambda=((1,0),(0,i),(0,i),(-1,-1-2i),(0,1)),
$$
in vertex order $0,1,2,3,4$. The integer $i$ can be chosen
independently in each block. The common edge is $03$.
Transposing vertices 1 and 2 in one block preserves all sources
and interchanges three pairs of edges. Reversals of individual
edges preserve the volume columns because they reverse both the
cycle entry and the current. The cycle-basis orientation enters
twice in dimension two. Thus the signed volume changes sign by
the three edge interchanges. Any word of length below $m$ misses
an entire branch, and the corresponding transposition proves
that its integral vanishes.

One insertion in the first direction on edge $14$ gives
$$
       P(i)=\frac1{4320}+
          \frac{i(i+1)}{4200}\big(19-12\zeta(3)\big).
$$
Indeed the [two-cut evaluation](../../nonSP/verify/k4_periods/README.md)
gives the four entries in the receipt at $i=0,1,2,3$.
Degree at most three suffices since only the three second-component
volume rows vary. The first reading is independent of $i$.
Every integer $i$ gives a strictly positive result since
$\zeta(3)<1+\int_1^\infty x^{-3}\,dx=3/2$.

Take this insertion once per branch. Formula (1) yields
$$
       \frac{(-1)^{\binom m2}120^m}{(4m+1)!}
             \prod_{j=1}^m P(i_j).
$$
In particular all $i_j=0$ give
$(-1)^{\binom m2}/(36^m(4m+1)!)$. Thus the first nonzero
length is exactly $m$. With each $i_j$ either zero or one,
the polynomials in $\zeta(3)$ above span all powers through $m$
by triangularity. Padding proves the lower inclusion at every
longer exact length. The upper inclusion follows from (3)
and the three-loop theorem for all words.

## Replay

The [program](glue.py) checks the currents, simplex fractions
and full signed determinants in 63 glued charts in dimensions
two through five. It compares the sign including odd dimensions
against grounded Laplacians with independent reverse-tree cycle
bases. It also checks the two one-block computations and factorial
normalizations through twelve blocks. For the diamond check,
the edges are $(03,01,02,21,13)$ and the sources
$((1,1),(0,1),(0,-2),(-1,0))$. Its direct second reading gives
$-1/72$ by series and parallel integration. See the
[receipt](glue.json).

~~~sh
python3 -B glue.py | cmp - glue.json
~~~
