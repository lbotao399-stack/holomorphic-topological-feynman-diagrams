# Three simultaneous trivalent sums with 2,490 directions

Start with the [two Cartan tests](README.md#two-coefficients-per-even-order)
and the [trivalent measure](soft.md#explicit-six-loop-formula).
Every use of a rank power below takes the first test for even powers
and the second for odd powers. Write $c_2,c_4,c_6$ for the three missing
sixth-order coefficients, in increasing order of powers of $N$.

The [common hypergeometric formula](ball_horn.md) and its
[sixty-index refinement](../../../../notes/reviews/2026-12-13-ball-horn.md)
apply simultaneously to the three columns below.

**Theorem.** After inserting 188 original geometric polynomials the
three coefficients together require at most 2,490 scalar integrals
on 1,293 trivalent graphs. This number is minimal for the following
procedure. Shift each of the three rank equations by an arbitrary
constant linear combination of the known rank equations from these
same tests. Count the dimension of the span of the resulting three
densities on each graph separately and sum over graphs.

| Stage | Graphs with rank 1 | Rank 2 | Rank 3 | Sum of ranks |
|---|---:|---:|---:|---:|
| [All original graphs](soft.json) | 32 | 1,239 | 32 | 2,606 |
| After 188 integrations | 29 | 1,233 | 31 | 2,588 |
| After optimal shift | 127 | 1,135 | 31 | 2,490 |

The proof applies over the real and complex numbers. It permits
invertible recombination of the three output equations, which
preserves every rank. Relations from integration or between
different graphs could further reduce the result. All three
integrated coefficients remain open.

## Formula

From this directory run

~~~sh
python3 -B shift.py --rows /tmp/shifted.jsonl | cmp - shift.json
~~~

Use the [receipt](shift.json) field `finite` for the column $F$ of three
finite parts, reading each row in the basis $1,\pi^2,\pi^4$.
Use the generated lines $[j,g,m,D,W]$ in the same ordering of
graphs, edges and velocity components as in the
[trivalent formula](soft.md#explicit-six-loop-formula). Here
$W$ is a list of three integer velocity arrays in order $2,4,6$,
and $D$ includes the clearing factor 180. Then
$$
 \begin{pmatrix}c_2\\c_4\\c_6\end{pmatrix}
  =F+\frac{1}{6\pi^3}\sum_{[j,g,m,D,W]}\frac{1}{D}
      \int \rho_6\wedge\iota_{\dot Y(W)}\Theta_6 .                 \tag{1}
$$
Read the velocity insertion separately for each row of $W$.
The third row is active on exactly 38 graphs. The first two are
active on all 1,293 graphs, with dependencies as in the table.

Each finite part is negative. The three floors of $10^{14}F$
are $-80969708182,-40061454448,-11380312933$. Indeed the
quadratics in $\pi^2$ increase throughout the enclosing interval, by evaluation of their linear derivatives at both ends. Substituting the sums
of the first 26 and first 27 terms of the alternating expansions
of $4(\arctan(1/2)+\arctan(1/3))$ gives the same floors at both
ends. This sign test concerns only the finite parts.

## Exact subtraction

Write $R_d$ for the power-$d$ row of
[the six-loop sum](resolve.json) with the unknowns set to zero,
evaluated by the [negative derivative](resolve.md). Thus $R_d$
is that row dotted with $(6,-12,-12,0)$. Write $Z_d$ for the
negative derivative on the 188 integrated graphs. These are the
[179 earlier polynomials](../paired/contacts.py) and the triples
at [59](../bipartite/README.md), [286](../unaligned/README.md)
and [383](../aligned/README.md).

To compute $Z$, use all 24 permutations $w$ from original slots
to labels $0,1,2,3$. In label order assign the momentum list
$$
 (t v,(1,0),(0,1),(-1,-1)-tv)
$$
with $v=(1,0)$ for even $d$ and $v=(0,-1)$ for odd $d$. In each
table's source order the geometric input is the product of
the three brackets $[01],[32],[02]$ raised to powers
$(6-i-j,i,j)$. Take minus the derivative by the product rule
at $t=0$. Use the matching with labels $0,2$ paired for even $d$
and $0,1$ paired for odd $d$. Multiply by the signed color, the
sign of $w$ and the reciprocal graph automorphism order. In the
cyclic case only one orientation of the selected trace contributes.
The common factor $\pi^3$ of the polynomials cancels the heat
normalization. The [replay](shift.py) keeps also the two additional
period channels from graph families 59 and 286 until their
coefficients vanish. The result in increasing powers from zero
through six is recorded under `known_derivatives`.

Let $I_d$ denote the remaining integral in the normalization of
(3) of the [soft calculation](soft.md). The seven equations are
$$
 I_d+Z_d=R_d+6\mathbf1_{d\in\{2,4,6\}}c_d
$$
where the last term is understood as zero for the other four powers.
The power-one density is the negative of the constant density, so
use only $0,3,5$ for the known rows. Define the map $L$ by
$$
 Lv=\begin{pmatrix}v_2\\v_4\\v_6\end{pmatrix}
 +\begin{pmatrix}
 -29/18 & -1 & 18/5\\
 -1/36 & 0 & 1/10\\
 0 & 0 & 0
 \end{pmatrix}
 \begin{pmatrix}v_0\\v_3\\v_5\end{pmatrix}.
$$
Then $F=L(Z-R)/6$ and the remaining term of (1) is $LI/6$.

To form that integral, repeat [suppression](soft.py) excluding
the 188 graphs **before** transporting the velocities. This removes
the ten trivalent indices $364,366,367,1014,1015,1017,1043,1044,1046,1047$
and changes the weights on surviving graphs. Apply $180L$ to the
new velocity arrays with the new denominator as above. For each
graph take the rational matrix of admissible velocity components
from the cut and equal-column tests in the soft calculation.
Its seven columns represent the seven powers. Its row space gives
an upper bound for the row space from evaluating the seven densities
at all positive resistances. The modular evaluations at seven
positive points match its rank on every graph. This proves equality
over the rationals after clearing the common nonzero scale in each
evaluation, as the nonzero minors lift to characteristic zero.
Consequently the same matrix decides dependence for **every**
constant shift. The [replay](shift.py) also tests the unshifted
and shifted triples directly.

## Proof of optimality

Allow all nine entries of the shift matrix to vary. Denote the
seven density columns on one graph by $W_d$. The shift in the
third row must vanish at any minimum. Indeed on 235 graphs $W_6=0$
and $W_2,W_4,W_0,W_3,W_5$ are independent. Any nonzero shift there
adds one to each rank relative to setting that row of shifts to
zero. On all other graphs with $W_6=0$ the rank cannot decrease,
and on the 38 graphs with $W_6\ne0$ it can decrease by at most one.

Write the remaining two rows of shifts as $x,y$ in order $0,3,5$.
Take the row space of the density matrix and restrict it to
rows with sixth-power entry zero. On such a row, written
$(a,b,u)$ in order $2,4,(0,3,5)$, the first two shifted entries are
$$
 (a+u\cdot x,\ b+u\cdot y).
$$
The graph contributes the rank of these pairs plus one if $W_6$
was nonzero. This follows by choosing a pivot at the sixth power
whenever possible. Thus the sum of ranks is $2\cdot1293+38$ less
one unit for each true condition of the following two kinds per graph.

* All pairs vanish.
* All two-by-two determinants of pairs vanish.

For the first condition use its linear equations. For the second
introduce three independent variables $p_{ij}$ in place of the
minors $x_i y_j-x_j y_i$ for $i<j$. For rows $(a,b,u),(c,d,w)$ the
affine equation is
$$
 ad-bc+(du-bw)\cdot x+(aw-cu)\cdot y
  +\sum_{i<j}(u_i w_j-u_j w_i)p_{ij}=0.
$$
Dropping the defining equations of $p$ can only increase the
number of simultaneously true conditions.

Group graphs by whether any restricted row has $u_5\ne0$.
The exact counts of conditions are as follows.

| Group | Automatic | Inconsistent | Other |
|---|---:|---:|---:|
| No such row | 9 | 1,531 | 354 |
| Some such row | 7 | 557 | 128 |

For completeness the finite search is specified here. Represent each
condition by a reduced row basis in the nine variables and the constant
column. Remove inconsistent conditions. Combine identical systems by
adding multiplicities. To enumerate intersections of weight at least
a threshold, keep a current system, weight already forced and a list
of remaining conditions restricted to the current system. Record the
system whenever the weight meets the threshold. Stop a branch when
even adding the entire remaining weight would fail. Otherwise choose
a remaining condition and branch on taking or skipping it. When
taking it, intersect every later system with the chosen one by
integer elimination, remove inconsistencies, add forced weights and
combine equal systems again. The skip branch need not add a negative
constraint. Every point meeting the threshold occurs on the branch
taking exactly the conditions it satisfies, and every recorded
system forces at least the recorded weight.

For the second group the 128 conditions split into 39 with one
independent equation and 89 with at least two. The two searches
at thresholds 27 and 12 respectively are empty. Thus this group
contributes at most $7+26+11=44$. To save at least 134 units
the first group must contribute at least 90. Its search gives
177 distinct intersections. For each, restrict the second group
and search with the remaining threshold. Just one first-group
intersection can reach the target, with weight 117. It fixes
$$
 (x_0,x_3,y_0,y_3,p_{03})=(-29/18,-1,-1/36,0,-1/36).
$$
Now impose the two missing minor identities for $p_{05},p_{35}$,
which are linear on this intersection. The second group restricted
to it has a unique point of weight at least 17. Its weight is 17
and $(x_5,y_5)=(18/5,1/10)$. Therefore the maximum saving is
$117+17=134$, giving exactly 2,490. In the chosen normalization the
optimal shifts are unique after eliminating the redundant power one.
