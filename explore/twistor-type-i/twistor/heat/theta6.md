# All six-site theta heat marks

By the [two-cycle limit](theta_uv.md#marked-limit-and-a-finite-extraction-rule)
only the flat coefficients enter at six sites. We evaluate
the sum over all seven positions of the heat line. For
multiplication insertions the answer is a product of two
three-by-three determinants. Arbitrary disk choices require
only finite rational moments. A single marked edge can
instead produce logarithms, as computed below.

## Edge and slot order

Write the paths from endpoint $A$ to endpoint $B$ in
increasing order of their numbers $n_1,n_2,n_3$ of edges.
Their sum is seven. Label the four interior vertices in path
order, followed by $B$, with $A$ fixed. Use the same order
for the relative antiholomorphic generators, three per vertex.
Take the external inserts in interior site order, retaining
their combined exterior product separately. For a path step
from $u$ to $v$ the ordered **pair** has tail $v$ and head
$u$. Thus for a mark its exterior factor is the ordered
volume of $\theta_v-\theta_u$. For an ordinary edge it is
the contraction of that volume by
$(\bar z_v-\bar z_u)/t_e$, by the
[coefficient-to-exterior rule](../../../../notes/reviews/2026-12-14-box-heat.md#shift-and-order).
Here $t_e$ is heat time, in units of the marked time.
Use real Euclidean volume with normalized scalar kernels
$(2\pi t_e)^{-3}\exp(-|z_v-z_u|^2/(2t_e))$ initially.
The formulas directly below give the geometric kernel, before
the extra sign of reordering the vertex words into pairs,
colour, vertex and edge couplings and graph symmetry factors.

Use incoming holomorphic covectors $k_1,\ldots,k_4$ at the
interior vertices and $k_B$ at the last vertex. These are
derivative symbols on the **complete** site multipliers.
The fixed site absorbs the negative sum. Set
$$
             [a,b,c]=\det(a,b,c),\qquad
             m(a,b)=\frac{a+2b}{3}.
$$
For plain multipliers the marked sum, including the exterior
sign just specified, is as follows.

| Path lengths | Geometric kernel times $48\pi^6$ |
|---|---|
| $1,1,5$ or $1,2,4$ | $0$ |
| $1,3,3$ | $[k_1,k_2,k_B+m(k_3,k_4)]\,[k_3,k_4,k_B+m(k_1,k_2)]$ |
| $2,2,3$ | $-[k_1,k_2,k_B+m(k_3,k_4)]\,[k_3,k_4,k_B+(k_1+k_2)/2]$ |

For derivative insertions use the moment rule below, taking
the same sign and $1/(48\pi^6)$ normalization. The two zero
rows stay zero.

## Reduction of the exterior polynomial

Denote the three time sums along the paths by $s_a$ and put
$$
 U=s_1s_2+s_2s_3+s_3s_1,\quad
 x_a=\frac{1/s_a}{\sum_b 1/s_b},\qquad y_{ai}=t_{ai}/s_a.
$$
Write $k_{a,j}$ for the momentum at the $j$th interior
vertex of path $a$. Define covectors
$$
 v_{ai}=\sum_{j=i}^{n_a-1}k_{a,j},\qquad
 m_a=\sum_i y_{ai}v_{ai},\qquad
 H=k_B+\sum_a m_a,\qquad g=H\big/\sum_a 1/s_a .
$$
In particular $v_{a,n_a}=0$. The means needed on the edges are
$$
                         w_{ai}=v_{ai}-m_a+x_a H .                     \tag{1}
$$
Indeed Gaussian integration on the five unfixed vertices
against the holomorphic Taylor exponential gives
$\mathbb E(\bar z_v-\bar z_u)=2t_{ai} w_{ai}$.
There are no covariances among the conjugate differences
themselves. The means satisfy the interior differences
$w_{aj}-w_{a,j+1}=k_{a,j}$, endpoint sum
$\sum_a w_{a,n_a}=k_B$, and equal drops
$\sum_i t_{ai}w_{ai}=g$. These are the Gaussian normal
equations and determine (1). Each path first convolves to
time $s_a$, so the scalar mass after integrating $B$ is
$(2\pi)^{-6}U^{-3}$. Six ordinary contractions supply $2^6$,
leaving $\pi^{-6}U^{-3}$.

For a step $e$ let $V_e$ be the exterior volume of its
difference and $P_e$ its contraction by $w_e$. At marked
position $e$ put
$$
                         W_e=V_e\prod_{f\ne e}P_f .
$$
This has top degree fifteen on the relative generators.
There is a common vector of vertex values, zero at $A$,
whose difference across each step is $t_e w_e$, since
the three drops agree. Its contraction into $W_e$ gives
$t_e\prod_f P_f$. Thus **$W_e/t_e$ is independent of $e$**,
first for a nonzero common vector, then identically by
polynomiality in the currents. One may therefore use any
mark to compute the common factor.

If the first two paths form a cycle of length two or three,
put the mark on the third. The remaining contracted two-forms
on the cycle vanish by the dimensional argument in
[(2) of the limit proof](theta_uv.md#how-many-powers-are-gained).
For this use the vertex vector with differences $t_e w_e$
in place of the barred positions, nonzero on that cycle for
generic momenta. Otherwise the path lengths are $1,3,3$
or $2,2,3$.

To evaluate these cases write $\Omega_B$ for the volume
of the three remaining generators at $B$. On a path of
length two, extracting the three internal generators first
from the two ordinary forms leaves
$\iota_{w_2}\iota_{w_1}\Omega_B$. On a path of length three
the extraction of the six internal generators leaves
$[w_1,w_2,w_3]$, or $\iota_{w_2}\iota_{w_1}\Omega_B$
if the last edge is marked. These identities follow by
expanding the difference forms. For example with distinct
successive unit contractions $e_1,e_2,e_3$ and two internal
groups $X,Y$, the contributing monomial at $B=0$ is
$X_2 X_3 X_1 Y_3 Y_1 Y_2$, of sign plus. For the mark,
the last volume sets $Y=B$ after extracting its three places,
leaving the same two-edge expression. Equivalently one can
change to the first two differences and their sum with the
last one, an exterior coordinate change of determinant one.

For $1,3,3$, mark the first edge. The two determinants from
the other paths are $[k_{a,1},k_{a,2},g]/s_a$. For $2,2,3$,
mark the last edge of the third path. The first two
remaining one-forms are $\iota_g\iota_{k_{a,1}}\Omega_B/s_a$.
Their wedge against the third one-form evaluates the latter
on $g$ times $[k_1,k_2,g]/(s_1s_2)$. The evaluation is
$t_{33}[k_3,k_4,g]/s_3$. Collecting the internal generators
of the second path past the one-form of the first gives
one minus sign. In both cases the coefficient of the
prescribed relative volume is therefore
$$
 \frac{W_e}{t_e}
  =\pm\frac{[k_1,k_2,g][k_3,k_4,g]}{s_1s_2s_3}
  =\pm\frac{s_1s_2s_3}{U^2}[k_1,k_2,H][k_3,k_4,H].                     \tag{2}
$$

## All derivative inserts by finite moments

For a disk at site $j$ on path $a$ put the vector first,
then the flag toward $A$, then the one toward $B$. The
ordinary half-difference of the two holomorphic derivatives
contributes
$$
                          \tfrac12 U_j(w_{aj}+w_{a,j+1})              \tag{3}
$$
with $U_j$ the weighted vector at that site. Indeed the
incoming derivative on the first kernel produces $-w_{aj}$
and that on the second gives $w_{a,j+1}$. This is also the
operator $-j_{U_j}$ acting on the first kernel with the
divergence correction from $k_{a,j}$. Holomorphic derivatives
do not act on any conjugate contraction. Thus (3) applies
also next to the mark or next to another disk.

At a fixed mark $t_e=1$, integrate all other times from
zero to one. After removing the signs, determinants and any
disk factors in (2)–(3), the measure including the Gaussian
mass, in units $\pi^{-6}$, is
$$
             \frac{s_1s_2s_3}{U^5}\prod_{f\ne e} dt_f.
$$
The coefficient is homogeneous of degree $-7$ in the seven
times, and (1) only involves ratios. The seven regions with
the indicated largest edge therefore give one projective
integral. In logarithmic measure the weight is
$\prod_e t_e\,s_1s_2s_3/U^5$ and changing which logarithm
is fixed has unit absolute Jacobian. On each path take
the fractions $y_{ai}$ and sum $s_a$. The ordinary volume
Jacobian is $s_a^{n_a-1}$, so the remaining projective
logarithmic weight on the sums is
$$
 \frac{\prod_a s_a^{n_a+1}}{U^5}
 =\frac{\prod_a (1/s_a)^{4-n_a}}{(\sum_a 1/s_a)^5}.
$$
Invert the sums and take the section $\sum 1/s_a=1$.
The normalized variables are independent simplex groups,
the $x_a$ with parameters $4-n_a$ and each $y_a$ with all
parameters one. The total mass in either case is
$$
                 \frac1{24}\prod_{a=1}^3
                                \frac{(3-n_a)!}{(n_a-1)!}
                 =\frac1{48}.
$$
Consequently take the product of the two determinants in
(2) with every factor (3), and average by replacing a monomial
$\prod u_i^{b_i}$ in any group with parameters $a_i$ by
$$
       \frac{(\sum_i a_i-1)!}{(\sum_i(a_i+b_i)-1)!}
                  \prod_i\frac{(a_i+b_i-1)!}{(a_i-1)!}.
$$
Multiply by $\pm 1/(48\pi^6)$. This terminates even with
all four disks. For plain multipliers the two determinants
depend on disjoint groups of $y$ since their other path
momenta drop out. Substitution of the simplex means gives
the stated table.

## A logarithmic single-mark control

For $1,3,3$ put the mark on the single edge. Take
$k_1=k_3=e^1$, $k_2=k_4=e^2$, $k_B=e^3$ and plain
multipliers. Both determinants in $H$ are one. In the
same units $\pi^{-6}$ this region alone contributes
$$
 \boxed{\displaystyle
 36\log 2+\frac{27}{4}\log3-\frac{15}{8}\log5
              +\frac{21}{4}\log7-\frac{33}{2}\log11.}
$$
Indeed the two path sums $s,u$ of three independent times
each have density $\frac12\sum_{i=0}^3(-1)^i\binom3i(s-i)_+^2$
by simplex inclusion-exclusion. For shifts $i,j$ integrate
$(s-i)^2(u-j)^2su/(su+s+u)^5$ over $s>i,u>j$.
The $s$ integral without the factor $u(u-j)^2$ gives
$$
              \frac{1}{4(u+1)^4 b}
                    +\frac{i}{12(u+1)^3 b^2},\qquad b=u+i(u+1).
$$
This follows by expanding $s(s-i)^2$ in $s-i$ and two
beta integrals. Substituting $v=1/(u+1)$ leaves
$$
 \int_0^{1/(j+1)}
 (1-v)(1-(j+1)v)^2
   \left(\frac{1}{4(i+1-v)}+\frac{i}{12(i+1-v)^2}\right)dv .
$$
All sixteen integrals are finite separately. For $i=j=0$
the numerator cancels the endpoint denominator. Integrating
the powers of $i+1-v$ gives the displayed logarithms with
zero rational part. Thus the sum over all seven marks is
rational in these units even though the direct one-mark
calculation has logarithms.

## Ordered all-disk example and checks

In the [shifted coefficient convention](../../../../notes/reviews/2026-12-14-box-heat.md#shift-and-order)
one can restore the factors of an individual labelled
contraction. Take both gauge cubics in path order and all
four interior sites to be disks, each in the order of (3).
Use the two gauge slots on each disk for the incident edges.
Take the endpoint weights $F\sqrt G$ as the two site
multipliers. For $\mathfrak{so}(8)$ in the defining trace,
the two alternating tensors paired in the same order give
$-6\cdot28=-168$, since the adjoint trace reverses the two
contracted indices in one tensor. The permutation into edge
pairs followed by the four external vectors gives minus
one in both shapes. More explicitly number the seven pairs
by $0,1,\ldots,6$ in path order. Their letters are $2e,2e+1$
with the tail first. For consecutive edges $e,e+1$ the
vertex in interior position $j$, starting at zero, has
word $(14+j,2e,2e+3)$. Append the endpoint words at $B$
and then $A$. The permutation of this list has odd parity
for each of $1,3,3$ and $2,2,3$.

For a sign check, let an individual flag have exterior
degree $d$ and coefficient parity $p=1+d$ modulo two. The
local extraction of exterior generators to the left costs
the sign exponent $\sum_{i<j}p_i d_j$ over the entire
vertex list, since every cubic has even total coefficient
parity on its top component. Permuting to pair order adds
the coefficient and exterior permutation signs. Relative
to extraction in pair order this costs
$p_i d_j+d_i p_j+p_i p_j+d_i d_j=1$ per inversion.
In pair order an ordinary pair has even total degree and
parity. The one heat pair has odd parity, and crossing the
three external exterior generators supplies exactly the
additional minus for its conversion to the difference
volume. This leaves the usual exterior order sign on the
external slots alone.

The edge and vertex powers of the coupling are
$\lambda^7\lambda^{-2}=\lambda^5$. In the ordered convention
$d^3z\,d^3\bar z=8d^6 z_E$ there is a factor $8$ per
integrated relative vertex and $1/8$ per normalized line.
Thus $\pi^{-6}$ becomes $8^{5-7}\pi^{-6}=N^2$, where
$N=1/(8\pi^3)$. In this convention the signed sum for this
one ordering, divided by $168\lambda^5 N^2$, takes the values
$$
           -\frac{19}{120960},\qquad -\frac{3541}{907200}
$$
respectively on the two shapes. The momenta are those of the
single-mark control and the four vector directions are
$(1,1,1),(2,-1,3),(-1,2,1),(1,0,2)$ in order.
The test is on the local multilinear tensor with endpoint
weights retained as slots. On a regular patch these jets
can be tested, for example, by putting a separate scalar
label on each endpoint and using the nonzero linear scalar
coefficient $\lambda F^3/2$ there. The values precede graph
divisors, other orderings and any overall reversal between
the coefficient and auxiliary-left master defect conventions.
They do not by themselves imply a nonzero total defect.

The [script](theta6.py) multiplies all exterior factors
directly in fifteen generators for two rational tests of
all four shapes and all seven marks. It also integrates
all sixteen disk choices on both contributing shapes,
using polynomial expansion and factorial moments, and
computes the one-mark logarithms by rational operations
and prime factorization. The [receipt](theta6.json)
lists the signed ratios at the test times, the words and
the integrated results in the original geometric units
$\pi^{-6}$. The disk masks count from zero with the first
interior site as low bit.

~~~sh
python3 -B theta6.py | cmp - theta6.json
~~~
