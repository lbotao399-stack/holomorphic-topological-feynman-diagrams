# A bound by sweeping one boundary corner

The [triangle recursion](README.md) and its [finite terms](low.md)
reduce the sixth leading rank to the unweighted $T_6(1)$. We prove
$$
 \left|\frac{T_6(1)}6\right|
 \le \frac{9351660193}{1935360000000},\qquad
 \boxed{\displaystyle -\frac1{202}<k_6^{\rm top}<\frac1{211}} .
$$
The [earlier volume argument](../README.md#3-a-uniform-bound-for-the-remaining-sum)
works on the four-point detector. Here we use the three-sided disk
where the grounded harmonic coordinates give straight-line embeddings.
The result still allows either sign. We first bound the number of
roots at fixed interior positions, then integrate a finite upper bound
on the number of possible embeddings, counting boundary motion.

## The moving position integral

Take $A=(0,0)$, $B=(\lambda,0)$, $C=(0,1)$ at vertices $0,1,2$,
with $0<\lambda<1$. The first coordinate of every harmonic position
is multiplied by $\lambda$ relative to its value at one. The second
coordinate is unchanged. Insert $\partial_\lambda$ first into
$\rho_6\wedge\Theta_6$. The integral over $\lambda$ is precisely the
integral in the definition of $T_6(1)$ divided by six since the
coefficient scales by $\lambda^5$. This works on each disk without
assuming any individual symmetry of its external covector.
It does not authorize replacing this velocity independently on
each disk. Indeed the three two-interior disks already have different
vanishing directions.

Use only the [97 supporting disks](support.md). For a disk $T$
let $k(T)$ be the number of interior neighbors of $B$ which are
not neighbors of $A$. We claim that its absolute contribution to
$T_6(1)/6$ is bounded by
$$
 k(T)\int \mathbf 1\{\text{the six prescribed positions embed }T
      \text{ for some }0<\lambda<1\}\,d^{12}Y .                 \tag{1}
$$
Embedding here only requires every oriented face to have positive area.

First, the harmonic coordinates do satisfy this orientation condition
away from null sets. Noncollinearity of the three points of any face
holds generically by the same disjoint-path argument as for
[separator corners](support.md#an-internal-scale-direction).
A nonconstant harmonic coordinate lies between its boundary
extremes. At each interior vertex the positive equilibrium implies
that the outgoing directions do not lie in a closed semicircle.
The sum of the unsigned angles in cyclic order is at least $2\pi$.
Indeed the short arcs joining successive directions either cover
the circle or traverse a connected interval of length greater than
$\pi$ in both directions. At each exterior vertex the unsigned
angles sum to at least its corner angle. These bounds sum to
$13\pi$, exactly the total from the thirteen triangles. Thus at
each interior vertex the directions turn once without reversing,
and at each exterior vertex they traverse the corner angle without
reversing. All faces have positive orientation, starting with the
face incident to $AB$. Only null sets in the **parameter** domain
were excluded, so the subsequent change of variables can be made
on this open set.

## The multiplicity in (1)

As in the [four-interior calculation](low.md#four-interior-vertices),
group parallel edges after grounding all three corners. Let $m$ be
the number of groups, $R_g$ their positive totals, and $c_g$ the
incidence columns on the six interior vertices. Fix the final total
to one. The metric is $M=\sum R_g c_g c_g^t$ and the remaining
parameters are the $18-m$ free individual weights within groups
and $\lambda$. Use the Gaussian section
$$
 W=\sum_g f_g\sqrt{R_g}\,c_g
$$
with independent standard real $f_g$. The
[Gaussian zero count](../../logarithmic/count.md#a-signed-determinant-as-a-zero-count)
applies unchanged with these variables. In detail the covariance is
$M$, and the average wedge of the six derivatives conditional on
$W=0$, times its density at zero, is $(4\pi)^{-3}\rho_6$.
The absolute Jacobian estimate with the twelve position rows bounds
the normalized integral by $4^3$ times the integral over positions
of the expected number of regular roots. These roots prescribe the
positions and require $W=0$. The six Gaussian coordinates to eliminate
in the change of variables can be taken on any grounded spanning
tree. The extra parameters entering only in $Y$ are allowed since
the change of variables uses the full square derivative of $(W,Y)$.

At fixed positions use the twelve mean equations in place of the
position equations, an invertible change at a root. The only
boundary groups are subsets of $\{A,B,C\}$ attached to individual
interior vertices. Their right sides are $(\lambda t_B,t_C)$ with
missing terms zero. Eliminate all free individual weights.

* If $A$ occurs with other members, the available coordinates
  $\lambda t_B$ and/or $t_C$ are free at fixed total and solved
  from their respective rows. The remaining weight belongs to $A$.
* In a group $B,C$ the second row gives $t_C$, leaving
  $\lambda(R_g-t_C)$ in the first.
* Singleton groups have no free individual weights.

The solved rows have nonsingular derivatives in the eliminated
variables since $\lambda>0$. Every retained equation is linear in
the totals and at most $k(T)$ of them involve $\lambda$, linearly.
Positive restrictions on the eliminated weights can be dropped for
an upper bound.

Put $x_g=\sqrt{R_g}$ with the final $x_g=1$. The six equations
$W=0$ are linear and can be eliminated whenever a regular root
exists. This leaves $d=m-1-6$ variables in addition to $\lambda$,
and $d+1$ equations of degree at most two in those $d$ variables.
Assign $\lambda$ degree one to the $k(T)$ first rows just described
and zero to the others. The number of regular roots is at most
$$
 [u^d v]\,(2u+v)^{k(T)}(2u)^{d+1-k(T)}=k(T)2^d .
$$
For clarity, this multihomogeneous count also bounds regular roots
in the presence of other components. Homogenize on
$\mathbb P^d\times\mathbb P^1$ and connect by a pencil to equations
each factored into two generic linear forms on $\mathbb P^d$ and,
when prescribed, one generic linear form on $\mathbb P^1$. The
factored system has precisely $k(T)2^d$ simple solutions by choosing
one second-factor equation and one linear form from each other
equation. The parameters admitting a root with deficient derivative
rank form a closed algebraic subset by projective elimination, hence
are finite since the factored system avoids them. On their complement
the complex solution count is constant by compactness and the implicit
function theorem. Every finite collection of regular affine roots
of the original system persists on small perturbation.

Flip the signs of the $m-1$ Gaussian coordinates other than the final
one. The positive roots across all these systems map into disjoint
orthants for the original equations by the same flips on $x$.
The law of $f$ is unchanged, so the expected number is bounded by
$k(T)2^d/2^{m-1}=k(T)/64$. This cancels $4^3$ and proves (1).

## Ordering the points

Take six independent points uniform in the unit triangle. Their
volume factor is $2^{-6}$. For each disk all $6!$ assignments to
these points have the same probability of embedding. Count the
assignments which work at **some** $\lambda$, weighting each by
$k(T)$. Let the resulting total be $L$. Thus
$$
 |T_6(1)/6|\le \frac{\mathbb E L}{64\cdot720}.                 \tag{2}
$$
The sweep need not track the original vertex numbers. In projective
coordinates
$$
 s=\frac{x}{1-y},\qquad t=\frac{y}{1-y}
$$
the two coordinates are independent, with $s$ uniform on $(0,1)$
and $t$ of density $2/(1+t)^3$ on $(0,\infty)$. The map preserves
all orientation signs. The corner $C$ is now at upward vertical
infinity, $A$ is the origin, and $B$ moves on the horizontal axis.
An embedding requires $\lambda>\max_i s_i$ since all vertices are
inside the moving triangle. Number the ordered interior $s$ positions
$1,\ldots,6$, set $A=0,B=7,C=8$ in this section, and let $r$ be
the permutation recording ranks of $t$ in this order. It is uniform
on the 720 permutations. The signs of triples containing $C$ are
known from $s$ order alone. Retaining all assignments passing these
tests leaves 17,568 disk and assignment pairs.

For the eight finite points record one bit for each increasing
triple, one meaning counterclockwise. We use necessary conditions
only. For every increasing quadruple $i,j,k,l$, the four bits
$$
 ijk,\quad ijl,\quad ikl,\quad jkl
$$
change at most once. Indeed with three successive slopes $a,b,c$,
the middle comparisons use a weighted average of $b,c$ against
$a$ and $c$ against a weighted average of $a,b$. If the slopes
are monotone the signs are fixed, and at a peak or valley the
comparison of $a,c$ forces one of the two middle signs. We require
the same test with a far-right point at height zero on the first
seven points $0,\ldots,6$. Its triple with $i<j$ is positive just
when $t_i>t_j$. This gives the allowed rank orders $r$ for each
pattern on seven points. For the moving endpoint require $0i7$
negative. A positive $ij7$ for $1\le i<j\le6$ also requires
$t_i>t_j$. These tests give 24,698 patterns on the first seven
points, 330,948 full patterns and 2,930,040 pairs of full pattern
and allowed rank order.

Only $ij7$ bits can change in the sweep, and only from zero to one.
Indeed for $\lambda>s_j$ the determinant is
$$
 (s_j-s_i)(-t_i)+(t_i-t_j)(\lambda-s_i).
$$
The crossings are separate off a null set of point positions.
For a pattern $D$, write $V(D)$ for the list of assignments with
all face tests positive there, and $w$ for the sum of assignment
weights. In increasing binary order for the last bits, compute
$$
 H(D)=\max\left\{w(V(D)),\
    \max_{D'}\big[ H(D')+ w(V(D)\setminus V(D'))\big]\right\},
$$
where $D'$ ranges over retained patterns obtained by turning off
one positive endpoint bit. The difference uses only the assignments
requiring that bit positive. This recurrence bounds the weighted
number of assignments encountered at least once on a path ending at
$D$, by induction on the last crossing. In particular $L\le H(D)$
at the pattern for $\lambda=1$. Unused paths or incompatible rank
choices can only enlarge the bound.

## A finite averaging certificate

We use all six relabellings $g$ of the outer corners by affine maps
of the unit triangle. Each preserves the joint uniform distribution.
The transformed pattern $gD$ is known exactly. Order the six points
by their angles about the new vertical corner, using the triple
orientations with that corner and correcting for the orientation of
the new outer triple. Read off all remaining bits by permutation.
The allowed orders of the new vertical coordinates can then be
used without knowing their actual values.

To restrict the average of these scores, take the following
statistics. For $a=0,1,2$ fixed corners among three chosen points,
sum over every such triple the number of $k$-subsets of the
other interior labels strictly inside that triple. Call this
$C_{a,k}(D)$. The signs determine these integers, invariant under
corner relabelling. Use $1\le k\le3+a$ except for $(a,k)=(2,1)$.
If $m_{a,k}$ is the expected $k$th power of the triple's area
relative to the full triangle, independence gives
$$
 \mathbb E C_{a,k}
   =\binom3a\binom6{3-a}\binom{3+a}k\,m_{a,k}.
$$
With two fixed corners the relative height has density $2(1-y)$,
so $m_{2,k}=2/((k+1)(k+2))$. With one corner use radial fractions
$R$ along rays to the opposite side and parameters $u$ on that
side. These are independent with densities $2R$ and one. The
relative area is $R_1R_2|u_1-u_2|$, giving
$m_{1,k}=8/((k+1)(k+2)^3)$.

For three free points sort their first coordinates $x_0<x_1<x_2$.
Put $w_i=1-x_i$, $D_x=x_2-x_0$, and $s=(x_1-x_0)/D_x$. Given
the first coordinates the three heights are $w_i u_i$ with
independent uniform $u_i$. The relative area is
$$
 D_x\left|(1-s)w_0u_0+sw_2u_2-w_1u_1\right|.
$$
Integrating $u_1$ yields the sum of the two $(k+1)$st powers
of the distances to the endpoints, divided by $(k+1)w_1$.
Both averages agree by $u_i\mapsto 1-u_i$. Expand the first by
the binomial formula and integrate $u_0,u_2$. With ordered density
$48w_0w_1w_2$ for the first coordinates, substitute $s,w_2/w_0,w_0$.
The $s$ integral cancels the binomial coefficient up to $1/(k+2)$.
The remaining beta integral and $w_0$ power give
$$
 m_{0,k}=\frac{96}{(k+1)(k+2)(2k+6)}
 \sum_{j=0}^{k+1}
 \frac{\mathrm B(k+2,k+3-j)}{(j+1)(k+2-j)} .
$$
This gives $1/12,1/72,31/9000$ at $k=1,2,3$.

The [integer certificate](prices.txt) contains 720 prices $p(r)$ in
lexicographic rank order, then 11 coefficients $b_{a,k}$ in
lexicographic index order. Let $p_*(D)$ be the minimum price over
the allowed rank orders of $D$. The exact finite inequality is
$$
 \sum_{g\in S_3}\big(10^4 H(gD)-p_*(gD)\big)
   -6\sum_{a,k} b_{a,k} C_{a,k}(D)
 \le -28899054 .
$$
The [enumerator](envelope.cpp) checks this on all 55,239 orbits.
The coefficients were selected by linear optimization. Only the
integer inequality is used. Every actual rank order has price at
least the indicated minimum. Averaging over the points gives
$$
 \mathbb E L\le
 \frac1{10^4}\left(
 \frac1{720}\sum_r p(r)+
 \sum_{a,k} b_{a,k}\mathbb E C_{a,k}-\frac{28899054}{6}
 \right)=\frac{9351660193}{42000000}.
$$
Apply (2) and the rational alternating bounds for $\pi$ in
[the lower terms](low.md#returning-to-the-physical-coefficient).
This proves the two displayed bounds at the start.

The [Python driver](envelope.py) generates the disk tests, compiles
the C++17 enumeration with GNU libstdc++ and checks the final
rational bounds. The [receipt](envelope.json) includes the exact
averages and the largest certificate gap.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B envelope.py | cmp - envelope.json
~~~
