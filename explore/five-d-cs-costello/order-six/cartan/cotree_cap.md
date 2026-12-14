# A sign for the entire sixth-order cubic at large finite rank

Write $k_6(N)$ for the coefficient after dividing by
$(\epsilon\pi\nu)^3$, the sixth power of the momentum determinant
and the commutator trace, as in the [three-point formula](README.md).
The following sufficient threshold includes all rank powers
of the **integrated** cubic.
$$
\boxed{\begin{gathered}
 k_6(N)=-1/720+c_2N^2+c_4N^4+c_6N^6,\\
 k_6^{(j)}(N)<0\qquad (0\le j\le6,\ N\ge2507).
\end{gathered}}
$$
Here the derivatives are of the polynomial in the formal rank.
Combine the [joint area bounds](../paired-extra/sweep.md)
with the [two-sided leading bound](mesh_bounds.md). For positive
$N$, divide the upper estimate by $N^2$ and omit the negative
[constant term](../zero-rank/README.md). At $N=2507$ this gives
$$
 \frac{6081041}{1000}+\frac{714958}{1000}N^2
 -\frac{11384484505617481}{10^{20}}N^4
 =-\frac{352881639985573187284901881}{10^{20}}.
$$
After division by another $N^4$ the bound decreases. For the
$j$-th derivative multiply by $N^j$ and divide by
$6!/(6-j)!$. The upper bound on each lower positive power
only decreases, proving the assertion. This threshold need not
be sharp. The [transition at rank six for repeated diagonal colours](../tensor/README.md#4-a-rank-threshold-on-the-cartan-subalgebra)
concerns a different quantity, the quartic contact sum.

The following independent estimate applies even with the
**absolute density inside** every integral and permits exponential
moments in the lengths. It supplies a second sufficient threshold
directly on the trivalent integrals.

## Three cotrees and an estimate in each sector

Use the [folded equations](fold.md), preserving the finite column
of [the triangle calculation](star.json), all 1,143 six-loop
placements and all 149 marked five-loop placements. We only need
absolute estimates for the first two columns. Let $h=5,6$ be
the loop number, $E$ the edges and $n=3h-3$ their count. Use the
cycle matrix $C$, its columns $C_i$, the metric
$G=C\operatorname{diag}(T)C^{\mathsf T}$ and
$H_{ij}=C_i^{\mathsf T}G^{-1}C_j$. A cotree is the complement of
a spanning tree. The nonzero order-$h$ cycle minors are precisely
the cotree minors and have absolute value one. Thus
$$
 U=\det G=\sum_{I\text{ cotree}}T^I,\qquad
 p_I=T^I/U,\qquad T^I=\prod_{i\in I}T_i .
$$

Use the edge with largest total length as section $s$. In both
formulas first expand the holomorphic determinant by its two rows
of momentum blocks. Each summand uses two ordered cotrees $I,J$.
Use the following data, with $b$ a multiset of edge labels and
$D_*$ an ordinary set of size $6-h$.

* For $h=6$ use the [separate insertions](edge_poles.md). For an
  insertion on edge $e$ take $b$ to be the three marks with their
  multiplicities together with $e$, and $D_*=\varnothing$.
  The curvature edges constitute a cotree $K$. Each of their
  fifteen pairings carries the prefactor $1/8$. The
  [reduced velocity](velocity.md) $(x,y)$ is constant along
  the edge. Use
  $w=\max(|x|,|y|,|x-y|)/|D|$, with $D$ the signed denominator.
  Halve $w$ for an ordered pair of marks, accounting for its
  position volume. In that case the twice-marked edge has
  zero reduced velocity.
* For $h=5$ use the
  [four-row Pfaffian minor formula](fractions5.md#chart-and-polynomial-part).
  The marks alone give $b$ and $D_*=\{d\}$ is the distinguished
  edge. Completing the minor by the flag column $C_d$ makes a
  cotree $K$ containing $d$. There are three pairings of the other
  four edges. Use $w=|[3w_a+w_c,p]|/(16|D|)$ in the
  [marked convention](fold.md#five-loops-with-a-distinguished-square-root).
  This incorporates the Pfaffian factor $1/4$ and the flag factor
  $1/4$. Keep the factor $\pi$ separately.

Put $R=K\setminus D_*$. We require $s\notin R$, and as multisets
$$
                  I+J=(E\setminus\{s\})+b-R.                  \tag{1}
$$
Indeed $R$ takes the ordinary curvature columns and the remaining
ordinary columns enter the holomorphic determinant. Marks and
the six-loop insertion enter it as additional columns. In particular
the choice of $I,J$ fixes $K$.

All ordinary currents obey $|a|,|b'|,|a-b'|\le1$ in the two
momentum coordinates $(a,b')$. For each of these three linear
functionals the original sources give a unit source and a unit
sink. A voltage cut through an edge gives the bound on each
segment and averaging preserves it. The mark jumps satisfy the
same bound. In (1), a label occurring twice on the right must be
in both cotrees. Combining the two possible orders of its columns
in the determinant gives the bracket of their momentum vectors.
Indeed swapping their assignments changes the determinant sign
and preserves the cycle entries. This holds independently on
all doubled labels. The hexagon given by the three inequalities
has vertices $\pm(1,0),\pm(0,1),\pm(1,1)$. Thus brackets cost at
most one, or at most $\max(|x|,|y|,|x-y|)$ for a bracket with the
velocity. The same bounds apply to individual components. This
explains why no additional multiplicity is needed in (1).

After taking these constants outside, each pairing and triple
is bounded in absolute value, relative to the logarithmic
measure on the remaining lengths, by
$$
               p_Ip_J\sqrt{p_K}
                      \prod_{\{i,j\}\text{ pair in }R}
                             |\sqrt{T_iT_j}H_{ij}|.          \tag{2}
$$
For example the length powers on the right are one per ordinary
edge except $s$, the powers $b$, and an extra half on $d$ when
present. The denominator outside the pairings is $U^{5/2}$.
These are exactly the factors of the two length formulas after
converting to logarithmic measure. The estimates are uniform
in the mark positions.

For distinct $i,j$ we have
$$
 |\sqrt{T_iT_j}H_{ij}|\le
 \min\{1/2,\exp(-|\log T_i-\log T_j|/2)\}.
$$
For the first bound the matrix of the scaled pairings is positive
semidefinite and so is its complement in the identity, by
$C\operatorname{diag}(T)C^{\mathsf T}=G$. Apply both inequalities
to sums and differences of the coordinate vectors. For the
second, correct an initial unit flow on $j$ by a cycle to obtain
the voltage flow between its endpoints. On $i\ne j$ the corrected
current is $-H_{ij}T_j$, of magnitude at most one by a cut.
Interchange $i,j$.

Order the lengths decreasingly. At each nonempty proper prefix
$S$ write $t_S$ for the nonnegative gap between consecutive log
lengths there. These gaps have unit Jacobian in the chosen section.
Put $r(S)=\operatorname{rank}C_S$, $l=|S|$, $r=r(S)$,
$b_S$ the count from $b$ in $S$ and $\delta=|S\cap D_*|$. The
number $u=|S\cap R|$ obeys
$$
 u\ge k=\max(0,h-r(E\setminus S)-\delta,l-1+b_S-2r).
$$
The first rank restriction comes from $K$, the second from (1).
Choosing independent columns greedily in this order gives one
cotree attaining $r(S)$ on every prefix. Bound $U$ below by its
monomial. In (2) the three probabilities therefore supply decay
at the gap of at least
$$
 (5r-2l+2-2b_S-\delta+u)/2 .
$$
Each crossing pair adds half a unit, and at least one crosses
when $u$ is odd. Thus the decay is at least
$$
 g(S)=\tfrac12(5r-2l+2-2b_S-\delta+2\lceil k/2\rceil).
$$
The [replay](cotree_cap.cpp) checks $2g(S)\ge1$ throughout.

## Integrating the envelope

Let $H$ be the maximum over omitted edges of the number of
ordered triples allowed by (1). Write $p=\lfloor h/2\rfloor$.
For one pairing rule the sum of (2) is at most
$$
          \min(2^{-p}, H\exp(-\sum_S g(S)t_S)).
$$
Indeed the first bound drops $\sqrt{p_K}$ and sums $p_Ip_J$ over
all ordered cotrees. For $H>0$ choose $L\ge\log(2^p H)$.
Integrating the envelope gives at most
$$
      2^{-p}\sum_{i=0}^{n-1}\frac{L^i}{i!}
                     \prod_S g(S)^{-1}.                     \tag{3}
$$
Scale the gaps by $g(S)$ and sum them to a variable $y$ with
volume element $y^{n-2}dy/(n-2)!$. Use the constant bound up
to $L$, then $2^{-p}e^{L-y}$ and integrate by parts. The
[driver](cotree_cap.py) takes $L=a/128$ by checking that the
degree-three Taylor lower bound of $\exp(1/128)$ raised to $a$
reaches $2^pH$. The case $H=0$ costs zero.

For the sum of products over orders, start at $P(\varnothing)=2^{64}$
and for nonempty proper subsets use
$$
 P(S)=\left\lceil\frac{\sum_{i\in S}P(S\setminus\{i\})}{g(S)}
               \right\rceil.
$$
Then $2^{-64}\sum_{i\in E}P(E\setminus\{i\})$ is an upper
bound on the desired sum by appending the last edge. All terms
at size $l$ are at most $2^{64+l}l!$, by the integer upper
bound $2\sum P$ before rounding. Even the doubled sums with
rounding offsets fit unsigned 128 bits. For (1) the program
tabulates $I+J$ in base three, then counts compatible $K$.
An index has at most $\binom{12}{6}=924$ preimages. The tests
on repeated labels and $s\notin R$ exclude digits outside
$0,1,2$. There are at most 2,000 choices of $K$.

The [record](cotree_cap.json) uses 12,143 contributions in
3,961 classes under graph automorphisms, retaining both absolute
weights separately. Multiply (3) by $15w/8$ for six loops or
$3\pi w$ for five, always with the overall $1/(6\pi^3)$.
Use the [rational lower bound for $\pi$](mesh_sign.md), and
for each finite row $(A,B,C)$ add $|A|+10|B|+100|C|$.
This gives the independent bounds
$$
 |c_2|<59576935908172,\qquad |c_4|<8076975477607.
$$
Together with the same leading term they give $N\ge266359198$
by integer bisection. These looser bounds also control the sums
of absolute contributions separately, including the separated
edge insertions before all core length integrations.

In fact one may multiply each integrand by
$(\max T_i/\min T_i)^\eta$ on its core, for $0\le\eta<1/2$.
The displayed absolute bounds then suffice after multiplication
by $\exp(64\eta)/(1-2\eta)^{14}$. To see this, the extra factor
is at most $e^{2\eta y}$ since all $g(S)\ge1/2$. For $y\le L$
use $2^{-p}e^{2\eta L}$, and for $y>L$ use
$2^{-p}e^{L-(1-2\eta)y}$. Both cases are bounded by
$$
 2^{-p}e^{2\eta L}\min(1,e^{L-(1-2\eta)y}).
$$
Apply (3) after rescaling $y$ and use the verified $L<32$.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B cotree_cap.py /tmp/fold.jsonl | cmp - cotree_cap.json
~~~

The [folded stream](fold.md) is the only required intermediate input.
This estimate does not determine either individual lower-power sign.
