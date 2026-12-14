# Separate signs after the marked contraction

In the [folded Cartan equation](fold.md) the weighted sum over
**the 1,143 six-loop placements alone** has strictly negative
coefficient of $N^6$. This includes every placement left after
contracting the 149 marked triangles and removing the known graph.
It does not use a sign for the lower powers on those 1,143 placements.

Use the [disk normalization](disk_map.md) $T[i]$ and let $R$ be
the sum of the 84 supported disks corresponding to those remaining
terms. The physical contribution to the coefficient of $N^6$ is
$R/6$. For the 12 disks belonging to the 149 marked placements let
the sum be $M$. Then
$$
 \boxed{\begin{aligned}
 -250741352291420&<10^{20}R<-211825540678,\\
 -107047820161858&<10^{20}M<-39404715318014 .
 \end{aligned}}
$$
Thus neither of these two loop contributions can vanish separately
at leading order. In particular either may be omitted, or multiplied
by an arbitrary nonnegative constant, without losing the leading
negative sign of the normalized sixth-order coefficient. This latter
statement includes the unchanged finite term.

## Keeping the six-loop part separate

The [disk identification](disk_map.json) matches the 12 marked disks
to trivalent indices $97,106,204,232,286,292,295$. Disk 1385 is
the exact subtraction, already included in the finite column. This
leaves 31 trivalent indices with the 84 disks counted in $R$.
All other indices in the 1,143 have zero sixth-power contribution.

The [joint estimate on 75 disks](mesh_bounds.md) contains all 52
elementary disks and 23 negative cuts. Only eight further positive
cuts and disk 1055 must be added to obtain $R$. Consequently the
[height upper estimates](height_upper.json) and the
[three-cut lower estimate](three_lower.json) give
$$
 R<
 -\frac{2192812239787724127759575972784}{2^{112}512\pi^3}
 +\frac{25318}{10^{11}\pi^2}
 -\frac{116825872196}{10^{20}} .
$$
Even before the last subtraction, the right side scaled by $10^{20}$
is below $-94999668482$.

For the lower bound, the [cut partition](mesh_cuts.json) places all
12 marked disks in networks $0,1,2,6$ and the removed disk alone in
network 3. Summing the negative prices from
[networks 4, 5, 7, 8, 9, 10](affinity_cuts.json) and all
[elementary networks](affinity.json) gives
$$
 R>-\frac{831935448808698053504000767+
              2321799033053951599410004126}{2^{96}512\pi^3}.
$$
The elementary part includes strictly positive monomial integrals,
so dropping all positives is strict.

## Five loops and the physical normalization

In the [simultaneous rank calculation](marked_prices.md) the marked
weight before the common factor has sixth-power coefficient
$\pi q_6/10^{12}$. The [disk correspondence](disk_map.md)
gives $M=q_6/(10^{12}\pi^2)$, as the physical factor is
$1/(6\pi^3)$ and the disk sum enters divided by six.
Only cores 1 and 3 have a nonzero sixth power, so use the unrounded
endpoints on just these two cores. The [replay](loop_split.py)
uses separate upper and lower estimates for $\pi$ and checks the
disk partition. It also checks the exact sixth-power finite term
of [the shifted formula](star.json) against
$$
 \frac{T[1385]}6 -\frac{3261482016059593}{1482902733312000000}
              +\frac{101866583257931}{482061079019520000}\pi^2 .
$$
In particular $T_6(1)=R+M+T[1385]$ with that disk entered once.

The finite column and all marked integrals combined already have
negative coefficients at **every** positive rank power. Including
the physical normalization, their enclosures scaled by $10^{20}$ are

| Power | Lower | Upper |
|---:|---:|---:|
| 2 | −90048939813014741 | −81582011995679199 |
| 4 | −40502190388143638 | −39588375987682341 |
| 6 | −11398154235414453 | −11386880384607145 |

These are the three finite entries evaluated in $1,\pi^2,\pi^4$
plus the [bounds on the 149 placements](marked_prices.json)
divided by $6\cdot10^{12}\pi^2$. The two lower-power signs for the
**full** answer remain open.

## Sharper leading and phase intervals

Use the phase formula of [the earlier bounds](mesh_bounds.md)
with the new input interval. With $k_j^{\rm top}$ denoting the
coefficient of $N^6$ in the normalized order-$j$ cubic, this gives
$$
\begin{aligned}
 -360819615053322&<10^{20}T_6(1)<-42646983458738,\\
 -11439944460796356&<10^{20}k_6^{\rm top}<-11386915688863925,\\
 -2617697267852163&<10^{20}k_7^{\rm top}<-2564668495919732 .
\end{aligned}
$$
In the same four-node formula, $m_6$ is the sixth moment around
$1/2$, the phase locations are $1/2\pm\sqrt{u_i}$ and the
individual weights $w_i/2$, with $w_2=1-w_1$. The quadratic
isolation and interval checks now give
$$
 \begin{aligned}
 54480899030869452&<10^{20}m_6<92661614822219391,\\
 6256029979&<10^{12}u_1<35711726917,\\
 108314987353&<10^{12}u_2<228533055996,\\
 571385293887&<10^{12}w_1<925898897434 .
 \end{aligned}
$$
These refine the same truncated formula through order seven.

## Consequences at finite rank

For an upper estimate with positive quadratic and quartic
coefficients $p,q$ and negative sextic coefficient $r$, test
the sign of
$$
 \sum_{\substack{i=2,4,6\\ i\ge j}}
       \frac{i!}{(i-j)!}N^{i-j}
       \begin{cases}p&i=2,\\q&i=4,\\r&i=6.\end{cases}
$$
After division by $N^{6-j}$ this is nonincreasing for positive $N$.
A nonpositive constant term may be omitted. Each entry below is a
sufficient real-rank threshold for strict negativity of the indicated
derivative, order zero meaning the value. At orders five and six
every positive rank works.

| Order of rank derivative | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Full sixth-order cubic | 1470 | 1201 | 930 | 658 | 380 | 1 | 1 |
| Six-loop integral part alone | 834743 | 681565 | 527938 | 373309 | 215530 | 1 | 1 |

For the first row take the [conditional strand bounds](../paired-extra/strand_condition.md)
$p=2058259/1000,\ q=245998/1000$ and the new upper endpoint for
$k_6^{\rm top}$. For the second subtract the respective unrounded
lower estimates on the finite and marked parts together from $p,q$,
and use the unrounded upper estimate on $R/6$ for $r$.
The [receipt](loop_split.json) uses the least integer thresholds
from these specific tests. They need not be sharp for the integrals.
The [seventh-order test](loop_seven.md) uses the same argument.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B loop_split.py | cmp - loop_split.json
~~~
