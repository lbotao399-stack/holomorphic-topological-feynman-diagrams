# Two interchangeable dipole chains on graph 204

Use the [unit source frame](README.md#current-and-orientation-conventions)
and the [original edge list](../fiveloop/enum_d3.json). The two chains
are $0,8,9,1$ and $6,10,11,7$, with unit dipoles on $8\to9$ and
$10\to11$. Write $K[W]$ for the oriented projective integral with
weight $W$ and put $K=K[1]$. In the [complete tensor](current_204.json)
the row for each original edge lists its three current coefficients
for injections at 8, 9 and 10, each balanced at 11. The answer
extends to every balanced rational source on these four vertices by
multilinearity with the usual fifth power of the source determinant.

In addition to all 48 first currents one can insert an arbitrary
power of **either** direct dipole current and arbitrary simultaneous
powers of the four tree probabilities on its chain. This includes
a mixed second moment between the two chains. All 48 coefficients
for each such insertion are determined by the same nine integrations.

## Scalar input and lifts

Use zero-based slots, with three consecutive slots per edge.
Write $F$ for the first current tensor. With the
[bare integral](path_bare.json) the
[full incidence and symmetry equations](../five-loop-completion/current_relations.py)
leave slots $33,34,35,46,47$ free. The first three measure
$5\to7$. The last two measure $10\to11$, and $F_{47}=3K/8$
by the [dipole law](../six-loop-source-polynomials/dipole.md#rescaling-a-single-conductance).

In every one of the 5,972 original numerator terms the two chains
each carry successive exponents $(0,4,0)$. This also follows by
applying the [chain calculation](chain_omissions.md) to the two
dipoles separately. At fixed total resistances the two triples
of shares are independent with parameters $(1,5,1)$.
Since each individual lifted current is affine in the shares, use
the mean shares $(1,5,1)/7$. Suppressing the two chains gives the
following loads on the four endpoints.

| Injection | 0 | 1 | 6 | 7 |
|---|---:|---:|---:|---:|
| 8 | $6/7$ | $1/7$ | $-1/7$ | $-6/7$ |
| 9 | $1/7$ | $6/7$ | $-1/7$ | $-6/7$ |
| 10 | $0$ | $0$ | $5/7$ | $-5/7$ |

For slot 46 the original current is the flow on $6\to7$ plus
$1/7$. Indeed the withdrawal at 11 contributes $-1/7$ to
the source shifted to 6. A further observable below is the
flow on $9\to1$ for injection at 9. It is the old $0\to1$
flow plus $6/7$, so it equals slot 43 plus one.

Eliminating the star at 2 introduces a second $0\to1$ edge,
followed by a parallel merge. All these operations occur at
denominator eight and reproduce the archived 6,923 terms on the
seven-vertex graph. Let $\alpha$ be the merged scalar power
in one term. The original path has unmerged power seven, so the
other power is $\alpha+1$. The share of the merged current on
the old path is integrated by a beta law with parameters
$8-7,8-(\alpha+1)$. Thus for the observable on $9\to1$ use
the merged current divided by $8-\alpha$ before adding $6/7$.
This averaging is valid term by term because the effective
network is independent of the parallel share at fixed merged
resistance.

## Five integrations with a prescribed tree edge

Write $A$ for the conditional first tensor given inclusion of
the entire path $6,10,11,7$ in the tree, integrated against the
exterior marginal of mass $K$. Compute slots $22,33,34,43,46$
of this tensor. Slot 22 measures $3\to4$ in the direction of
injection at 9. For 43 the program uses the final-segment
observable just described.

Specifically the [calculation](current_204.py) sums over all
224 spanning trees of the terminal network. Each summand uses
the monomial in the complementary resistances. For any retained
oriented tree edge the flow is the sum of the loads in the
component of the tail after removing that edge. For a missing
edge the flow is zero. Add the lifting constant in each tree
whether or not the measured edge was retained. To obtain the five
additional numerators restrict this sum to trees containing $67$.
This restriction applies to the lifting constant too.

For justification, at the original exterior lengths conditioning
on all three segments gives the electrical solution in the limit
of zero total path resistance. The inclusion probability is the
complement polynomial's constant term in that resistance divided
by the full polynomial. The star and parallel operations preserve
the edge $67$, its terminal potentials and its inclusion probability
by electrical reduction. Thus the restricted tree sum after
division by the ordinary tree sum gives exactly the conditional
response times the inclusion probability. The latter has mean
$1/8$ independently of the exterior. The stored short integrals
therefore give $A$ upon multiplication by eight, with a further
subtraction of $K$ at slot 43. Directly multiplying the scalar
inputs by the tree numerators raises the denominator to nine.
The [paired path integration](../zigzag-angular/paired.py) checks
the scalar cuts before forming any plane sums.

The two chains reverse simultaneously under
$(0\,1)(3\,4)(6\,7)(8\,9)(10\,11)$.
This preserves the tree condition. Its equations and conservation
have rank 39. With the path contracted, the injection at 10 and
withdrawal at 11 flow only on the middle segment. Fixing slots
23, 35, 44 to zero and 47 to $K$ raises the rank to 43. This
leaves precisely the five computed entries. As a further check
$A_{46}=8F_{46}-K$ follows independently from the break cases below.

## All powers on either chain

Let $L,M,R$ be the three conditional integrated tensors when the
first, middle and last segment, respectively, is omitted from the
right chain. On an edge outside this chain write the response
in $M$ as $(x,y,z)$. When the first segment is omitted both
internal sources attach at 7, and when the last is omitted both
attach at 6. Hence the corresponding rows in $L$ and $R$ are
$(x,y,0)$ and $(x-z,y-z,0)$. Since
$8F=A+L+5M+R$ and the third exterior column in $A$ vanishes,
$$
 z=\frac85 F^2,\qquad
 x=\frac{8F^0-A^0+z}{7},\qquad y=\frac{8F^1-A^1+z}{7}.
$$
On the middle segment the three omitted cases give respectively
$(0,0,K)$, $(0,0,0)$ and $(K,K,K)$. The other two segments follow
by conservation on 10 and 11.

Use indices $0,1,2,3$ for the four cases in order $A,L,M,R$.
Let $w_i$ be their tree probabilities, $b=1-w_2$ the direct
current, and $s_i$ any nonnegative powers of $w_i$. Put
$\alpha=(1,1,5,1)$, $\beta_i=\alpha_i+s_i$, $p=\sum_i\beta_i$.
With $(t)_m$ denoting the rising factorial, the multiplier on
tensor $i$ in the first integral weighted by $b^m\prod w_i^{s_i}$
is
$$
 \frac{\prod_j(\alpha_j)_{s_j}}{(8)_{p-8}}\,
 \frac{(p-\beta_2)_m}{(p)_m}\,
 \frac{\beta_i}{p+m}
 \begin{cases}
 1,& i=2,\\[2pt]
 (p-\beta_2+m)/(p-\beta_2),& i\ne2 .
 \end{cases}
$$
This is the [chain Dirichlet integral](chain_omissions.md#setting-and-theorem)
with one additional power of $w_i$. Transport all rows and source
columns by $(0\,6)(1\,7)(2\,5)(8\,10)(9\,11)$ for the left chain.

For the [two simultaneous dipoles](simultaneous.md#two-dipoles)
write $a$ for the direct left current and $l,r$ for the cross
currents. In particular the above formula for $m=1$ determines
$K[ab]$, hence $K[lr]=9K/8-8K[ab]$. The
[inverted identity](../../../notes/reviews/2026-12-13-dipole-determinant.md)
gives the extra check for $m\ge1$
$$
 K[ab^m]=\frac38\frac{(3)_m}{(8)_m}K
    -\frac{m}{8}\frac{(4)_{m-1}}{(10)_{m-1}}K[lr].
$$

## Sign thresholds at every direct power

For the right reading write $P=(A+L+R)/3$. Set the four extra
powers to zero. The preceding formula reduces the entire tilted
tensor to
$$
 \frac{(3)_m}{(8)_m}\,\frac{8F+mP}{8+m}.
$$
For the left reading use the transported $P$. Thus each sign is
a single affine test in the nonnegative integer $m$.

The 157 full equations have rank 43. The resulting first tensor
has 31 positive, 15 negative and two zero entries. The zeros
are slots 20 and 22. At positive powers slot 20 remains zero.
Slot 22 is negative for the right reading and positive for
the left. Exactly two other slots change sign for each reading.

| Weight | Negative through $m$ | Positive from $m$ | Slot |
|---|---:|---:|---:|
| $b^m$ | 2 | 3 | 31 |
| $b^m$ | 36 | 37 | 30 |
| $a^m$ | 2 | 3 | 1 |
| $a^m$ | 36 | 37 | 9 |

Indeed the signs at zero and of the limiting rows exclude all
other changes. At the two consecutive integers in each row the
replay tests $8F+mP$ directly against bounds from 96 terms of
the Euler transformation of the alternating zeta series.
The first tensor and the four conditional tensors stacked
together each have rational coefficient rank four on
$1,\zeta(3),\zeta(5),\zeta(3)^2$.

One mixed value in these conventions is
$$
 \begin{aligned}
 K[lr]={}&
 \frac{66561399327328753}{2048979178560061440000}
 -\frac{18390550816063}{411060637674086400}\zeta(3)\\
 &-\frac{64677013}{7414513666560}\zeta(5)
 +\frac{10570939}{503454631680}\zeta(3)^2 .
 \end{aligned}
$$
Both $K[lr]$ and $K[ab]$ are positive. This is a signed integral
calculation. Positivity of the exterior density is not assumed.

## Replay

The [program](current_204.py) records the terminal scalar and
plane checksums, boundary terms and remaining simple poles for
all nine evaluations. The ninth is redundant and checks
$8K[w_0Y_{46}]=8F_{46}-K$, with $Y_{46}$ the current in slot 46.
There are 42 tests on each chain with additional powers, including
both sums of degree ten and fifteen in the omission probabilities.
For an interrupted job keep the export directory and use
`--resume` with the same path. From this directory run

~~~sh
archive=$(mktemp -d)
python3 -B current_204.py --export "$archive" | cmp - current_204.json
python3 -B ../../../notes/reviews/2026-12-13-current204.py "$archive" | cmp - ../../../notes/reviews/2026-12-13-current204.json
~~~
