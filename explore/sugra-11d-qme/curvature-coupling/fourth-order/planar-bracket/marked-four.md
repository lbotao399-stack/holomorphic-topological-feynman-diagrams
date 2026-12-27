# The complete four-loop term with one cubic Moyal insertion

Work in the [planar master equation](all-orders.md) and its
[rank-one five-dimensional normalization](projections.md#five-dimensional-normalization-and-replay).
For $s=\lambda g$, $d=-\operatorname{tr}M^2/2$ and
$V=(\operatorname{tr} M^3)^2$ let $c_7$ multiply $s^7x^{15}$ in
the binary multiplier $F(x)$ at area $x$. The result is
$$
 \begin{aligned}
 c_7&=\frac{3d^7}{14014000}
      -\frac{97767466371161}{1992051524778239925000}d^4V
      +u_7 dV^2,\\
 u_7&=\frac{178354833681247665295712626003051363}
                {29313682516861043823323349484264453125}
      -\frac{887721272454600733052656331863}
                {1439998034570336305774854144000000}\pi^2,\\
 &\hspace{8mm}43307672109<10^{20}u_7<43307672110 .
 \end{aligned}                                                   \tag{1}
$$
The first two terms come from the [Moyal series](README.md#quadratic-normal-potential)
and the [two theta graphs](theta.md). The last uses the full four-loop
integral below. Its contribution to the five-dimensional multiplier is
$u_7\sigma_2\sigma_3^4x^{15}/(24\cdot1536^2)$.
The [ordered M2 intervals](line7.md#the-complete-interval-sum) account
for strictly between $70.24$ and $70.25$ percent of this last coefficient.
Equation (1) fixes a higher vertex with the original coupling relation.
The unrestricted [seventh-order equation](../../../quantization/) remains open.

## Integrated contact

Take $K_7=(384/\pi)^2 D\mathcal O_4(x)[x^3]$ as in the
[projected equations](projections.md). The variation replaces one
of the ten incoming areas by its cube, summed over all vertices.
On the [soft frame](soft_core.md) take momenta
$(-2\tau,-\tau),(1,0),(0,1),(-1+2\tau,-1+\tau)$.
The 50 four-input graphs each have four choices of soft slot.
Removing the slot gives 34 classes. Graphs 0 through 10 together
give the first ten classes. Each of the following four subtotals
is strictly negative.

| Integration | Number of graph and slot choices | Receipts |
|---|---:|---|
| [Two arms and tetrahedra](marked-k4.md) | $12+32$ | [First three graphs](marked_sp.log), [next eight](marked_k4.log) |
| [Prisms with a bare triangle](marked-prism.md) | $30$ | [Ten classes](marked_prism.log) |
| [Two hard marks on one edge](marked-pairs.md) | $12+22$ | [Paired](marked_pairs.log), [including the other positions](marked_double.log) |
| [Three distinct hard edges](marked-distinct.md) | $91+1$ | [Ten classes including 33](marked_distinct.log) |

The sum after removing the common $\pi^2$ and restoring $384^2$ is
$$
 \begin{aligned}
 [\tau^3]K_7={}&-\frac{2676601392821218483489580100618680193173}
                          {2110585141213995155279281162867040625000}\\
 &+\frac{26269740594505805848676452910581}
              {204444165401961327363096576000000}\pi^2 .
 \end{aligned}                                                   \tag{2}
$$
For the independent count, retain just the endpoints and length
of each of the nine chains. Minimize the sorted multiset over all
$6!$ vertex permutations. Multiply the multiplicity of its minimum
by the factorials of the multiplicities of identical chains to obtain
the automorphism order. Use this once with all four marks and again
after erasing each possible soft mark. For the last ten classes the
[replay](marked_four.py) reconstructs the ordered flags and counts the
inverse splits. For any four-input graph the number of inverse splits
times its automorphism order equals the number of its soft slots in
that class times the three-input automorphism order.

## The second computation of the source

Use the [theta integral](projections.md#eliminating-the-unknown-action-coefficients)
$\Theta$ including $384/\pi$. Let $S_j$ be the sum of the $j$th powers
of the six vertex areas. At zero soft momentum discard the vanishing
area in $S_j$. Let $\dot S_j$ denote its first variation on the soft
family. The bare determinant has the form $d_1\tau+d_2\tau^2$ since
only two source columns vary. Each area is affine and the soft area
is $\tau a$. For the product $B$ of the other five areas and any
multiplier $L$, take
$$
 [\tau^3]\big((d_1\tau+d_2\tau^2)\tau a B L\big)
 =a\big((d_1\dot B+d_2B)L+d_1B\dot L\big)\big|_{\tau=0}.
$$
The sum over all 24 labelings on each of the two shapes gives
$$
 \begin{aligned}
 [\tau^3]\Theta(S_6)&=\frac{1875129833153}{5043934584438750},\\
 [\tau^3]\Theta(S_8)&=\frac{170371469273762}{1242209000712054375},\\
 [\tau^3]\Theta(S_2S_6-S_8)&=\frac{13004110758481}{438426706133666250}.
 \end{aligned}
$$
The last subtraction removes the doubly occupied site. With
$b_3=-323/675675$, $b_4=-6200209/45831035250$ and
$u_6=[V^2]c_6$ from the [unmarked integral](soft_distinct.md), this gives
$$
 \begin{aligned}
 210u_7-6u_6+[\tau^3]K_7
   &=-[\tau^3]\Theta\big(b_4 S_8+b_3(S_2S_6-S_8)\big)\\
   &=\frac{69021433724841975719}{2108582388870423672612656250}.
 \end{aligned}
$$
This agrees with the independent [six-frame interpolation](projections.log).
Substituting (2) yields (1). The fraction supplied by the new contact obeys
$$
  \frac{4632}{10000}<-\frac{[\tau^3]K_7}{210u_7}<\frac{4633}{10000}.
$$
For general waves subtract $u_7$ times the second column and $u_6$
times the third from the first in the order-seven block of the
[projection data](projections.log). The [result](marked_four.log)
lists all five coefficients of $K_7$ on
$\Delta(P^5,P^3Q,P^2H,PQ^2,QH)$, with rational and $\pi^2$ parts
separately. The [four unmarked coefficients](soft_distinct.log)
complete all nine. For signs use the alternating truncations of
$16\arctan(1/5)-4\arctan(1/239)$ with $(32,13)$ and $(33,12)$ terms.

The independent graph census, direct theta derivatives and checks on
the real angular shifts were developed with an independent reviewer.
For the integral replays use the four linked calculations above. For
the aggregate and the two independent soft sources, run

~~~sh
set -eo pipefail
python3 -IB projections.py --full | cmp - projections.log
python3 -IB marked_four.py | cmp - marked_four.log
python3 -IB marked_line.py | cmp - marked_line.log
python3 -IB marked_angles.py | cmp - marked_angles.log
~~~
