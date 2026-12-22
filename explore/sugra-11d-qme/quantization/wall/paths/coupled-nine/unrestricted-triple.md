# Three quadratic insertions on six full currents

In the [sourced point coefficient](secondary.md#the-sourced-coefficient) at determinant nine, take a relative degree-five cocycle with six closed two-form jets and the exterior two-form mark. **If it vanishes on four quadratic fields, it is exact.** The number of differentiated currents is unrestricted. This leaves the fourfold and fivefold restrictions. We work on the free current module.

Use the [ordered equation](triple-slot.md#the-ordered-equation), with $Q=L_2$ the quadratic divergence-free fields, $L_m$ the divergence-free fields of order $m$, $K_j$ the kernel of the alternating bracket on $j$ quadratics, and $D$ the alternating action on ordinary arguments. The threefold restriction $J$ has two ordinary vectors and six currents. Both vector orders are at least three. Closure gives $DJ=0$ on $K_4$, on full jets by the same order bound. We need
$$
                         J=DF\quad\text{on }K_3.                 \tag{1}
$$

## Highest weights at one active vector

Choose one ordinary vector as active. At its smallest order $m$, only the action on that vector contributes in order $m-1$. For this leading equation each of the remaining slots can be frozen as a finite tensor, already in its actual symbol module. Thus a current retains its gradient condition throughout.

Take highest vectors for the five-dimensional linear group on the dual of $K_3\otimes L_m$. Order the coordinate directions as $5,1,2,3,4$. In argument weights count upper labels positively. Write $-d$ for the first weight, so $d$ is the largest lower count. Write $v$ for the four subsequent weights in increasing order. The total argument weight is $-m-2$. The negative part of the ordered weight has at most four entries. Indeed the lower labels are in four symmetric powers, from the three fields and the active vector, so Pieri gives at most four rows. Tensoring by vector outputs only increases argument weights in the dominant decomposition. Consequently
$$
          2\le \left\lceil\frac{m+2}{4}\right\rceil\le d\le 10,
       \qquad m=d-2-\sum_{i=1}^4v_i\ge3 .                         \tag{2}
$$
The sum uses the horizontal directions. For the upper bound, the determinant weight is nine and only the other ordinary vector can add an output among the frozen arguments. Invariance pairs the active type with its complementary frozen type.

Represent the active vector by momentum $p=(x_1,x_2,x_3,x_4,t)$ and polarization $u$ with $p(u)=0$. For a highest array $A$ of active order $l$ and distinguished arguments $Z$, the raising equations for the matrix units $E_{5i}$ give
$$
 A(Z;p,u)=t^l A(g Z;e^5,u_{\rm hor}),\qquad
 g=1+\sum_{i=1}^4 (x_i/t)E_{5i}.                                  \tag{3}
$$
Here $E_{5i}$ sends basis vector $i$ to vector five, and $g$ acts on every distinguished field. In fact $p g^{-1}=t e^5$ and $g u=u_{\rm hor}$ by incidence. This proves injectivity of evaluation and gives a rational extension of any horizontal highest array of the indicated weight. Equivariance under the shears and diagonal matrices follows directly from (3).

At $p=e^5$, horizontal differentiation in (3) acts by $E_{5i}$ on the distinguished arguments. The vertical derivative has coefficient $d$ plus their fifth weight, and a second derivative lowers the available order by one. More explicitly, the mixed derivative with one horizontal derivative has multiplier $l-1$ on that derivative. Extend off incidence by ignoring $u^5$ in (3). Thus the active operator
$$
       p_i\partial_{p_j}\partial_{p_k}A(u)
       - u^j\partial_{p_k}A(e_i)-u^k\partial_{p_j}A(e_i)
$$
for $z^jz^k e_i$, taken in divergence-free combinations, gives exactly the [horizontal test](triple-frame.cpp). Equivariance transports the equation at $e^5$ to the whole chart. The ranks at (2) therefore give (1) for the active action, initially with rational $F$ of order $M=m+1$.

On a pair of fields with fifth lower count $c$, (3) has power $t^{d-c}$ before the incidence reduction. Indeed each shear in the expansion raises the fifth argument weight by one, and the final argument weight is $M-d$. Reducing $x_1u^1$ can introduce $tu^5$. Hence the [polar bounds and test](triple-slot.md#the-polar-terms) apply with $c\ge 2+r+\mathbf1_{f=5}$ on $t^{-r}x^\alpha u^f$. We have $M\le 14$ since the three distinguished fields contribute at most three fifth outputs at $p=e^5$, so $m\le d+3$. The rank 81373 including 4183 bracket coordinates gives no pole on $K_2$.

Thus the actual polynomial action has image containing every required highest vector of its kernel at the next term. By complete reducibility it contains the required full types and admits an equivariant section there. Tensor with the frozen arguments, keeping their orders and symmetries. Subtraction by the full action leaves only larger active orders, since action on any other argument retains order $m+1$. The total weight is finite and $D^2=0$ on bracket kernels. Iteration gives (1) with $F$ polynomial of active order at least four.

## Constant and linear arguments

Set the other ordinary vector to a constant. On the [augmented kernels](triple-slot.md#constant-fields-and-linear-fields) $B_j\subset K_j\otimes L_0$ the constant restriction of $F$ satisfies the action equation on $B_3$. The same one-vector argument now has distinguished fields in $B_2$, smallest active order $m\ge4$, total argument weight $-m$, and at most three negative entries. Thus
$$
      2\le\lceil m/3\rceil\le d\le9,\qquad d\ge -v_1,
               \qquad m=d-\sum_{i=1}^4v_i .
$$
The [augmented chain test](triple-low.hpp) now checks all weights in grades one through three. The input and first kernel counts summed over sorted weights are $(34,29),(566,427),(10386,6030)$. These certify exactness beyond the first term and the cycles used at both primes.

Write $k_j$ for the horizontal multiplicity on $B_j$ with active polarization. For $B_0=L_0$, $k_0$ is one at $(0,0,0,1),(0,0,0,2),(0,0,1,1)$ and zero elsewhere. The [865 nonzero tests](triple-low.cpp) through $d=12$ give lower bounds $k_1-k_0$ and $k_2-k_1+k_0$ on the two consecutive ranks. Their sum is $k_2$. The primitive on $B_1$ is polynomial immediately from (3), since a single quadratic and a constant have fifth lower count at most two. This proves exactness on $B_2$ by active-order induction, with primitive order at least five.

Extend that primitive in the distinguished labels and support it on the constant slot. Subtract its action. The remaining constant restriction factors through the alternating map replacing the constant by its bracket with one quadratic. Subtract the action of the corresponding coefficient on a linear slot, of active order at least four. Now $F$ vanishes on that constant slot and has active order at least three. Applying (1) on a constant and using augmented grade-three exactness gives the [linear factorization](triple-slot.md#constant-fields-and-linear-fields). Its correction is supported on one ordinary quadratic with active order at least three. Subtract its action. Both vector orders in $F$ are now at least two, and (1) still holds. Alternate the ordinary vectors and symmetrize the currents.

## Two extra quadratic arguments

The [linear equation](triple-slot.md#extending-the-two-distinguished-quadratics) on all 38 sorted weights has joint rank 6714 including 979 incoming coordinates. On $K_2$ this gives
$$
 F(X,Y;W,Z)=U(X;[Y,W],Z)-U(Y;[X,W],Z)
$$
when $W$ is quadratic. For $Z$ also quadratic the expression is skew in $W,Z$. The [overlap test](unrestricted-overlap.cpp) imposes this condition on all $K_2$ cycles. The solutions include
$$
                 U(X;A,Z)=M([X,Z],A)+T([A,X],Z)
$$
with $A$ cubic, $M$ a symmetric cubic pairing and $T$ on a quartic and a quadratic. The second term vanishes in $F$ on $K_2$ by Jacobi. The first gives the restriction of the alternating product
$$
      M([X,Y],[W,Z])-M([X,W],[Y,Z])+M([X,Z],[Y,W]).              \tag{4}
$$
There are 1390 independent incoming coordinates, and the joint rank is 28384 on all 28384 variables over 50 sorted weights. Hence these solutions suffice.

Use (4) on four quadratic placements, and on exactly three use the alternating completion by $U(W;[X,Y],Z)$ as in the [three-slot proof](triple-slot.md#extending-the-two-distinguished-quadratics). Both vanish on $K_3$. These choices extend $F$ to an alternating relative primitive, with just two, three or four quadratics. Subtract its boundary. Even when the two ordinary arguments bracket, the term on three distinguished quadratics vanishes on $K_3$. The new triple restriction factors through the alternating bracket.

## Cubic placements

The [cubic-placement proof](triple-slot.md#cubic-placements) now works with all field weights. At degree five, a fourfold value has only one ordinary vector remaining. Thus two extra cubics in its pairing are excluded by the number of slots. The [exchange tests](triple-exchange.cpp) are as follows.

| Equation | Sorted weights | Coordinates | Independent incoming coordinates |
|---|---:|---:|---:|
| Fourfold value from (4) | 77 | 31226 | 517 |
| Fivefold agreement of (4) | 65 | 31452 | 0 |
| Symmetric triple of cubics | 81 | 21676 | 0 |
| One quadratic and two symmetric cubics | 65 | 31452 | 1879 |
| One quartic and two symmetric cubics | 101 | 118692 | 0 |

The stacked ranks are full. The first three tests give zero fivefold restriction, a symmetric pairing on the fourfold restriction, and zero total symmetrization of that pairing on one further cubic. The skew extension and signed $1/2$ boundary remove the fourfold value while preserving factorization on three. The last two tests give the Jacobi change on one further cubic and its alternation on a second. The resulting cubic-quadratic primitive removes the whole triple restriction. Apply the [last two contractions](unrestricted-last.md) to conclude.

The [two-prime record](unrestricted-triple.log) is obtained with [unrestricted-triple.sh](unrestricted-triple.sh). The original [frame, pole and narrower tests](triple-slot.sh) use the same bases. The additional overlap computation uses all two-bracket cycles, with lifting certified by the grade-two frame calculation. All ranks in the table are lower bounds obtained by exact modular row operations. Where long rows are skipped the retained rows already give the claimed bounds.
