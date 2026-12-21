# The complete cubic soft coefficient at four loops

On the [soft family](soft_core.md) with $F(x)=x$, summing all 34 three-input classes with their automorphism divisors gives
$$
 \begin{aligned}
 {}[\tau^3]\mathcal O_4(x)&=A\pi^2+B\pi^4<0,\\
 A&=-\frac{36817341489839410048819253887}
 {21899718577951211764397030400000000},\\
 B&=\frac{797704860384712945817527}
 {4683046961491107599351808000000}.
 \end{aligned}
$$
Use $K_6=(384/\pi)^2\mathcal O_4(x)$ and $u_6=[V^2]c_6$. The [projected master equation](projections.md#the-remaining-two-coordinates) gives
$$
 \begin{aligned}
 156u_6+384^2(A+B\pi^2)&=\frac{1875129833153}{10551270898887468750},\\
 u_6&=\frac{1875129833153}{1645998260226445125000}
 -\frac{12288}{13}(A+B\pi^2)>0.
 \end{aligned}
$$
Substitute $u_6$ in [the first equation of (4)](projections.md#eliminating-the-unknown-action-coefficients). In the ordered basis $\Delta(P^4,P^2Q,PH,Q^2)$ the coordinate column of $K_6$ is
$$
 \frac{1}{4420023300188496000000}
 \begin{pmatrix}
 0\\ -10800356836760\\ -2515093388656\\ 15549369819295
 \end{pmatrix}
 +\frac{32}{9}(A+B\pi^2)
 \begin{pmatrix}
 256\\ -24\\ -56\\ 15
 \end{pmatrix}.
$$
The [receipt](soft_distinct.log) gives the two rational coordinates multiplying $1,\pi^2$ for $u_6$ and for each entry of this column. For the signs, use $16\arctan(1/5)-4\arctan(1/239)=\pi$. Taking 24 and 9 terms of the alternating series gives the lower bound, 25 and 10 the upper bound.

The [previous 25 classes](soft_common.md) account for 109 of 200 choices of graph and soft slot. The six previous receipts cover disjoint sets of $12,32,30,12,22,1$ choices, in their original order. For the remaining 91, order the core edges as in [graphs 32 and 42](../../../../../deepen/o3/higher_orders/four-loop-graphs.json). The three hard marks lie on distinct edges $e,f,h$, numbered from zero. The graph sign $P$ below uses [the incoming flags](soft_sites.md#the-graph-with-three-inputs). The group acts on the graph before inserting the soft vertex, including permutations of the three marks.

| Class | Core | $(e,f,h)$ | $P$ | Automorphisms | Vertex orbits | Slots |
|---:|:---|:---:|---:|---:|---:|---:|
|10|prism|$(0,1,3)$|$1$|2|5|7|
|12|prism|$(0,1,4)$|$1$|2|5|9|
|13|prism|$(0,1,8)$|$1$|1|9|14|
|15|prism|$(0,5,8)$|$1$|4|4|6|
|19|prism|$(1,2,3)$|$1$|1|9|17|
|21|prism|$(1,2,8)$|$1$|2|6|9|
|28|$K_{3,3}$|$(0,1,3)$|$-1$|2|5|13|
|31|$K_{3,3}$|$(0,1,6)$|$-1$|2|7|13|
|32|$K_{3,3}$|$(0,5,8)$|$-1$|12|2|3|

## The two orders of insertion

Write $T_i$ for a core length and $X_i$ for the distance from its mark to its head, zero when unmarked. At zero soft momentum let
$$
 P_e=(1,0),\quad P_f=(0,1),\quad P_h=(-1,-1)
$$
and set $P_i=0$ elsewhere. Use the [projected path](soft_double.md#currents) $V^{ij}$ from the head of $i$ to that of $j$, cycle determinant $U$ and scaled inverse $W$. Insert $\tau Q$ at distance $Y$ from the head of edge $g$, varying $P_e$ by $-\tau Q$. The three cyclic hard orders give $Q=(-2,-1),(1,-1),(1,2)$. From the path currents and the mean offsets on each edge, the starting current $y_i$ satisfies
$$
 \begin{aligned}
 A_i&=V_i^{eh}-W_{ie}X_e+W_{ih}X_h,\\
 B_i&=V_i^{fh}-W_{if}X_f+W_{ih}X_h,\\
 R_i(Y)&=V_i^{ge}+W_{ie}X_e-W_{ig}Y,\\
 U y_i&=(A_i,B_i)+\tau R_i(Y)Q .
 \end{aligned}
$$

Write $[x,y]$ for the planar determinant of the two columns and $\mathbf1$ for a condition indicator. Put $Z_v=U z_v$ for the incoming area multiplied by $U$ at a nonsoft vertex, with $\dot Z_v$ its derivative at $\tau=0$. At a core vertex use the first two scaled incoming currents, taking their bracket divided by $U$. For a tail negate $U y_i$. For a head add $UP_i+\tau U(\mathbf1_{i=g}-\mathbf1_{i=e})Q$ to $U y_i$.

At a mark on $i$ the incoming area times $U$ and its derivative are
$$
 \begin{aligned}
 Z_v&=[P_i,(A_i,B_i)],\\
 \dot Z_v&=[P_i,Q]\big(R_i(Y)+U\mathbf1_{i=g,\ Y>X_i}\big)
        -\mathbf1_{i=e}[Q,(A_i,B_i)] .
 \end{aligned}
$$
Writing $S=[Q,(A_g,B_g)]$, the corresponding soft area times $U$ is
$$
 \tau\big(S+U[Q,P_g]\mathbf1_{Y<X_g}\big).
$$
The jumps occur on complementary intervals.

## The determinant and its derivative

For the [bare density](soft_core.md#the-remaining-polynomial) $D$ in the original thirteen lengths, take the coefficients of $\tau$ and $\tau^2$ in $4U^{11/2}D$. Denote them by $b_g$ and $d_g(Y)$ at fixed $Q$. Use the [cycle matrix](soft_pairs.md#polarizing-the-bare-polynomial) $C$ with columns $c_i$ and the [eight-column determinant](soft_common.md#the-additional-factor-in-the-bare-numerator) with pivot $e$. For each increasing Pfaffian tuple $I=(i_1,i_2,i_3,i_4)$ excluding $e$ write $H$ for its increasing complement outside $e$. The weight is
$$
 \frac{\operatorname{sgn}(e,I,H)\det C_I}{T_e U^3}
 (W_{i_1i_2}W_{i_3i_4}+W_{i_1i_3}W_{i_2i_4}+W_{i_1i_4}W_{i_2i_3}).
$$
Use the cycle columns in the order $(e,f,h,g,H)$, each with two blocks consisting of that column times the respective planar coordinates. After removing the explicit soft factor $\tau$, the planar vectors are
$$
 P_e-\tau Q,\quad P_f,\quad P_h,\quad Q,\quad (U y_i)_{i\in H}.
$$
Apply the four [splits](soft_sites.md#derivation) in mark order, keeping the first segment in place and appending the second. The cycle orientation reverses four times. On an edge with both marks the three segment lengths in this bookkeeping order are
$$
 \begin{cases}
 (T_g-X_g,X_g-Y,Y),&Y<X_g,\\
 (T_g-Y,X_g,Y-X_g),&Y>X_g.
 \end{cases}
$$
Both Jacobians in $(T_g,X_g,Y)$ have determinant one. Differentiating in either position takes the difference between the currents just after and just before that mark. Differentiating in $T_g$ at fixed positions reads the starting current. Moving the four vertical columns before the four horizontal ones has positive sign. Their four factors of $U$ reduce the bare denominator $T_eU^7$ to $T_eU^3$. Thus the constant and linear coefficients of the weighted determinant give $b_g$ and $d_g(Y)$ in both regions.

The coefficient $b_g$ depends on $g$ only through $c_g$, linearly. The cycle equation implies
$$
 \sum_{\substack{g\\\mathrm{core\ edges}}}c_g
 \big(T_g[Q,(A_g,B_g)]+U X_g[Q,P_g]\big)=0 .
$$
Thus the quadratic soft coefficient vanishes for each $Q$ after summing all placements. Writing $Q=(q,r)$, the [centering correction](soft_pairs.md#centering-and-the-two-orders-of-a-pair) multiplies that coefficient by $4(2q-r)$ and drops out. The same identity removes the compensating hard variation common to all placements from each separate vertex derivative. Consequently the summed vertex terms are permuted by graph automorphisms. The odd hard orders negate the three velocities and the assignment sign. Since the coefficient is cubic in the velocity, they double the cyclic sum.

For any affine function $L(Y)$, including the factor two from the hard orders gives
$$
 \begin{aligned}
 \mathcal I_g(L)
 &=2\int_0^{T_g}\big(S+U[Q,P_g]\mathbf1_{Y<X_g}\big)L(Y)\,dY\\
 &=T_g S\big(L(0)+L(T_g)\big)\\
 &\quad+U[Q,P_g]\left(2X_g L(0)+X_g^2\frac{L(T_g)-L(0)}{T_g}\right).
 \end{aligned}
$$
Use this for $d_g$ and for the affine part of each $\dot Z_v$. At the hard mark on $g$ the omitted step adds
$$
 -2(T_g-X_g)S U[Q,P_g]
$$
to $\mathcal I_g(\dot Z_v)$. This follows by integration over $X_g<Y<T_g$.

Strip the Jacobian $T_eT_fT_h$ of the three hard fractions. With each undifferentiated $Z_v$ taken at zero, the polynomial to average over the unit cube is
$$
 \sum_{\substack{Q,\ g\\\mathrm{cyclic\ orders,\ core\ edges}}}
 \left(\mathcal I_g(d_g)\prod_v Z_v+
 b_g\sum_{\substack{v\\\mathrm{nonsoft\ vertices}}}
       \mathcal I_g(\dot Z_v)\prod_{w\ne v}Z_w\right).
$$
Multiply by $-P/(4|\operatorname{Aut}\Gamma|)$ for the three-input graph $\Gamma$. Moving the soft label to last gives the minus sign, the Pfaffian gives $1/4$, and the factor two of the odd orders is already in $\mathcal I_g$.

## Polynomial and convergence checks

Each of $b_g,d_g(0),d_g(T_g)$ is homogeneous of degree nine with degree at most two in each block $(T_i,X_i)$ by the [bare pole and degree argument](../../../../../deepen/o3/higher_orders/four_loop_reduction/). Restore one unmarked exponent by homogeneity. Use the nodes $T_i=1,2,3$, and $X_i=0,\ldots,T_i-1$ if marked. This gives $3^5 6^3=52\,488$ nodes. A quadratic vanishing at the three points on $T_i=3$ has this line as a factor. The two points at $T_i=2$ then force a second linear factor, and the last point forces zero. The [integer interpolation](soft_distinct.cpp) checks all divisions exactly.

After substituting hard fractions, let $k_i$ be the powers of the lengths in a bare monomial. Including all four mark Jacobians, its powers are
$$
 \alpha_i=k_i+1+\mathbf1_{i\in\{e,f,h\}}+\mathbf1_{i=g},
 \qquad\sum_{\substack{i\\\mathrm{core\ edges}}}\alpha_i=22.
$$
For every nonempty proper edge set $J$ of cycle rank $r(J)$ the [replay](soft_distinct.py) verifies
$$
 2\sum_{\substack{i\in J\\\mathrm{edges}}}\alpha_i>11r(J)
$$
on all 83,922 distinct powers counted separately by class and soft edge. It suffices to test sets of positive rank without bridges, since removing a bridge decreases the sum at fixed rank. Every scaled area monomial is a [spanning-tree complement](soft_core.md#the-remaining-polynomial). It supplies at least $r(J)$ additional powers on $J$. This applies to the derivative as well, since it extracts a coefficient in the sources. The ten area factors give total power $62$ and the strict inequalities at pole $31/2$, before any cancellations between vertices.

## The three hard fractions

For each orbit of vertices take one differentiated representative with weight the orbit size. Group the representatives by triples, padding the last group with undifferentiated vertices. Put the product of the other six areas on the left and the weighted derivative terms on the right. Include the determinant derivative only in the first group.

For one fraction $x$ use the shifted Legendre polynomial of degree $\ell$. By integration by parts its moment against $x^j$ is
$$
 \int_0^1 x^j\frac{1}{\ell!}\frac{d^\ell}{dx^\ell}
 \left(x^\ell(x-1)^\ell\right)\,dx
 =\begin{cases}
 \displaystyle\frac{(j!)^2}{(j-\ell)!(j+\ell+1)!},&j\ge\ell,\\
 0,&j<\ell .
 \end{cases}
$$
Its squared norm is $1/(2\ell+1)$ by the same formula and the leading coefficient $\binom{2\ell}{\ell}$. Take these moments in each of the three fractions on both sides. Multiply matching triples and weight by the three factors $2\ell+1$.

The [native product](soft_distinct.cpp) clears a common denominator for each group. It bounds each coefficient of a product of integer arrays by the smaller of the two products of the absolute sum on one side and maximum absolute value on the other. The sum of these bounds with the integer moment weights is checked below $2^{127}$. For a marked power $k_i$ the original fractional power is at most $k_i$, so its integrated denominator divides $\operatorname{lcm}(1,\ldots,k_i+1)$. The three such least common multiples have product $d$. If $D$ now denotes the common moment denominator, every cleared coefficient is divisible by $D/\gcd(D,d)$. If the absolute bound divided by the odd part of this divisor is below $2^{63}$, unsigned arithmetic modulo $2^{64}$ recovers the exact quotient by the odd part. Otherwise the product uses signed 128-bit arithmetic.

At two fixed length tuples per group the full product agrees with expanding only the three position variables and integrating their monomials directly. The [angular integral](angular.md) restores the omitted length power by homogeneity. The soft length factor is already present in $\mathcal I_g$, leaving only $T_e T_f T_h$ to restore.

## Replay

The receipt combines twenty separately evaluated groups. Use Python with python-flint, SymPy, NetworkX, and a C++20 compiler with GMP and its C++ interface. The first command checks all 324 bare and area evaluations in thirteen lengths, 27 quadratic polynomial identities, 648 hard assignments, all vertex symmetries and the convergence inequalities. The second sums the raw entries of the [receipt](soft_distinct.log), recalculates the subtotal of the previous 25 classes from their six receipts and recomputes the two-loop projections at all six frames. The last regenerates the entire expansion, including the angular integrals. A single group can be run with `--case 10a`.

~~~sh
python3 -IB soft_distinct.py
python3 -IB soft_distinct.py --sums soft_distinct.log
python3 -IB soft_distinct.py --full | cmp - soft_distinct.log
~~~
