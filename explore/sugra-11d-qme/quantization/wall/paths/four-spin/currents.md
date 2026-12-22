# Arbitrary jets of closed currents in the higher scalar terms

For four ordered spinors, no vector arguments, determinant nine and effective gauge degree eighteen, take the [linear joining and momentum insertion page](tail.md#the-three-families). In each [separated current layer](plane.md#separating-the-active-factors) the quotient by resolution degrees zero and one vanishes, **for every jet order on the currents**. The argument is before imposing any nonlinear transport equations. It leaves the first two resolution degrees and the passage to the full obstruction equation separate.

Let $s,r$ count the two-form $D$ and four-form $C_4$ factors, of combined gauge degree $q_c=2s+4r$. At $q_c=0$ use [the scalar calculation](derivative.md#the-constant-current-test) and [the two-tail calculation](double.md). For $q_c>0$, $C$ is absent by the two-head bound there. On $A$ the true excess before the chain resolution is $2+b-q_c$, with $0\le b\le8$, so $q_c\le10$. On $B$ it is $2-b-q_c$, leaving just $q_c=2,b=0$.

Write $E$ here for the marked excess including $q_c$, as in [the balanced weight calculation](vector.md#the-remaining-labels). A closed $p$-form with $d$ further derivatives has spatial type $(d+1,1^{p-1})$. It occurs in an exterior column of height $p-1$ times a horizontal strip of size $d+1$, by the homogeneous de Rham sequence or Pieri. We may thus bound all current orders by keeping one potential column and one strip per factor. All statements also hold after the actual permutation projections.

## The one-row correction in family A

Use the [first-head quotient and the odd cochains](tail.md#resolving-the-coefficients), temporarily including the entire middle weight and all $b\ge0$. For the extra quotient we need degree seventeen. Filter by tail count $t$ to discard the cap. At fixed $t$ take odd cohomology before momentum insertion. On the one-row correction the odd cochain degree is $j=t$, all odd ends are absent and the endpoint shape is
$$
                      (18+j,18-2b+j).
$$
For the two middle labels spanning $R$ the remaining factor is
$$
 \frac{\operatorname{Sym}^{18-2b+j}R\otimes\operatorname{Sym}^j R^*}
 {\text{multiples of the pairing}}
 =
 \operatorname{Sym}^{18-2b+2j}R\otimes\det(R)^{-j}.
$$
Indeed use the determinant to identify the dual plane, then multiply the two binary polynomials. The kernel is the determinant of the two arguments times the preceding bidegree. Evaluating all middle ends at one common direction therefore implements the projection. In particular adjoining a pure middle singleton in axis $i$ multiplies the polynomial in that direction $w$ by the corresponding quadratic $G_i(w)$. These are the three orthogonal axes in the middle plane, just as $F_i$ are the [three axes in the other binary plane](tail.md#three-independent-momentum-directions).

This leaves two ordinary endpoint labels, $1$ and the common middle label. Resolve their highest quotient by the single lowering chain of count $k=0,1$. It has no positive homology since $18+j\ge18-2b+j$. The lowering commutes with adjoining the middle pair. At fixed $k$ there are $18+j+k$ first ends and $19-q_c+k$ open letters. Let $x,y,n$ count singletons with two, one and zero first ends respectively, and $M$ count longer paths. Each path of length $L\ge2$ supplies at most $L-1$ first ends. Hence
$$
 n+M\le x+1-q_c-j\le6-q_c-j,\qquad
 18+j+k\le15+(1-q_c+b-j+k).
$$
The second inequality uses $x,y\le5$ and the total excess in parentheses. At $q_c=6$ one would have $n=M=j=0$ and at least thirteen letters in $x,y$, impossible. Thus $q_c=2,4$ and $b\ge2+q_c+2j$.

Compute insertion first at this fixed chain count. For the remaining pure exterior column $X$ it acts by
$$
        \sum_{\substack{1\le i\le3\\\text{axes}}} G_i(w) F_i(\partial_z)\,X\cdot\partial_{p_i},
$$
with $z$ the binary variable of degree $2b$ and the sum over axes. Fix all other columns and $n+b$. On the product of the two projective lines use the bundles
$$
                    \mathcal O(-2b-2,18-2b+2j)
$$
and multiplication by $F_iG_i$, extending to integral $b$ wherever the other factors occur. The second bundle degree is $2n$ plus the other middle ends, $k$ and $j$, so remains nonnegative. By Serre duality the $H^1$ row is precisely the insertion complex, using divided powers in $z$. There is no $H^2$, and $H^0$ requires $b<0$. Thus the $H^1$ row at the required $b$ has neither an incoming nor an outgoing higher differential, since the only possible outgoing one lowers $b$ by two.

At each point at most one $F_i$ and at most one $G_i$ can vanish. Locally one momentum can therefore be paired with $X$ by an invertible change of directions. The Koszul homotopy leaves no $X$ and at most two momentum strips. Together with the currents there are at most four horizontal strips. Interlacing requires first row nine before them, whereas the two other singleton columns, longer paths and potential columns contribute at most
$$
                    2+M+s+r\le7 .
$$
This bound holds throughout the fixed summand, since insertion changes none of those factors. The determinant-nine sheaf cohomology is zero, proving the comparison in degree seventeen.

## Width bounds for A

Separate all three pure columns, then use the balanced $GL(R)$ weight on the other labels as in [the vector calculation](vector.md#separating-the-three-singleton-columns). Keep the counts $n,y,V,M,j,k_2,k_3$ and the five spatial rows $\alpha_0,\ldots,\alpha_4$ of that calculation. Here $M$ excludes the unmarked doubletons. Use $h=3$ pairs of pure columns and momenta for $b=0,1$, and $h=1$ for $b\ge2$ by the two-quadratic Koszul calculation. With $T=5-h-s-r>0$ the first $T$ rows must be full before all momentum and current strips. Necessary tests are
$$
\begin{aligned}
 9T &\le \sum_{\substack{0\le i<T\\\text{spatial rows}}}\alpha_i+\min(n,hT)+\min(y,T)+V
       +\min(MT,M+E-q_c)+s+r\min(3,T),\\
 9 &\le \alpha_{T-1}+M+\min(n,h)+[y>0]+V+s+r .
\end{aligned}
$$
The sum runs over the required spatial rows. Each longer path supplies a column of length two through five, so $M\le E-q_c\le4M$. We also use $W+Z\ge2M-E+q_c$ for the tail and third-label counts as in [the finite tests](derivative.md#balanced-weights).

The [enumeration](currents.py) with $0\le b\le22$ eliminates every positive current type except one or two copies of $D$. For one copy it gives three profiles at $b=0$, eighteen at $b=1$, all with $j=0$, and none at higher spin. The case of two copies is taken directly on the projective line below.

### One two-form

At $b=0$ the three [profiles](currents.log) have different pairs $(k_2,k_3)$, colour weight $\gamma=(0,0)$, no omissions or longer marks, and $V=1,2$. The spatial type is $(3,3,2,2,2)$ or $(4,4,2,2,2)$. Its complement begins with three equal rows. In the highest spectator coefficient the $V$ commuting $3,\tau$ entries therefore have no component in direction one, by horizontal interlacing. As in [the two-derivative case](derivative.md#the-two-derivative-test), the first marked differential exchanges equal fifth and sixth paired lengths and wedges direction one. Its two colour terms form a singlet, retained for either $k_2$. In the doubletons of spatial directions $1,i$ it detects all partial derivatives of the commuting polynomial for $i>1$. They cannot vanish together. The distinct chain counts prevent cancellation.

At $b=1$ every profile satisfies
$$
            n\le3,\qquad
            \alpha_0+[y>0]+M+V+1=9-n .
$$
Before adjoining the potential box the first row has width at most $8-n$. After it, the first two rows have widths at most $9-n,8-n$. Now add the current's horizontal strip. By interlacing the second and third rows have widths at most $9-n,8-n$. The complementary type $\kappa$ of the three pure columns and momenta thus has $\kappa_4\ge n$ and $\kappa_3\ge n+1$ in one-based rows. In products of flag minors there are only three even momentum columns. Consequently $\kappa_4+\kappa_5\le n$, forcing $\kappa_4=n$, $\kappa_5=0$. Each height-four minor uses one odd column and all three momenta. At least one height-three minor is a determinant of the momenta alone.

In the dual insertion differential replace $p_i$ in this last determinant by $X_i$. Differentiation of that entry restores the product times $F_i$ up to the ordering sign. Every differentiation on a height-four minor creates a repeated momentum. The three $F_i$ span binary degree two, giving a primitive for the entire possible coefficient. This calculation takes place in the separated pure-column complex, so passing to cohomology on the other labels does not affect it.

### Two two-forms

Dualize the extended complex of family $A$, putting degree $q$ in cochain position $-q$. Replace the binary factor by $\mathcal O(2b)$ on the projective line and allow all integral $b$. The dual insertion uses the multipliers $F_i$, all other maps preserve $b$. The same rules define the extension because adjoining middle pairs and the chain and cap operations are independent of $b$. The complexes are bounded at fixed spatial size. The total number of ends is bounded by twice the open letter count, bounding the first weight and hence the tail and chain counts. The remaining middle size then bounds $b$.

At each projective point filter by $n+b$ and take the separated pure insertion. At least two coefficients are nonzero, so the Koszul homotopy leaves at most one pair of a pure column and a momentum. Use $h=1$ at every $b$. For $q=18,19$ the same balanced tests use $q'=q$ and
$$
                  14-q\le b\le q+4
$$
by $0\le j\le q-14+b$ and $18-2b+j\ge0$. At $q_c=4$ the negative doubleton difference is impossible since it would require $E+q_c\le2(q-16-j)$. The [two enumerations](currents.log) are empty. Exactness of the complex of fibers at each point in positions $-18,-19$ implies local exactness there by splitting invertible minors. Hence hypercohomology in degree $-18$ vanishes.

Taking sections first, $H^0$ is the actual dual extended chain complex with $b\ge0$. The only possible higher arrow to its position $-18$ comes from $H^1$ at $q=20$, $b=-a$ for $a\ge1$. Filter this latter row by binary degree and then by tail count, taking the first-head chain homology before odd cochains. At first-head homology degree $u$, excess is
$$
                   20-16-q_c-a+u-j=u-j-a\ge0 .
$$
Thus $u\ge a+j\ge1$. Before evaluating the odd label, the [parabolic homology formula](cap.md#a-mixed-calculation-of-the-highest-coefficients) requires
$$
 \lambda_{u+1}=18+t+u,\qquad
 (\lambda_1+1,\ldots,\lambda_u+1,\lambda_{u+2},\ldots)
      \text{ of size }18+2a+t .
$$
This gives $u(19+t+u)\le18+2a+t$, impossible for $u\ge2$ since $a\le u$. At $u=a=1,j=0$ it forces $\lambda=(19+t,19+t)$ and excess zero. In two ordinary endpoint labels the $19+t$ singletons would be exterior entries from just three columns of capacity five. Hence this ordinary Schur multiplicity is already zero before evaluating the odd label. No higher arrow remains, proving the two-form pair case.

## Family B

Only one $D$ is allowed, of arbitrary order. Use joining alone at $b=0$. Before the three momentum strips and the current strip the potential box adds one to the possible first row. The open part must therefore have first row at least eight. Use the [seven-dimensional skew block](tail.md#the-seven-dimensional-skew-block) with the following cost. For length $m$ take $m-n_U$ with $n_U$ the number of ends among $1,2$, except that $X_{11},X_{12}$ have cost zero and $X_{22},X_{33}$ cost one. Keep the $1\to3$ chain as the mark of length zero with ends $\tau,3$ and cost zero. There is no momentum insertion on this page.

All preserving operations are the indicated marked equations including this length-zero mark. Indeed $1\to3$ preserves cost on $X_{11},X_{12}$, producing $X_{13},X_{23}$, and raises it on $X_{13}$, producing $X_{33}$. On every other path where it acts the cost rises by one. The two active replacements have the same double and single multiplicities as the $1\to\tau$ chain. In omission coordinates the resulting alternating colour combination is exactly the marked one-box rule up to a common scaling of the length-zero factor.

In [the rank test](tail.py) use $A_0=18-v+j_2$, $C_0=2+v+j_3$, $0\le v\le8$, with $j=j_2+j_3$. The initial excess after the external two-form is $-j$ before adding the even chain counts and subtracting the longer marks. Thus $j\le2$ for nonnegative doubleton difference. For negative difference $E+q_c\le2(3-j)$ gives $j\le1$. The width-eight branch tests all spectator multiplicities allowed by Pieri, including the full first marked map and its square. At both primes the only nonempty tests are
$$
\begin{array}{c|c|r|r|r}
 j&A_0&\text{blocks}&\text{inputs}&\text{rank}\\ \hline
 0&10&11&12&12\\
 0&11&3&3&3
\end{array}
$$
A nonzero full minor over either field proves injectivity in characteristic zero. This finishes the higher resolution quotient.

Run
~~~sh
python3 -IB currents.py | cmp - currents.log
python3 -IB currents.py 1013 | cmp - currents.log
~~~
