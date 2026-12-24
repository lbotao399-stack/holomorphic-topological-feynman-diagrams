# The two middle-weight bounds on the second line

Use the [combined one-tail calculation](ten-cross.md) at $q=20-h$ for $h$ positive vector arguments. We compare the two-row range $0\le w_2\le w_1\le17$ with the full rational radical calculation. The two corrections occur in different effective degrees.

## The full complex

Use a head $1$, an odd tail $\tau$ and the two middle labels $2,3$ spanning $R$. Write $K$ for the replacements $1\to R$ and $P$ for $\tau\to R$. As in the [simultaneous calculation](ten-double.md#resolving-both-radical-labels), take the replacement cochains with character $\det K\otimes\det P^*$ and subtract two from their degree. Take the chains of $1\to\tau$, including its action on the cochains. The diagonal character is sixteen on identifying the odd line with the dual of the head. The twist has character minus four.

Select radical degree $2m$ and use $\mathcal O(2m-18)$ with the singleton multiplication on the binary line. Set $k=k_2+k_3$ for the two even chain counts and $j=j_1+j_2$ for the two odd cochain counts in the order of labels $2,3$. Let $r$ count the $1\to\tau$ chains. The physical counts and effective degree $Q$ at section degree $c$ are
$$
 \begin{aligned}
  \#1&=18+t+k+r,\qquad \#\tau=t-j-r,\qquad \#R=2m+2+j-k,\\
  Q&=7+m+e+q_c+j-k-r+c .
 \end{aligned}
$$
Here $e$ counts excess path length and $q_c$ is the current degree. Equivalently this is the [first chains and odd cochains](tail.md#resolving-the-coefficients) with the determinant shift on $R$. Indeed the bracket of $P$ with $1\to\tau$ sends one such chain to a $K$ chain and raises $j$ by one in both descriptions.

In the indicated two-row range the ordinary parabolic formula moves positions $i+1,d+2$ into the two radical positions, $0\le i\le d$. One needs $\nu_1\ge20,\ \nu_2\le1$ in the remaining untwisted type. At $i=0$ its first row is at most $w_1+1$, and at $i>1$ or $d>1$ its second row exceeds one. Thus $i=d=1$ and the mixed highest summand has
$$
                \nu=(20+t,1^t),\qquad
                \lambda=(18+t,1+w_1,1+w_2,1^t).
$$
The lowering homology is the highest summand in degree zero since the anticommutator with the raising is the positive scalar $|\nu|$. The harmonic cochain on the two first-head labels with the dual radical determinant identifies multiplication with appending middle labels, by the same maximal-count test as for two heads. This computes the required families.

The cap preserves both weights, and multiplication can only increase them. First quotient by $w_1\ge18$, then take the subcomplex with $w_2\ge0$. To bound the cohomology in degree $q$ by the full calculation it suffices to exclude the following two terms by the long exact sequences.

## The lower correction at $q-1$

For $w_2<0,\ w_1\le17$ one has $m\le8$, so only section degree one occurs. Put $b=8-m$. Take the [one-row correction](ten-extra.md) with the first-head quotient followed by the odd cohomology. The true two-row types have nonnegative second radical weight. On the extra row the endpoint shape is $(18+j,18-2b+j)$ and the radical weights after removing the determinant are
$$
                    (w_1,w_2)=(17-2b+j,-1-j).
$$
The first-end bound there gives $b\ge h+q_c+2j$, and every surviving position has $b\ge2$. Consequently $w_1+2\le17$ at the outgoing singleton test. An incoming step can only have smaller first weight. Thus the upper cutoff does not change the comparison. This uses the current transport in the two- and three-current cases of that calculation.

## The upper correction at $Q=q+1$

Write $w_1=18+f$ with $f\ge0$ and filter by this weight. At fixed $w_1$ the spin $a=w_1-m$ of the middle plane decreases by one under insertion. Resolve the highest quotient by the lowering $2\to3$ in chain degree $\delta=0,1$. The preserving insertion appends $X_{33}$ and contracts a binary quadratic on spin $a$, by the [fixed first-row calculation](extras.md#two-arbitrary-two-form-jets). This insertion commutes with the lowering. The physical counts of $2,3$ now are
$$
             19+f+j_1-k_2+\delta,\qquad
             2m-17-f+j_2-k_3-\delta .
$$
The effective degree has an extra $-\delta$. Filter by $j$, then by $\delta$, then by $k_3$, retaining their counts. Separate $X_{33}$ by its count minus $m$ as in the [three-column separation](vector.md#separating-the-three-singleton-columns). The remaining cap and lowering calculation is independent of the pure factor. Use the [seven-dimensional skew block](tail.md#the-seven-dimensional-skew-block), now leaving $X_{22}$ passive with cost one. The columns $X_{13},X_{23}$ form a head doublet of cost zero. At fixed $k_3,\delta$ the respective lowerings are omitted.

Let $n,x,y,V$ count $X_{33},X_{22}$, the two columns $X_{13},X_{23}$ together and the commuting $3,\tau$ column. Let $H$ count omissions among the ten entries of $X_{11},X_{12}$. Mark all longer paths except the ordinary $12$ doubletons. For a mark of length $p$ write $n_U$ for its number of ends in $1,2$ and let $Z$ count all marked ends equal to $3$. Use $E$ for the sum of length minus one on the marks. At section degree $c$ the budget is
$$
 \begin{aligned}
 \beta
 &=H+5-x+n+V+\sum_{\text{longer marks}}(p-n_U)\\
 &=2-h-f-q_c-j-j_1+k_2-c .
 \end{aligned}
$$
Indeed this is fifteen plus the open letter count minus the combined first two head counts. In particular the chain shift $\delta$ cancels from the budget. The ordinary doubleton count minus $r$, the second head weight in the skew block and the number of head slots on marks are respectively
$$
 \begin{aligned}
 d_0 &=14-h-m-c-j+k_2+k_3-E-q_c+\delta,\\
 G &=19+f+j_1-k_2+\delta+H-5-2x-d_0,\qquad
 L=y+\sum_{\text{longer marks}} n_U .
 \end{aligned}
$$
These tests retain the whole cohomology of the nonpure part as a linear subquotient. No rank estimate on its further marked maps is needed.

## The two projective lines

At fixed nonpure data and fixed total degree in $X_{33}$ and the momenta take
$$
                    \mathcal O(2m-18,-2(w_1-m)-2)
$$
and multiplication by the axis products $F_iG_i$. Use the total section degree minus one for $c$. Taking sections on the second line first, its $H^1$ gives exactly the contracting spin. To justify passing to both lines we exclude its outgoing higher differential.

For the $H^1$ row at the tested degree $c=0,1$ according to the first line. Here $\beta\le3$. The paired shuffle has $d_0\ge0$ when $H\le4$, directly from the [paired lengths](tail.md#counts-and-ranks). Thus $m\le17$. Equality requires $h=c=j=E=q_c=0$. A possible outgoing arrow needs $m\ge w_1-1$, so equality then forces $f=0$. It also requires $k_2=k_3=\delta=1$. Now $d_0=0$ and
$$
         y+V+2n=15,\qquad 5-x+H+n+V=3 .
$$
Since $y\le10$, necessarily $n=2,V=1$ or $n=3,V=0$, with $x=5,H=0$. The paired lengths vanish. Before the three momentum strips the width is at most $2+1+2+1+V\le7$, below ten. This excludes the position. More explicitly the remaining degree before taking sections has the form $m+\text{constant}$ on each fixed pure complex. The target one total degree later in second-line $H^0$ needs $m\ge w_1+1$. Thus the source with first-line degree zero needs $m\ge w_1-1$, and a source with first-line degree one would need $m\ge w_1-2$, impossible since it has $m\le8$. There is no higher arrow into the second-line $H^1$ row.

At each point one axis product is invertible. Pair its momentum combination with $X_{33}$, leaving $n=0$ and at most two momentum strips. In this local calculation the cohomology sheaf in the surviving degree is the kernel in the summand with no $X_{33}$. In particular it embeds into the line bundle above tensored with the fixed vector space. Its global sections would use $c=-1$, so $H\le\beta\le4$ and $d_0\ge0$ imply $m\le18\le w_1$. The second bundle degree is negative. There are no such sections.

For the remaining sheaf degrees one and two use $c=0,1$ and $n=0$. The second physical count gives
$$
                   2m=Z+V+y+17+f-j_2+k_3+\delta .
$$
Now $\beta\le3$ bounds $h,f,j$ by three and $q_c$ by two. Use the seven-row shuffle with its [ordinary weight inequalities](tail.md#counts-and-ranks) for $G,L,k_2$. The first paired length is at most $10+h$ since the first selected position is zero. Add exterior columns of lengths $x$ and all marked path lengths, split $y$ between two columns of capacity five, and give $V$ a horizontal strip. The [enumeration](ten-edge.py) checks horizontal interlacing for the remaining two strips against every [passive vector target](../twelve/transport.md#up-to-five-vectors), removing the current potential and strip when present. Both lists are [empty](ten-edge.log). This finishes the upper comparison.

~~~sh
python3 -IB ten-edge.py | cmp - ten-edge.log
~~~
