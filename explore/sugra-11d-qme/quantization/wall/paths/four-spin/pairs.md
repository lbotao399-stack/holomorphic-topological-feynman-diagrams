# Two quadratic vectors with arbitrary current jets

At determinant nine, effective gauge degree sixteen and two quadratic divergence-free vector arguments, the [higher quotient and the additional first-row generators](quadratic.md) contribute nothing on the leading joining and insertion page. This holds for all ordered Dirac spinors. It includes the entire alternating square of the quadratic vector arguments, hence in particular their commuting pairs.

Let $E$ denote the five-dimensional first-derivative space. Multiplying a quadratic vector by one determinant gives the traceless part of
$$
             \operatorname{Sym}^2 E\otimes E^*\otimes\det E.
$$
Remove the trace $E\otimes\det E$. The dimension is $15\cdot5-5=70$. For its character $\chi$, take $(\chi(x)^2-\chi(x^2))/2$ and alternate the shifted weights with shift $(4,3,2,1,0)$. The [calculation](pairs.py) gives six types, each of multiplicity one. The complement $\rho$ in width eleven is the required passive spatial type.
$$
\begin{array}{c|c}
 \text{vector type}&\rho\\ \hline
 (3,3,2,2,2)&(9,9,9,8,8)\\
 (4,3,2,2,1)&(10,9,9,8,7)\\
 (4,4,2,1,1)&(10,10,9,7,7)\\
 (5,2,2,2,1)&(10,9,9,9,6)\\
 (5,3,2,2,0)&(11,9,9,8,6)\\
 (6,2,2,1,1)&(10,10,9,9,5)
\end{array}
$$
In particular $\rho_3=9$, $\rho_4\ge7$, $\rho_5\ge5$. We keep the cubic bracket type in the fourth row as well.

## Row comparisons

For the [extra first-row calculation](extras.md) use raw count $Q\le18$. With the same singleton counts $x,y,z$ and longer-path count $M$ one has $z+M\le5-q_c$, where $q_c$ counts current degree. At $q_c\ge4$ the first weight would be at most $2x+y+2M\le17$. For $q_c=0,2$ use the two-line comparison on each fixed first row $f\ge18$. Even on the lowering chain, $p\le15$ gives $f-p\ge3$, enough for the higher-arrow test. After the local contraction the open width is at most $2+M\le7-q_c$. For $q_c=0$ the two momentum strips require width nine. For $q_c=2$ the current adds a potential box and one strip, requiring width at least seven while at most six is available.

Family $C$ is empty by the [two-head count](double.md). For $A$ the [one-row correction](currents.md#the-one-row-correction-in-family-a) one degree earlier has $17-q_c+k$ open letters. Thus $n+M\le4-q_c-j$ and $b\ge4+q_c+2j$. At $q_c=4$ all letters would have to fit in the two singleton columns of combined capacity ten. For $q_c=0,2$ the two remaining momentum strips after local contraction require the same widths just tested, with even smaller available widths. This proves the extended middle-weight comparison.

## The six tests

For $A$ the true excess $b-q_c$ gives $q_c\le8$. Use [the pure-axis bounds](quadratic.md#finite-bounds) with $q'=16$ and the six passive targets above. For all current types other than one two-form the [tests](pairs.log) are empty, including the case without currents. With one two-form use the same binary projective line as in [the one-vector calculation](quadratic.md#finite-bounds). At $q=16$ even one free momentum gives no profile, and at $q=17$ the generic test with no free momentum gives none. The $-17$ cohomology sheaf is supported at finitely many points, so hypercohomology at $-16$ vanishes.

The possible incoming differential to the sections row starts at $q=18$, $b=-a<0$. In first-head homology degree $u$ the excess is $u-j-a$. Together with $u(19+t+u)\le18+2a+t$ this forces $u=a=1,j=0$. As in [the scalar calculation](currents.md#two-two-forms) the ordinary shape is then $(19+t,19+t)$ with only singletons, exceeding the two-head capacity fifteen.

In $B$ the excess $-b-q_c$ forces $b=q_c=0$. Use the [balanced test](vector.md#the-remaining-labels) with $\beta=-1,q'=17$ and the three momentum strips. In three of the six types it leaves only
$$
 j=0,\quad k_2=k_3=1,\quad n=2,\quad y=5,\quad V=2,\quad
 \alpha=(4,4,2,2,2),\quad\gamma=(0,0).
$$
There are no longer marks. The [commuting-square differential](derivative.md#the-two-derivative-test) is injective, since the complement of $\alpha$ in width eleven begins with two equal rows. In the other three types even this profile is absent. No permutation test on spinors is needed.

Run
~~~sh
python3 -IB pairs.py | cmp - pairs.log
~~~
