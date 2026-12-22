# The cone with two through four vector fields

Take the [comparison cone](bundle.md#comparison-in-degree-eighteen) with its usual vector transport. At determinant nine let $h$ count the vector fields and $q=18-h$ be the effective gauge degree. For $2\le h\le4$ the degree-$h$ transport cohomology of the degree-$q$ gauge cohomology of the cone is zero. This holds for **ordered Dirac** coefficients. The argument allows all Taylor orders of the vector fields and all closed-current jets.

## The passive coefficient

Eliminate the fourth spinor momentum. On the gauge complex a homogeneous vector field of order $d$ lowers the spatial degree of the coefficient by $d-1$. The four skew actions commute with transport by the [chain rule on translation differences](../spin-ten/comparison.md#a-lift-on-all-gauge-orders). The colour comparisons and the right-string cancellation are independent of spatial directions. Thus transport on the cone is defined before taking gauge cohomology. Filter the resulting gauge cohomology by spatial degree. On each graded piece nonlinear vector fields act trivially and the linear action remains. Use complete reducibility to take a spatial type $\mu=(\mu_1,\ldots,\mu_5)$ of this passive coefficient.

Work first with the nonlinear fields relative to $\mathfrak{sl}_5$. A divergence-free vector slot of order $d$ lies, after multiplying by one determinant, in
$$
                \operatorname{Sym}^d E\otimes\Lambda^4 E ,
$$
where $E$ is the five-dimensional space of spatial derivatives. To reach the rectangle of width $9+h$, add the $h$ columns and then the $h$ horizontal strips. Horizontal interlacing gives
$$
              \mu_1\le9+h,\qquad \mu_{5-h}\ge9.                 \tag{1}
$$
The absolute calculation has linear cohomology only in degree zero or at least three. In the latter case the remaining nonlinear degree is zero or one. Degree zero needs $\mu=(9^5)$ and degree one needs $\mu=(10,9,9,9,7)$, since [quadratics generate](../README.md#the-three-terms-in-total-degree-twenty-one). Each meets the lower bounds in (2) below for the relevant $h=3,4$. The calculation there excludes them already on the gauge page.

For the relative calculation, [extract the first $5-h$ rows](../spin-ten/transport.md) of $\mu$ as passive symmetric powers by horizontal Pieri. With the $h$ vector momenta there are now five rows. If $\mu_{6-h}\le7$, the effective determinant exponent is $9-\mu_{6-h}\ge2$. The [five-row proof](../spin-ten/transport.md#five-rows) applies. Its qualification at $h=2$ holds by the [two-quadratic test](pairs.md), which removes all such restrictions, including the bracket component.

When $\mu_{6-h}\ge8$ and $\mu_{7-h}\le6$, extract one more row. The effective exponent for six rows is $9-\mu_{7-h}\ge3$. The [six-row proof](../spin-ten/transport.md#six-rows) applies at $h=4$ and at $h=3$ provided the restriction to three quadratics is absent. The numerical ranges in those proofs only use an upper bound of ten on the largest effective weight. Here it is at most nine. The relative calculation uses no linear arguments.

At $h=2$ in this six-row range the double restriction is already zero. The single restriction has just one ordinary vector and four passive momenta. Its ordinary vector order is at least three. The [single restriction equation](../seven-transport/#removing-the-single-contraction) on the two-quadratic bracket kernel therefore applies with this vector as the active fifth row. The other four rows have zero nonlinear action. The leading calculation gives the action on an array of active order at least four, since the spectator weight is at most nine. With no inserted lower indices, the array extends polynomially by the determinant formula on a full frame. Keep the prescribed passive degrees and project to the required summand. The resulting primitive is zero on quadratics, so its boundary removes the single restriction. Generation finishes this case.

To check the triple qualification, form the exterior cube of the [seventy quadratic fields](pairs.md). At weight $a$ of multiplicity $m$, multiply the character by $(1+u x^a)^m$ and take degree three in $u$. Alternating the shifted weights with shift $(4,3,2,1,0)$ gives 24 distinct types and 33 irreducible summands. Complementation in width twelve leaves exactly one type with $\mu_3\ge8$ and $\mu_4\le6$, namely $(12,9,9,6,6)$. We include this type in the gauge tests below.

It remains to exclude, **before transport**, the following lower bounds, with the upper bound in (1). All row inequalities are componentwise.
$$
\begin{array}{c|c|c}
 h&q&\mu\text{ at least}\\ \hline
 2&16&(9,9,9,8,7)\\
 3&15&(9,9,8,7,0)\\
 3&15&(12,9,9,6,6)\\
 4&14&(9,8,7,0,0)
\end{array}                                                       \tag{2}
$$

## The two row comparisons

Write $q_c=2s+4r$ for the combined gauge degree of $s$ two-form and $r$ four-form currents. Allow a potential column and a horizontal strip for each current. In the [excessive first-row calculation](extras.md) the raw gauge count is $Q=q+2$. At fixed first row $f\ge18$, even on the lowering chain the singleton counts $x,y,z$ and longer-path count $M$ satisfy
$$
             z+M\le7-h-q_c,\qquad 18\le2x+y+2M\le15+2M .
$$
Thus only $q_c=0,2$ are possible, and at $h=4$ only zero. Also $p\le17-h-q_c$, so $f-p\ge3$ and the two-line comparison applies. Local contraction leaves two momentum strips. With no currents the available width is at most $2+M\le9-h$, strictly below $\mu_3$ in (2). With one current it is at most $3+M\le8-h$, below $\mu_4$.

On family $A$ the [extra one-row calculation](currents.md#the-one-row-correction-in-family-a) one degree earlier has $19-h-q_c+k$ open letters and $18+j+k$ first ends at lowering count $k$. Thus
$$
          n+M\le6-h-q_c-j,\qquad b\ge2+h+q_c+2j .
$$
Here $n$ is the singleton count in the common middle direction. The same estimate $18\le15+2M$ leaves $q_c=0,2$. The local width bounds after the two-line comparison are smaller by one than the preceding bounds. This justifies the extended middle-weight and binary calculation.

## The higher families

Family $C$ is absent by the [two-head count](double.md). On $B$ the excess is $2-h-b-q_c$. Only $h=2,b=q_c=0$ remains. Use the [balanced tests](vector.md#the-remaining-labels) at $\beta=-1,q'=17$. The first two rows before three momentum strips would have to contain at least $8+7=15$ boxes. The [enumeration](transport.py) excludes this.

On $A$ the true excess is $2-h+b-q_c$, so $q_c\le10-h$. Use the [pure-column bounds](quadratic.md#finite-bounds), allowing every $\alpha_1\le9+h$ in one-based rows. For the last $T$ required rows in that calculation use the last $T$ entries of the lower bound (2). This permits every larger spatial type. The paired lengths need only be tested through thirteen. If both top rows are omitted, the [negative-difference inequalities](tail.md#counts-and-ranks) give the smaller bound directly. Otherwise the first spatial row bounds the largest paired length.

Use the [binary projective comparison](currents.md#two-two-forms) for $q_c=2$ and also for $q_c=0$ at $h=4$. At $q$ the fiber test is empty with one free momentum axis, and at $q+1$ the generic test is empty with none. Thus the cohomology sheaf in position $-q$ vanishes and the one at $-q-1$ has finite support. Hypercohomology in position $-q$ is zero. The possible incoming higher differential to the sections row starts at $q+2$, $b=-a<0$. In first-head homology degree $u$, nonnegative excess gives
$$
                0\le4-h-q_c-a+u-j\le u-j-a .
$$
Together with $u(19+t+u)\le18+2a+t$ this forces $u=a=1,j=0$. Equality requires only singleton paths and ordinary shape $(19+t,19+t)$, impossible in two ordinary labels of combined singleton capacity fifteen.

All other tests in [the receipt](transport.log) are empty except two at $h=3,q_c=0$ in the first three-vector range. Both have $j=b=0$, no omissions or longer marks, $y=5$, a single commuting $3,\tau$ mark, and $\gamma=(0,0)$. They have
$$
 (k_2,k_3,n,\alpha)=
 (1,0,3,(2,2,2,2,2)),\qquad (1,1,2,(3,3,2,2,2)).
$$
Use the [marked differential](derivative.md#the-two-derivative-test) after including the complement of $\mu$ in width twelve with the spectators. For either $\alpha$ its complement begins with equal rows. Thus the single commuting mark has no direction-one component in the highest spectator coefficient. The differential wedges direction one with the nonzero alternating colour combination. The lowest projection retains the singlet. Different $k_3$ counts are tested separately. This is injective in both cases.

This proves the exclusions (2) on every closed-current layer of the cone. Applying the passive tests to the true gauge cohomology and then the finite spatial-degree filtration proves the transport assertion.

Run
~~~sh
python3 -IB transport.py | cmp - transport.log
~~~
