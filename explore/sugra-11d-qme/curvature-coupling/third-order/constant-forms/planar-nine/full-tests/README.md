# One local boundary matching the coordinate and planar comparisons

Work with the strict field-strength differential $Q_g$, at zero density fluctuation. The [planar symbols](../simultaneous.md) and the [one-form coordinate waves](../one.md) admit **one common local primitive**. In fact the two planar coefficients and the one-form coordinate value can be specified independently by boundaries satisfying the constant two-form equations. At the calibrated coupling the same boundary also agrees with the two contributions added together on the actual positive-jet cycle functionals, including the finite reconstructions below.

The boundary here applies on those tests. Equality on all ten-input symbols and the dimension of the full obstruction space are open. In particular our primitives allow first derivatives of vectors. We give a reason such terms are necessary in the ten-generator seed construction.

## The third seed

Use labels $0,\ldots,7$ for vector waves $(q_i,u_i)$ and label 8 for a form wave $q_8\wedge\alpha_8$. Square brackets take the coefficient of the ambient five-volume. Set $T_3$ equal to the alternating **sum** on the eight vector slots of
$$
\begin{aligned}
 &[q_8\,\alpha_8\,q_0\,q_1\,q_2]\,
 [q_3\,q_4\,q_6\,q_7\,q_8]\\
 &\quad{}\cdot q_7(u_0) q_3(u_1) q_1(u_2) q_7(u_3)
                  q_1(u_4) q_0(u_5) q_5(u_6) q_6(u_7).
\end{aligned}
$$
Extend by graded symmetry and zero at other type counts. As for the [first two seeds](../simultaneous.md#two-seeds-and-ten-actions), apply all ten odd operators in their prescribed lexicographic order,
$$
 B_3=D_{f_1}\cdots D_{f_{10}}T_3 .
$$
The momentum orders are $2,3,1,2,1,1,2,3,2$. They give principal weight $2\cdot17-2\cdot8-3=15$. Thus $B_3$ has weight 25. It vanishes on constant vector and two-form insertions, is killed by all $D_f$ on conserving waves, and carries $g^{(m+9)/2}$ on $m$ form arguments. Indeed to reach $m$ from one form in ten conversions requires $(m+9)/2$ increases. Hence $B_3/g^5$ is polynomial in the coupling, including at zero. Its differential again satisfies the constant insertion and Ward identities by the same argument as for $B_1,B_2$.

On the three-planar six-transverse nine-form arguments, the five initial vector positions $0,1,3,6,7$ need at least three momenta each after their conversion from form tests. But every transverse position is used at exactly two powers by the [21-index count](../simultaneous.md#restricting-the-nine-input-symbol). There are only three planar positions. This proves zero for this nine-form value. The fusion Ward identity in the [ten-input calculation](../simultaneous.md#differential-on-ten-inputs) gives zero for its differential on the nine-form family, and the [minor transfer](../minors.md) gives zero on all the other planar families as well.

## Coordinate wave values

Use the signed axes of the [coordinate test](../one.md) with the potential last. The three differential values are
$$
 (Q_gB_1,Q_gB_2,Q_gB_3)_{\rm axes}=(0,0,-8g^5).
$$
Here is an exact finite proof. Number positions from zero. At $i<j<9$, fuse $(p,u),(q,v)$ into the vector
$$
 (p+q,\ p(v)u-q(u)v)
$$
placed first with sign $(-1)^{i+j-1}$. This is the pair of ordered substitutions in $-X\cdot\partial X$ with the two arguments moved to the front. At $i<9=j$, fuse to the potential
$$
 (p+q,\ -q(u)v-v(u)p)
$$
placed last with sign $(-1)^i$. This uses the negative Lie derivative, with the selected odd argument crossing $8-i$ others. The derivative passes eight odd slots in acting on the last letter. No form pair occurs. There are nineteen pairs with nonzero fused polarization before imposing the field-strength identity. Every fused list contains eight vectors and one potential, so the two earlier seeds use three coupling gains and the third uses five.

The [calculation](axis.cpp) sets $g=1$. Sum over all $9!$ permutations taking the fused inputs to seed order, charging a minus for each inversion of original vectors. Each of the ten actions has its own exterior variable. At a single position accumulate all ordered subsequences of the actions, with smaller indices acting first on tests. For each subsequence multiply the resulting vector or potential by the exterior monomial of its indices in increasing order. In the seed multiply these exterior polynomials in **slot order**. The full ten-variable coefficient includes every assignment once and counts a sign for each inversion of operator order between distinct slots.

Two more signs implement the product rule. First, for every slot that changes parity charge a minus per initially odd preceding slot. Second, let $d_i$ count hits at position $i$ and let $r$ count slots changing parity. Direct application of the operators counts a sign for each earlier action hitting an earlier slot, whereas exterior multiplication counts the opposite pairs. Their combined number modulo two is
$$
 {10\choose2}-\sum_i {d_i\choose2}
 \equiv 45-\frac{10-r}{2}\equiv \frac r2\pmod2 .
$$
Thus multiply by $(-1)^{r/2}$. The program uses sparse subset products, retaining graded signs whenever two factors are interchanged. It contracts the determinants with two potential arguments by bilinearity. All signs can also be obtained without exterior reordering, as in the [independent check](../../../../../../../notes/reviews/2026-12-13-full-tests.md).

The [nineteen signed rows](axis.tsv) sum to $(0,0,-8)$. For the third column the pairs $(0,1),(1,2),(0,3),(2,3)$ sum to zero. The four pairs $(4,j)$ for $5\le j\le8$ cancel their partners $(j,9)$. The surviving terms are $-4$ each from $(0,4)$ and $(3,9)$.

## The common primitive

For $g\ne0$ keep $B_U,B_V$ from the [two-seed construction](../simultaneous.md). A single local primitive for the **specified tests** of the graph plus mixed curvature is
$$
 -\frac{323g^5\hbar^2}{1366386278400\,\pi^{10}}B_V
 -\frac{3g^4\lambda^3}{80}B_U
 -\frac{73g\hbar^2}{283398635520\,\pi^{10}}\frac{B_3}{g^5}.
$$
Applying $Q_g$ gives the [two planar coefficients](../minors.md) and $73g\hbar^2/(35424829440\,\pi^{10})$ on the coordinate test. The formula extends to $g=0$ by the component powers. Agreement on the coordinate test also holds on its whole orbit under simultaneous invertible linear changes of coordinates, graded permutations, individual rescalings of the polarizations, and potential gauge shifts. Indeed the determinant character on the one-form sector is fixed by 23 momentum powers, one covector polarization and nine vector polarizations.

For the [two three-plus-six cycles](../../../README.md#both-cycles) the necessary and sufficient extra condition for matching the measured values is
$$
 \lambda^3=\frac{g\hbar^2}{1024\pi^{10}24^3}.
$$
Necessity follows from the nonzero mixed pairing. For sufficiency, every $Q_g$ boundary constructed here pairs to zero on both positive-jet cycles. At one form only the vector bracket and negative Lie derivative occur. Integrate by parts off the unique potential, obtaining an invariant current on vector jets. This commutes with the differential by the [current formula](../../../../../collaboration/current_complex/README.md#order-g-obstruction-in-the-current-complex). Restricting to vector fields vanishing through first order is a cochain map to the corresponding invariant complex. These fields close under bracket and act trivially on the output fiber at the origin. Neither the scalar derivative nor the form-pair term contributes to this current. The [cycle identity](../../../../../collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle) now applies. In particular this argument allows vector derivatives of order one in the primitive.

### A finite evaluation of the positive-jet cycles

We spell out the derivative qualification because the shortcut by a single difference on exponential waves requires additional hypotheses. This version works for all the cochains in this comparison, including the new boundaries.

Use the momenta, polarizations and weights of either the [60-term](../../../../../collaboration/current_complex/mixed_integration/six_conserving_nodes.py) or [77-term](../../../../../collaboration/current_complex/mixed_integration/six_vector_nodes.py) fixture. For the first three vector positions use momenta $s\,dx,dy,a\,dx+b\,m$, polarizations $e_y,-e_x,e_y$, where $m$ is the marked transverse momentum. Multiply the six ordinary transverse momenta by independent scales $r_1,\ldots,r_6$. The potential is $dx$ at the negative sum of the nine momenta. This last prescription implements integration by parts onto the vectors. Write $C$ for the value of the one-form symbol.

Each of these currents vanishes on constant vector arguments. For the new boundaries this follows from the constant vector insertion identity, since the primitive vanishes on a constant vector and translations act by total momentum. By the determinant character the degree in $s,a$ is three and the degree in $b,r_1,\ldots,r_6$ is fifteen. In fact the $x$ and $y$ degrees are three and five after accounting for polarizations. The transverse degree is $3\cdot3+6=15$. Since $s$ divides $C$, the coefficient of $s^2a$ equals
$$
 \frac{C(1,1)-C(1,-1)}{2}
$$
where the displayed arguments are $s,a$. Divide this coefficient by $\prod_i r_i$ to get a homogeneous polynomial of degree nine in seven variables. Keep all monomials involving **every one** of the seven variables and sum their coefficients. The requirements are exactly positive marked-function degree and order at least two on all ordinary transverse vectors. The selected planar terms already give order two on the first vector, five on the second and at least two on the marked vector. Restore the polarization weights and the common Taylor factor $-60480$. This is precisely the positive-jet functional.

For the graph the [linear insertion calculation](../../../../../collaboration/current_complex/mixed_integration/README.md#the-complete-five-shape-sum-on-one-linear-vector-field) gives vanishing on each linear ordinary vector in the complete sum. The mixed current has this property from its two constituent relative currents. Hence terms below the required orders already drop out for these two cochains. For the marked argument at $a$-degree one this includes the entire term independent of $b$. The raw single-difference prescription need not be used for the new primitive.

Here is a compact implementation of the seven-variable instruction without setting any wave momentum to zero. For the degree-nine polynomial use inclusion-exclusion, evaluating the all-ones term and grouping other nonempty proper subsets with their complements. Take the member containing $b$ of each pair. Set the variables in it to one and the others to $t$, giving a polynomial $H(t)$ of degree at most nine. Its value at the subset minus its value at the complement is
$$
 H(0)-[t^9]H(t).
$$
The multiplier is $(-1)$ to the number of omitted variables. Use the nine nodes
$$
 -1,\quad 2,\tfrac12,\quad 3,\tfrac13,\quad 4,\tfrac14,\quad 5,\tfrac15 .
$$
Their monic nodal polynomial has constant coefficient one. Subtracting $[t^9]H$ times that polynomial gives the degree-eight interpolant whose constant term is the required difference. The [filter replay](filter.py) tests all 5,005 monomials, retaining 28, and gives the [exact weights](filter.json). Including the two signs of $a$ takes $2(1+63\cdot9)=1136$ nonzero-momentum evaluations per polarization.

For $g\ne0$ the same functional can use **only** the three-, five- or seven-form data. At each node recover the one-form symbol by the [reverse Ward equations](../../reverse.md) after a generic balanced affine perturbation of the momenta. As in the [five-form interpolation](../../detectors.md#a-finite-recovery-functional-on-seven-forms), vary each vector linearly by a fixed skew map on its momentum, retaining its prescribed value at perturbation zero, and keep the potential fixed. The degree is at most $23+9=32$. Thus use perturbations $1,\ldots,33$ with weights $(-1)^{j-1}{33\choose j}$. The required full-rank systems hold over the rational function field of the perturbation directions at all these nodes. The recovered answer is independent of those directions. This constructs finite detector functionals at all four counts without identifying the raw exponential shortcut with a cycle on arbitrary primitives.

## Why relative seeds cannot give the planar values

Suppose a weight-fifteen nine-input seed has two momentum powers on **each** vector and two on each potential, with the same field-strength and special-linear invariance hypotheses. Saturate it by the ten constant two-form operators as above. On the nine-form test every transverse wave has exactly two momenta available. One action would already use at least three, because the first action on a form test requires a momentum. Therefore all ten actions must fall on the three planar positions, after their transverse shifts have dropped out.

But the generator $e^0\wedge e^1$ acts trivially at a momentum in the plane. It kills a potential by exterior multiplication with that momentum. On a transverse-to-momentum vector it gives a potential proportional to the momentum, hence zero modulo potential gauge. This applies also at any intermediate step. Thus the nine-form value is zero. The same fusion and minor argument gives zero on all four ten-input families. No sum of such ten-generator products of relative seeds can reproduce either nonzero planar response. This restriction on the seed construction leaves open other ways of obtaining relative primitives.

## Replay

~~~sh
g++ -std=c++17 -O3 -ftrapv axis.cpp -o /tmp/axis-boundary
/tmp/axis-boundary | cmp - axis.tsv
python3 -B filter.py | cmp - filter.json
~~~
