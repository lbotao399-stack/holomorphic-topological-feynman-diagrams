# Four-loop endpoint integrals and a six-loop sum rule

For the [large-area limit](planar-rank.md), two distinct integrals give the same interaction after the lower-order vertices are included. One uses the bulk soft leg and the other a movable corner of the matrix disk. The resulting constraint on their **bare** six-loop terms is
$$
\boxed{\begin{aligned}
 E_6(1)+2T_6(1)
 &=\frac{21557400196587625241}{26285995638302400000000}
   -\frac{5044371196806307}{60703987728384000000}\pi^2,\\
 -333&<10^{10}\big(E_6(1)+2T_6(1)\big)<-332 .
\end{aligned}}                                                 \tag{1}
$$
Here $T_h$ is the [corner integral](../../../../five-d-cs-costello/order-six/planar/triangle/) with $h$ interior vertices. The bulk integral $E_h$ is specified below. At least one of these normalized six-loop integrals is transcendental and at least one is strictly negative. The [signed matrix bounds](edge-six.md) further give $E_6(1)>0$ and $T_6(1)<0$. Equation (1) leaves one linear combination undetermined. In particular it does not evaluate $A_6$, the matrix coefficient $k_6^{\rm top}$ or the finite-degree normal coefficient $[V^3]c_9$.

## The bulk soft integral

Use the [scalar equation](all-orders.md) at fixed $\sigma_2>0$, with $a^2=\sigma_2/4$ and $a>0$. Take the [soft momenta](all-orders.md#recursion) with area variables $(\tau,1,2\tau)$ before common area scaling. At $2r$ loops denote the coefficient of $\tau$ in the bare projective kernel by $D_1$, the derivative of the soft area by $L$ and the other vertex areas by $B_v+\tau C_v$. For positive lengths whose three-input graph admits a planar completion put $s_v=\operatorname{sgn}(B_v)$. All these $B_v$ are nonzero by the [tree criterion](edge-support.md). For any symmetric polynomial $W$ in the squared nonsoft areas put
$$
 E_{2r}(W)=\frac1{\pi^r}
 \sum_{\substack{\Gamma\\\mathrm{planar\ three\!-\!input\ completion}}}
 \frac{P_\Gamma}{|\operatorname{Aut}\Gamma|}
 \int D_1 L
 \left(\prod_{\mathrm{nonsoft}\ v}s_v\right)
 \left(\sum_{\mathrm{nonsoft}\ v}s_v C_v\right)
 W\,dt .                                                      \tag{2}
$$
The sum uses [the four-input convention](reduction.md), including assignments of all four labels, and tests planarity after suppressing the soft vertex and adding the root. Use the same local flags in $P_\Gamma,B_v,C_v,L$. The symbol $1$ in (1) means no area insertion.

For the common area $x$, extract the soft cubic term and divide by $x^3$. At order $j$ in $\sigma_3^2$ the tree is $F_j''-a^2F_j$. By [endpoint support](edge-support.md#soft-recursion-and-the-leading-term), only the derivative acting on an exponential at a nonsoft vertex contributes to the top degree of the source. The derivative gives $a\sum_v s_v C_v$. The $4r+1$ nonsoft vertices supply the product of their signs, their leading coefficients and $(2a)^{-4r-1}$. The soft factor has derivative one at zero argument. A source term $x^{2j-1}\exp(ax)$ in the Green integral gives an endpoint mass at degree $2j$ multiplied by
$$
 \frac{1}{2a}\int_0^1 u^{2j-1}\,du=\frac1{4ja}.
$$
The coefficient from the other exponential has no endpoint atom. Substituting the mass $L_j/(2a(16\sigma_2^2)^j)$ from [the hard limit](planar-rank.md#the-endpoint-mass) and moving contacts to the right side gives
$$
 4j L_j=-\sum_{\substack{1\le r\le j\\\mathrm{loop\ pairs}}}
 (-4)^r E_{2r}\left(
 [z^{2j-2r}]\prod_{\mathrm{nonsoft}\ v}
 \sum_{\substack{i\ge0\\\mathrm{vertex\ orders}}} L_i(z B_v)^{2i}
 \right).                                                    \tag{3}
$$
Here $z$ counts the inserted degrees. This derivation takes a mass in a finite measure, without differentiating an asymptotic remainder.

By $L_j=(-4)^j A_{2j}$ and the independent [disk recursion](../../../../five-d-cs-costello/order-six/planar/triangle/),
$$
 \sum_{\substack{1\le r\le j\\\mathrm{loop\ pairs}}}
 (E_{2r}+2T_{2r})\left([z^{2j-2r}]
 \prod_{\mathrm{triangles}\ v} A(z B_v)\right)=0 .               \tag{4}
$$
In $T$ the arguments are the triangle areas in the disk. The product is even in each argument. Let $S_m$ denote the sum of their $m$th powers and $S_{22}$ the sum of products of squares over unordered pairs of different triangles.

## Two and four loops

Using the [two-loop saturated phases](large-degree.md#two-loop-heat-kernel) with the polynomial inserted inside the Dirichlet integral gives
$$
 \big(E_2(1),E_2(S_2),E_2(S_4),E_2(S_{22})\big)
 =\left(\frac1{10},\frac{181}{4290},
 \frac{1648349}{114864750},\frac{152788}{57432375}\right).
$$
Both shapes contribute to the three nonconstant insertions. The independent four-loop bulk evaluation is
$$
\begin{aligned}
 E_4(1)&=-\frac{27179627}{243243000}
                +\frac{130727}{11612160}\pi^2,\\
 E_4(S_2)&=-\frac{55694122476477379981}{438099927305040000000}
                +\frac{19525605397909693}{1517599693209600000}\pi^2.
\end{aligned}                                                  \tag{5}
$$
In particular
$$
\begin{aligned}
 2L_2&=L_1E_2(S_2)-4E_4(1)
 =32A_4,\\
 E_4(1)+2T_4(1)&=\frac{493}{64864800}
 =-A_2\big(E_2(S_2)+2T_2(S_2)\big).
\end{aligned}
$$
The bare four-loop terms alone miss the identity. At order six, (4) gives
$$
\begin{aligned}
 E_6(1)+2T_6(1)
 ={}&-A_2(E_4+2T_4)(S_2)\\
    &-A_4(E_2+2T_2)(S_4)-A_2^2(E_2+2T_2)(S_{22}).
\end{aligned}
$$
Using the [matrix periods](../../../../five-d-cs-costello/order-six/planar/triangle/low.md) yields (1). The [arithmetic check](edge_moments.py) also eliminates $A_6$ using the previously computed $A_6-T_6(1)/6$. All inequalities follow by taking 24 and 9 terms for the lower bound and 25 and 10 for the upper bound in $16\arctan(1/5)-4\arctan(1/239)$.

## Evaluating the four-loop integral

In the [three-input census](soft_sites.md), ten of 34 completions are planar. The [vertical direction bound](soft_support.md#the-two-bounds) leaves five. Both insertions use the same vertex term pointwise. The marks below are in order on the nine core edges, numbered from zero. The two right columns count distinct scalar powers after integrating the three hard positions.

| Class | Hard marks | Automorphisms | $W=1$ | $W=S_2$ |
|---:|:---:|---:|---:|---:|
|3|$(0,3,8)$|2|32,955|430,298|
|12|$(0,1,4)$|2|77,521|1,194,680|
|18|$(1,1,4)$|2|37,280|742,070|
|24|$(0,1,6)$|2|36,256|743,991|
|27|$(1,2,5)$|6|4,830|202,788|
|Total|||188,842|3,313,827|

Write $U$ for the cycle determinant, $Y_j$ for the current on segment $j$ multiplied by $U$ and $Z_v=U B_v$. Each of these polynomials has degree four. The signed sum of areas on the three-input disk equals the exterior area on all conserved flows. After splitting a segment for the soft source, two choices of infinitesimal current with the same sources differ by an ordinary circulation on the unsplit graph. Consequently the derivative of the signed sum is unchanged. Route the variation $Q$ from the tail of the segment to the first hard mark, adding the current injected on the split segment. This gives $U\sum_v s_v C_v$ of degree four, independent of the split position. The soft derivative times $U$ is $[Q,Y_j]$ in the [insertion orientation](soft_distinct.md#the-two-orders-of-insertion).

Use the coefficient $b_g=4U^{11/2}D_1$ in the [four-loop determinant](soft_distinct.md#the-determinant-and-its-derivative), with $g$ the core edge containing segment $j$. It is linear in the cycle column. Thus the sum of $b_g t_j[Q,Y_j]$ over segments vanishes by the cycle equations, with $t_j$ their lengths. This removes any compensating hard shift common to all placements. The six hard orders reduce to twice the three cyclic velocities, as the insertion is invariant under reordering and the differentiated factors are cubic in the velocity. The degree-18 numerator before division by $4|\operatorname{Aut}\Gamma|$ is therefore
$$
 -2P\left(\prod_v s_v\right)
 \sum_{\substack{Q,j\\\mathrm{cyclic\ velocities\ and\ segments}}}
 b_g\,t_j[Q,Y_j]\left(U\sum_v s_v C_v\right),
$$
with $P$ the three-input flag sign. The power of $U$ in the denominator is $15/2$. Multiplying by $\sum_v Z_v^2$ raises the numerator degree to 26 and the pole to $19/2$. There is no derivative of that polynomial in (2). It would cost one power of the large area.

For class 18 the two positions on one core edge satisfy $0<X_1<X_0<T_1$. In the [bare interpolation](soft_distinct.md#polynomial-and-convergence-checks) use a total quadratic in $(T_1,X_0,X_1)$, since the split lengths are linear in this block. The ten integer nodes have $1\le T_1\le3$ and $0\le X_1\le X_0<T_1$. The exact inverse is checked, giving $10\cdot6\cdot3^6=43\,740$ interpolation points. For three distinct marks there are $52\,488$. Integrate with $X_0=T_1 u$, $X_1=T_1uv$ including the additional Jacobian $u$ after removing $T_1^2$. For the other positions take the ordinary fraction of the host length. A shifted Legendre contraction integrates the products exactly. Two separate integer length lists check these moments by direct integration of ordinary powers.

After restoring all length factors the total scalar powers are 30 and 38. Every monomial passes the strict cycle inequalities. Use [tetrahedron reduction](soft_core.md) for class 3 and [angular contraction](angular.py) on the prisms. The [replay](edge_four.py) also computes the original thirteen-edge determinants with both split ratios $1/2,1/3$ and the original hard variation, testing the sum at each of two independent length and position lists. See the [integrals](edge_four.log) and [sum rule](edge_moments.log).

~~~sh
python3 -IB edge_four.py | cmp - edge_four.log
python3 -IB edge_moments.py | cmp - edge_moments.log
~~~
