# The large-area limit selects the planar matrix interaction

Consider the [planar Hamiltonian bracket](README.md) in the linear normal background of the minimal eleven-dimensional twist. Use $s=\lambda g$, $d=-\operatorname{tr}M^2/2$ and $V=(\operatorname{tr}M^3)^2$. Write $c_k(d,V)$ for its [reduced coefficient](all-orders.md) multiplying $s^k x^{2k+1}$, with $x$ the determinant of the two planar wave covectors.

On the [real family](line_six.md#real-normal-backgrounds) with $d=1$ and $\det M=t$, the response at order $k$ has the following scaling limit locally uniformly for complex $t$,
$$
\boxed{\displaystyle
 \lim_{k\to\infty}\frac{c_k(1,9t^2/k^2)}{c_k(1,0)}
 =A(2t)
 =1-\frac{t^2}{10}
 +\left(\frac{383723}{1701000}
 -\frac{130727\pi^2}{5806080}\right)t^4
 \pmod {t^6}.}                                                 \tag{1}
$$
Here $A$ is the [planar series of the original matrix 5D Chern–Simons theory](../../../../five-d-cs-costello/order-six/planar/triangle/). The argument below identifies the first equality in **every degree**. The [analytic estimates](analytic-profile.md) justify summation and differentiation on compact sets. To obtain $A$ take the highest rank power of the cubic multiplying one cyclic trace word and remove its common exponential as in the [matrix phase calculation](../../../../five-d-cs-costello/order-six/planar/). In particular $A_2=-1/40$ while the original $k_2^{\rm top}$ is $-3/20$. The rank-one calculation retains no matrix labels.

The background in (1) approaches a singular one. At fixed $k$ the exact singular answer is $c_k(1,0)=6^k/(2k+1)!$. The determinant perturbation of size $t/k$ has an order-one effect on the relative response in each fixed power of $t$. The ratio of the fourth-order response to the square of the second is
$$
 \frac13 < \frac{A_4}{A_2^2}
 =\frac{383723}{17010}-\frac{653635\pi^2}{290304}
 <\frac{337}{1000}<\frac12 .
$$
Thus the logarithm has a strictly negative fourth coefficient. Exponentiating the two-loop result alone would give $1/2$.

## The endpoint mass

In the [triality variables](triality.md), $\sigma_2=24sd$, $\sigma_3^2=-1536s^3V$, the multiplier is $F=J/e$. Denote the limit in [the support theorem](edge-support.md) by $L_j$,
$$
 L_j=\lim_{k\to\infty}\frac{4^k(2k+1)!}{k^{2j}}
 [\sigma_2^{k-3j}\sigma_3^{2j} x^{2k+1}]F(x).
$$
Then $L_0=1$. We prove
$$
 \boxed{L_j=(-4)^j A_{2j}.}                                   \tag{2}
$$
Indeed the coefficient of $t^{2j}$ on the left of (1) is $(-1)^j L_j$ in the limit, since $9\cdot1536=24^3$.

Take $a=\sqrt{\sigma_2}/2>0$, and $F_j=[\sigma_3^{2j}]F$. Antisymmetrize the measures of the support theorem under $x\mapsto-x$. The two masses in front of $x^{2j}$ at the ends of the interval then have opposite signs. For positive-end mass $m$ their contribution to $L_j$ is
$$
 2\cdot 4^j\sigma_2^{3j}a^{1-2j}m
 =2a(16\sigma_2^2)^j m .
$$
All other terms have zero limit by dominated convergence. Equivalently for each real local area $\omega$,
$$
 \lim_{R\to+\infty}
 \frac{F_j(R\omega)}{R^{2j}\exp(aR|\omega|)}
 =\frac{\operatorname{sgn}(\omega)L_j\,\omega^{2j}}
 {2a(16\sigma_2^2)^j}.                                      \tag{3}
$$
At zero the limit is zero. Finite total variation bounds the left side uniformly for bounded $\omega$ and $R\ge1$. This argument also covers vanishing $L_j$.

## Four hard inputs

Use conserved external covectors $p_0,\ldots,p_3$. Abbreviate $[p_i,p_j]$ as $[ij]$. Take the open cone
$$
 x=[01]>0,\quad y=[12]>0,\quad z=[20]<0,\qquad x\ne y .
$$
No two external covectors are collinear. For a cyclic word $w$ its signed polygon area is the sum of $[w_i w_j]$ over ordered positions $i<j$. There are six words, with areas $\pm(x+y-z)$, $\pm(x-y+z)$ and $\pm(-x+y+z)$. The unique maximum $\Phi=x+y-z$ occurs on $0123$.

Choose cyclic orders at every trivalent vertex. For fixed positive lengths write $\omega_v$ for the determinant of the first two incoming flags in that order. The [joint tree average](edge-support.md#three-currents-and-one-tree-vertex) for a determinant works for four leaves without change. On each spanning tree the omitted chord currents vanish. Gluing two cyclic polygons along opposite momenta adds their signed areas, since the cross determinant is the determinant of opposite totals. Thus the sum of the local tree determinants is the area of the exterior word induced by the tree. Choosing the local signs to make all electrical determinants nonnegative gives
$$
 \sum_{\mathrm{vertices}\ v}|\omega_v|\ \le\ \Phi .
$$
Equality requires **every tree** to give $0123$ in the chosen orders. For each tree a negative local determinant is then impossible, since reversing that vertex would give a larger exterior area.

For a nonzero positive-loop kernel, let a connected set of vertices have $h$ cycles, $E$ internal edges and $b$ outgoing flags. Trivalence gives $E=3h+b-3$. If $h>0$, [sparsity](reduction.md#summing-placements) gives $E\ge3h+1$, hence $b\ge4$. On a tree $b$ is the number of vertices plus two. Join all four external legs to a new root. The cut bound gives three edge-disjoint paths from each cubic vertex to the root. Trivalence makes the paths internally disjoint. After deleting the root they extend to a tree whose branches there carry $1,1,2$ external leaves. The two singleton momenta have nonzero determinant. At equality this proves strict positivity at every vertex for every positive choice of lengths, so the rotations are unique.

The word of a tree depends only on the rotations. Thus at saturation the signed area identity holds at **all** lengths and balanced external momenta. To extend it to all conserved flows, vary the lengths at the chosen waves. As in the [three-input rank argument](edge-support.md#which-graphs-reach-equality), a row relation on the derivative of the two sets of cycle equations gives a pair of circulations perpendicular on each edge to its current. A right-angle rotation makes them scalar multiples of the current. At every interior vertex the three scalars agree by independence of two incoming vectors. At a marked vertex the two scalars vanish. Connectedness forces the relation to vanish. This gives full rank onto pairs of internal circulations. Also vary the balanced exterior waves on the open cone. Together these variations fill an open set in the full space of circulation pairs on the rooted graph, so the polynomial identity holds on the whole space.

Give the root the reverse boundary order. Split it along a diagonal into two trivalent vertices. The new current is fixed by conservation, and the two new determinants sum to the negative polygon area. Hence the sum of the local alternating forms on the split graph is zero on every pair of circulations. The [face argument](edge-support.md#which-graphs-reach-equality) gives a sphere. Deleting the split root yields a planar disk with all four external letters on one boundary in order $0123$. Conversely for such a disk the [polygon identity](../../../../five-d-cs-costello/order-six/planar/#1-the-coefficient-multiplying-one-cyclic-word) holds for every conserved flow, so the inequality is saturated. The two trees follow directly.

## Recovering the signed disk equation

Scale all external covectors by $\sqrt R$. In the [scalar master equation](all-orders.md#the-scalar-equation) at coefficient $\sigma_3^{2j}$ divide by
$$
 \frac{\exp(aR\Phi)R^{2j}}{(2a)^2(16\sigma_2^2)^j}.
$$
A $2r$-loop kernel gives $R^{2r}$ and its $4r+2$ vertices together give $R^{2(j-r)}$. Equation (3), the preceding inequality and integrability on the ordered length sectors justify taking the limit inside each integral. Unsaturated graphs drop out even if they approach equality at a boundary. The residual loop factor is
$$
 \left(-\frac1{4\pi}\right)^r
 \frac{(16\sigma_2^2)^r}{(2a)^{4r}}
 =\left(-\frac4\pi\right)^r .
$$

The flag permutation in the [reduced kernel](reduction.md) times the product of local signs in (3) gives the permutation to the oriented triangle flags. Moving the four external flags through edge pairs is even. Changing the positive cycle basis to the oriented interior face basis gives the second sign in the [disk formula](../../../../five-d-cs-costello/order-six/planar/triangle/#orientation-and-the-four-point-equation). In that basis the cycle metric is the grounded Laplacian $M$ of the disk, and the two holomorphic blocks are $-M\,dY^i$ for the harmonic coordinates $Y^i$. Their two determinants cancel $(\det M)^{-2}$ with positive sign. A ribbon automorphism fixing the labelled boundary is trivial, since one oriented flag fixes its triangle and then its neighbors. Thus summing assignments and dividing by the graph symmetry counts each oriented disk once.

The surviving tree terms in the original Jacobi sum are the positive channel with areas $(x,y-z)$ and the negative channel with areas $(y,x-z)$. The third has $|z|+|x-y|<\Phi$. Divide the equation at order $j$ by $(-4)^j$. It becomes precisely the single-word disk equation with loop factor $\pi^{-r}$ and vertex coefficients $L_i/(-4)^i$. The equation is polynomial and holds on an open set. At the first differing order the linear tree column would be
$$
 x^{2j}+(y-z)^{2j}-y^{2j}-(x-z)^{2j}.
$$
At $(x,y,z)=(1,2,-1)$ it is $1+3^{2j}-2\cdot2^{2j}>0$ for $j\ge1$. Induction proves (2).

## Real-area response

At fixed $s,d$ with $sd>0$ one has $a^2=6sd$. Equations (2) and (3) give
$$
 \lim_{x\to+\infty}
 \frac{[V^j]F(x)}{x^{2j}\sinh(ax)/a}
 =\left(\frac{2s}{3d^2}\right)^j A_{2j}.
$$
Equivalently on the real normal family with $\det M=t/x$ the relative response is $A(\sqrt{6s}\,t)$ coefficientwise. For the [5D parameters](triality.md) $\sigma_2=e^2+\epsilon_1^2$, $\sigma_3=-e^2\epsilon_1$, take $m_e(x)=2\sinh(ex/2)/e$. Then
$$
 \boxed{\displaystyle
 \lim_{x\to+\infty}\frac{[\epsilon_1^{2j}]\,J(x)/e}{x^{2j}m_e(x)}
 =\frac{(-1)^j}{4^j}A_{2j}\qquad(e\in\mathbb R,\ e\ne0).}      \tag{4}
$$
Indeed each $\sigma_2$ derivative of a lower-order term raises its polynomial degree by at most one, as follows by scaling $F_i(x)$ with $\sigma_2$ in its homogeneous series. Only $e^{4j}F_j$ survives. Setting $e=0$ first after polynomial cancellation leaves the pure Moyal series in $\epsilon_1$, giving $1/(4^j(2j+1)!)$. The four-loop values are respectively
$$
 \frac{383723}{435456000}-\frac{130727\pi^2}{1486356480},
 \qquad \frac1{1920}.
$$
These fixed-coefficient arguments suffice to identify the matrix series. The [analytic limits](analytic-profile.md) sum it at fixed scaled determinant or fixed $\epsilon_1 x$. The [oscillatory-axis proof](complex-profile.md) includes the zeros of the Moyal factor. These results concern the reduced cubic only.

The [electrical check](planar_rank.py) solves a grounded Laplacian at unit and consecutive conductances with base waves $(1,0),(0,1),(-2,3),(1,-4)$. It recovers every highest-rank trace word and sign in the [archived matrix tensors](../../../../five-d-cs-costello/order-six/census/) by saturation alone. Of 50 and 4,420 graphs, respectively 6 and 68 contribute, with 12 and 136 oriented words. The [separate soft calculation](edge-four.md) evaluates (1) without the four-loop matrix periods and fixes a six-loop combination.

~~~sh
python3 -IB planar_rank.py | cmp - planar_rank.log
~~~
