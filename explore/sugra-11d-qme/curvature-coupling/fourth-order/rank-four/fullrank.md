# A nonzero rank-five test and its cancellation

Use the [four-plane lift](lift.md) at unit coupling. The eleven-input $C$ includes the factor $1024\cdot24^3\pi^{10}$. On the family below the momenta can span the full five-dimensional space. **Every lift of the prescribed scalar satisfies**
$$
 QC=1024\cdot24^3\pi^{10}R_4.
$$
On one balanced example the two sides are both $2\,374\,272/25$. The result tests a projection of the [remaining equation](kernel.md).

## The family and the Ward argument

Use covector directions $0,1$ for the first plane, $2,3$ for the second and $e=e^4$ for the last direction. In a plane write $[p,q]=p_0q_1-p_1q_0$ using its ordered components, and $u_p=(p_1,-p_0)$ for the corresponding Hamiltonian vector. An ordinary form at momentum $p$ is $p\wedge e$.

More generally let $g\ge2$ be the curvature order. Take a strict Ward symbol $Z$ of length $2g+4$ and integrated weight $10g-5$ vanishing at five tangent vectors and $2g-1$ ordinary forms on the four-plane. At $g=4$ take
$$
 Z=QC-1024\cdot24^3\pi^{10}R_4 .
$$
Choose $2g$ momenta $x_i$ in the first plane. Use four Hamiltonian vectors there and ordinary forms on the remaining $2g-4$ slots. The last four momenta have the form
$$
 p_j=l_j+k_j+h_j e,\qquad 0\le j\le3,
$$
where $l_j$ is in the first plane and $k_j$ in the second. Use the vectors $u_{k_0},u_{k_1},u_{k_2}$ and an ordinary form at $p_3$. Impose only total momentum conservation. The seven vectors are ordered with the four from the first plane first.

By the [compensated character](../pencils/README.md#the-local-calculation), a symbol at $w$ forms has determinant exponent $(2g-1+w)/2$. Indeed the vector derivatives contribute their spatial order minus one and a form contributes the weight of its two covectors and derivatives minus half the volume weight. At five tangent vectors with ordinary forms the exponent equals the form count $2g-1$. Every required fifth-direction covector is already supplied by a potential. Thus this response is independent of all $h_j$ and is zero by hypothesis. At seven tangent vectors with ordinary forms the exponent $2g-2$ exceeds the form count by one, so the response is linear in the last momentum components.

Scale the first plane. The seven-vector value is homogeneous of degree
$$
 2(2g-2)+2\cdot4=4g+4
$$
in first-plane momenta, because evaluating each of the four first-plane vectors at $u_x$ instead of using the contragredient action adds two powers. The derivative bounds already require $4\cdot3+(2g-4)\cdot2=4g+4$ powers from the $x_i$. For this count eliminate $l_3$ by conservation, keeping all $x_i$ independent. Consequently there is no dependence on any $l_j$. Each of the four first-plane Hamiltonians is cubic and each of the remaining first-plane potentials is quadratic in its own momentum.

For fixed $k_j,h_j$ the first-plane dependence is thus a multiple of
$$
 \det\left((x_i)_0^{3-j}(x_i)_1^j\right)_{0\le i,j\le3}
 \sum_{\substack{P\\\mathrm{pairings\ of\ the\ remaining\ planar\ slots}}}
 \prod_{\{i,j\}\in P}[x_i,x_j]^2 .
$$
The determinant spans the fourth exterior power of binary cubics. The other invariant is unique since a symmetric invariant of $2g-4$ binary quadratics is obtained by polarizing the $(g-2)$nd power of their discriminant. This follows by diagonalizing an invertible quadratic under $SL_2$ and using polynomiality. The empty matching contributes one.

To determine the multiplier take $l_j=0$ and balance the $2g$ first-plane labels separately. Apply the [constant-form equation](../../third-order/constant-forms/ward.md#1-equations-on-the-seven-input-symbol) with $f=e^2\wedge e^3$ to three first-plane vectors, the same three second-plane vectors, and ordinary forms elsewhere. The two groups of terms vanish separately here. Indeed
$$
 (f\wedge x\wedge e)^\sharp=u_x,\qquad
 f\wedge p_3\wedge e=0,\qquad
 \iota_{u_x}f=0,\qquad
 \iota_{u_{k_j}}f=k_j\equiv-h_j e\pmod{p_j}.
$$
Thus the vector replacements all vanish by the five-vector hypothesis. The sum over replacing a first-plane ordinary form by its Hamiltonian vector vanishes, with that vector inserted first in each term.

For a separating input take the three first-plane vectors at momenta $(1,0),(0,2),(1,1)$, then $g-2$ ordinary forms on each coordinate covector and one on $(-g,-g-1)$. They sum to zero. Replacing any coordinate form gives a repeated cubic direction. Only the last term remains. Its cubic determinant is nonzero by the four distinct directions, and the matching factor is $(g-2)!$. This proves the desired vanishing, including all imbalances $l_j$ allowed above.

## Evaluating the physical right side at fourth order

Take the first four momenta in order and then their negatives at the four ordinary forms,
$$
 (1,0),\quad(0,1),\quad(1,1),\quad(1,-1).
$$
Take $l_j=0$ and the four triples $(k_j,h_j)$ in order
$$
 (1,0,0),\quad(0,1,0),\quad(1,2,1),\quad(-2,-3,-1).
$$
Both lists balance separately. The first three triples have determinant one and the total rank is five.

The marked heat term is zero. Each of the two circuit rows in the last direction is linear in $h$ since all currents are linear in external momenta. The [full-wedge contact](../subdivision.md) therefore vanishes at least quadratically when all $h$ are scaled simultaneously. Holomorphic derivatives at the insertion add only polynomial factors. The required response has degree one.

For the tree terms use the action scalars of the [intersection formula](hodge/) through genus three. They correspond to $J,K,-1024\cdot24^3\pi^{10}B$, respectively. Orient each sewing with the potential derivative on the left. A side with fewer than two of the four triples has momentum rank at most three, including the internal wave. Its one-exception responses vanish by the [four-plane formulas](README.md#ward-equations-on-the-restricted-interaction) since the scalar has positive determinant exponent. Thus only two triples on each side can contribute.

For a side $A$ containing triples $i,j$, let $w_A$ be the vector in the second plane specified by $k_i(w_A)=h_i$, $k_j(w_A)=h_j$. These two equations are nonsingular in the test. Its momenta lie in the graph of that functional on the four-plane. The dual normal vector is $(e_4)-w_A$, where $(e_4)$ is dual to $e$. The change of frame has determinant one. For order $r$ the side has $2r$ first-plane momenta and scalar
$$
 L_A=\frac{a_r}{r!}[k_i,k_j]^{2r}
        \sum_{\substack{P\\\mathrm{pairings\ on\ the\ side}}}
             \prod_{\{v,s\}\in P}[x_v,x_s]^2,
 \qquad a_r=\frac{6^r(r!)^2}{(2r+1)!}.
$$
Indeed the $2r$ first-plane momenta saturate the $4r$ powers available in those coordinates. Polarization of the binary quadratic discriminant gives the formula, with $r!$ surviving pairings on repeated coordinate axes. At $r=1$ the determinant square gives it directly.

With four external vectors on the left the potential current is
$$
 L_A\det(u_A)\big((e_4)-w_A\big).
$$
Viewed in the right frame its tangent component is $L_A\det(u_A)(w_{A^c}-w_A)$. With two vectors on the left the current is tangent and the right side would have six tangent vectors, hence vanishes. All other vector counts on the left are excluded by the same one-exception formulas. Thus for $r=1,2,3$ sum
$$
 (-1)^{\sum_{i\in I}i}\det(u_I)
       \det(w_{A^c}-w_A,u_{I^c})L_A L_{A^c}
$$
over the four-element vector subset $I$ of the seven positions numbered from zero and the $2r-2$ ordinary forms completing $A$. Here $I^c$ is the ordered complement among vector positions. The sign moves the four chosen odd vectors to the front. The two orders of the potential derivative are already covered, including the half in the equal-order sewing. The three sums are
$$
 \frac{212976}{5},\qquad \frac{1022112}{25},\qquad
 \frac{57456}{5},\qquad
 1024\cdot24^3\pi^{10}R_4=\frac{2374272}{25}.
$$
The [integer replay](fullrank.py) checks each of the 156 two-plus-two assignments against the [original three-form columns](../../third-order/constant-forms/ward.json). The [table convention](../../third-order/constant-forms/ward.md) gives $K=-P$ at unit coupling and canonical sign. For every assignment all five components of the left current agree, as does the right response on $(e_4)-w_A$ before multiplication by the left determinant. Their contracted sum gives $1022112/25$.

## Independent evaluation of the lifted differential

Keep the same four triples, the first three carrying their Hamiltonian vectors. Write $A(W)$ for the scaled eleven-input response with seven separately balanced first-plane momenta $W=(p_0,\ldots,p_6)$. The first three carry Hamiltonian vectors, ordered before the three second-plane vectors. The remaining slots carry ordinary forms.

The determinant exponent is six, giving first-plane degree $2\cdot6+2\cdot3=18$. The minimum is $3\cdot3+4\cdot2=17$. Write $V_i$ for the binary forms of degree $i$. Before balance the degree-eighteen representations are
$$
 \Lambda^2 V_3\otimes V_4\otimes\mathrm{Sym}^4 V_2,
 \qquad
 \Lambda^3 V_3\otimes V_3\otimes\mathrm{Sym}^3 V_2.
$$
Their scalar multiplicities are four and two, since $\Lambda^2 V_3=V_4\oplus V_0$, $\Lambda^3 V_3=V_3$ and $\mathrm{Sym}^i V_2=V_{2i}\oplus V_{2i-4}\oplus\cdots$. Balance removes one scalar. In fact the minimum-degree representation $\Lambda^3 V_3\otimes\mathrm{Sym}^4 V_2$ contains one $V_1$, and there is no degree-sixteen term. The [total momentum argument](README.md#ward-equations-on-the-restricted-interaction) applies to seven single-slot ideals, cubed at the vectors and squared elsewhere, and two balance equations.

For $P$ take $W$ followed by the four $k_j$, embedded in their respective planes. Let $D$ be the determinant of the first three triples, here one. Apply the same constant-form equation with just the first two first-plane Hamiltonians, leaving five first-plane ordinary forms. With the newly inserted vector first it reads
$$
 \sum_{\substack{2\le i\le6\\\text{ordinary first-plane slots}}}
 A(p_i,p_0,p_1,p_2,\ldots,\widehat p_i,\ldots,p_6)
 =-D[p_0,p_1] L_{11}(P).
$$
Indeed the three high replacements contribute $-h_j$ times the ordered determinant of the two remaining $k$'s with cofactor sign $(-1)^j$. Here $L_{11}$ uses the [signed eleven-input coefficients](eleventh.json), including the minus sign on the genus-four scalar.

In [the replay](fullrank.py) each consecutive pair of digits in a word in `WORDS` represents the area of the two indexed momenta. Multiply these factors and sum over permutations of the first three slots with sign and of the last four without sign, with no factorial divisor. On the five balanced lists `ROWS` the insertion matrix has determinant
$$
 1177752556645868013355008.
$$
This proves the five words are a basis and the Ward equation fixes their coefficients. In order these are
$$
 \left(-\frac{6168}{25},-\frac{49404}{175},-\frac{6172}{35},
       -\frac{12344}{35},-\frac{12344}{105}\right).
$$

For the differential on the twelve test waves all cross-plane fusions vanish and ordinary forms wedge to zero. Fusing two high waves leaves only three balanced high momenta, so the total rank is at most four. The eleven-input response there has five form waves and needs six normal covectors, hence vanishes. Among the first eight momenta $x_i$ in test order, fusing vectors $i<j$ gives $(-1)^{i+j-1}[x_i,x_j]$ with the new vector first. Fusing vector $i$ with ordinary form $j$ gives $(-1)^i[x_i,x_j]$ with the new ordinary form last. The resulting row and its product with the coefficient column are
$$
 (-96,-1152,-96,552,648),\qquad QC=\frac{2374272}{25}.
$$
With Python, python-flint and Clang run `python3 -IB fullrank.py | cmp - fullrank.log`.
