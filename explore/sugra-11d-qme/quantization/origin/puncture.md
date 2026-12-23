# A uniform degree bound off the constant-form origin

Use the [absolute jet complex](../../curvature-coupling/second-order/README.md) at unit coupling, including translations and linear fields. Let $f=F_0$ be the constant Taylor coefficient of the closed two-form $F$. Write $H^\bullet_{f\ne0}$ for cohomology of the alternating Čech total complex on its ten coordinate charts. Write $L$ for the all-negative [Laurent row](../../curvature-coupling/second-order/README.md#2-cohomology-at-the-origin), with ordinary degree before the support shift. At every principal weight $P$,
$$
 H^d_{f\ne0}(E(5|10))_P=0\quad(d\ge22),\qquad
 H^{d-10}(L)_P\xrightarrow{\ \cong\ }H^d(E(5|10))_P\quad(d\ge23).
$$
At order $k\ge7$ put $T=2k-3$. The [strict obstruction](../../curvature-coupling/third-order/constant-forms/tower/translation.md) at integrated degree $2k+4$ and weight $10k-5$ therefore lies canonically in
$$
 H^{T+12}(E(5|10))_{5T}\cong H^{T+2}(L)_{5T}.
$$
The latter group still needs to be computed. The comparison uses the full differential and allows arbitrary signed form counts on charts. A prescribed lower bound on a primitive needs a separate [support comparison](../../curvature-coupling/fourth-order/affine/origin.md).

## A global moving frame calculation

In fixed volume coordinates $Z$ the odd divergence-free field $X$ and even closed form $F$ have differential
$$
 QX=-X\cdot\partial X+(F\wedge F)^\sharp/2,\qquad QF=-\mathcal L_X F .
$$
Here $\sharp$ takes a four-form to the vector contracting the volume to that form. The [Koszul and linear comparison](../../curvature-coupling/second-order/README.md#1-puncture-the-ten-dimensional-space-of-constant-two-forms) on each chart leaves the rank-two orbit $U$ of nonzero decomposable forms and the full planar Hamiltonian algebra. The simple moving-frame substitution on one chart need not agree across transverse frame changes. We give a comparison that does.

Over $U$ adjoin a choice of a plane complementary to $\ker f$. The resulting space $U'=SL_5/(SL_2\times SL_3)$ is locally the product of $U$ with affine six-space. Use a volume frame $g$ carrying $dp\wedge dq$ to $f$, with the first block the chosen plane and the second block the kernel. Write $(p,q,z)=g^{-1}Z$ with $z$ a normal three-vector, $\nu_3$ the normal volume, and use block labels $P,N$ for plane and normal. With $d$ the base de Rham differential and a superscript $0$ denoting traceless part, put
$$
 \theta=g^{-1}dg,\qquad A=-\theta_{NN}^{0},\qquad
 C=dA-A^2=(\theta_{NP}\theta_{PN})^0 .
$$
Products of matrix-valued forms include exterior multiplication. The last equality uses $d\theta=-\theta^2$ and the vanishing trace of the square of an odd matrix.

Let $x$ be the universal odd Hamiltonian field on the plane, including constant and linear vectors. On each split chart use the sum of the de Rham and planar Chevalley–Eilenberg differentials. Substitute
$$
 \begin{aligned}
 X(Z)&=(dg)g^{-1}Z+g\big(x(p,q),Az\big),\\
 F(Z)&=(g^{-1})^*\big(dp\wedge dq+\iota_{Cz}\nu_3\big).
 \end{aligned}                                                    \tag{1}
$$
The pullback here acts on spatial forms. Before transport by $g$, the spatial divergence of $Az$ and the spatial exterior derivative of $\iota_{Cz}\nu_3$ vanish since $A,C$ are traceless. The square of the normal two-form vanishes in three dimensions. Its cross term with $dp\wedge dq$ gives precisely $Cz$ in $QX$. The two normal equations are
$$
 dA=A^2+C,\qquad
 dC=AC-CA,\qquad
 -\mathcal L_{Az}\iota_{Cz}\nu_3=\iota_{(AC-CA)z}\nu_3 .
$$
The first sign follows from $-(Az)\cdot\partial(Az)=A^2z$ for odd entries. The plane and normal terms commute. The moving-frame term in (1) implements transport since $d((dg)g^{-1})=((dg)g^{-1})^2$. This proves the chain identity.

For a frame change $g\mapsto g\,\operatorname{diag}(a,b)$ with $a\in SL_2$, $b\in SL_3$, one has
$$
 A\mapsto b^{-1}Ab-b^{-1}db,\qquad
 C\mapsto b^{-1}Cb,\qquad
 x(y)\mapsto a^{-1}x(ay)-a^{-1}(da)y ,
$$
where $y=(p,q)$. The last formula identifies the local planar complexes by chain maps satisfying the cocycle identity. Thus (1) is a single map of Čech complexes over the original cover.

To see that it is a quasi-isomorphism, choose an old frame $g_0(f)$ over a chart of $U$. A complement is the graph of a three-by-two matrix $M$ in that frame. Use the frame
$$
 g_t=g_0\begin{pmatrix}1&0\\tM&1\end{pmatrix}
$$
on the product with the affine $t$-line. For this homotopy take $A_t=tA$, with $A$ computed at $g_1$, and $C_t=dA_t-A_t^2$, including $dt$ in $d$. The chain identity above holds for every traceless connection, so these formulas give a polynomial de Rham homotopy. The source denominators pull back to functions of $f$ alone. At $t=0$ this is the old chart comparison followed by affine de Rham pullback, a quasi-isomorphism by polynomial contraction in $M$. At $t=1$ it is (1). This applies on all chart intersections. Taking the finite Čech totalization gives the claim. One may forget principal weight during the homotopy. The old local comparison is finite in each auxiliary degree and all polynomial expressions are finite sums of homogeneous terms. An unrestricted primitive for a homogeneous source can be projected back in the original Čech complex.

## Degrees after descent

Use auxiliary degree equal to ordinary degree plus principal weight. Give functions of $g$ auxiliary degree zero, count each de Rham or Čech degree once and give each order-$j$ planar letter auxiliary degree $2j-1$. This makes (1) homogeneous, since $X_1$ and $F_1$ have auxiliary degrees one and two. There are only two negative-degree planar letters, both exterior. The filtrations below are bounded in each total auxiliary degree.

Filter the glued target by de Rham degree plus Čech degree. The first cohomology is planar Chevalley–Eilenberg cohomology tensored with base forms on chart intersections. In a transition, the term $-a^{-1}da$ raises the filtration on the planar letters. The remaining $SL_2$ action is trivial on planar cohomology, by the Cartan identity with insertion of the linear planar fields and connectedness. Hence the coefficient space is constant. Locally the next differential is the sum of the ordinary Čech and de Rham differentials, since the planar cocycles can be chosen constant in each frame. This gives the page
$$
 H^a_{\rm dR}(U')\otimes H^n(\text{planar Hamiltonian fields}),
$$
where $n$ counts planar letters. The first factor equals $H^a_{\rm dR}(U)$ by affine contraction on the chart intersections. The rank-two orbit is the complement of the zero section of the tautological determinant line over $\mathrm{Gr}(2,5)$. The projective base has complex dimension six and the fibre $\mathbb C^\times$ has de Rham cohomology in degrees zero and one. Thus $a\le13$ by the bundle spectral sequence.

On the sixth-root cover of the principal scaling torus use the right frame action
$$
 g\longmapsto g\,\operatorname{diag}(t^{1/2}I_2,t^{-1/3}I_3).
$$
It rescales $f$ by $t^{-1}$ and fixes the chosen complement. The first form jet in (1) scales by $t$, since $C$ is unchanged and there are three normal covectors. In $g\,x_j(g^{-1}Z)$ the frame contributes $t^{(1-j)/2}$, so $X_j$ has its required weight $2j-2$ precisely when $x_j$ has weight $5(j-1)/2$. This right action commutes with block changes of frame. It acts trivially on base de Rham cohomology by the Euler contraction identity. Locally one can compare the scaled split frame with the chosen one by a block change, which acts trivially on the planar cohomology. Thus these are the weights on the displayed page. Restricting the comparison to a character is exact by the weight decomposition on algebraic forms and polynomial jets.

Subtract principal weight from total auxiliary degree on this page. Each planar jet contributes $2j-1-5(j-1)/2=1-(j-1)/2$. In particular at weight $5T$ one has $d=a+n-T$. The order-$j$ planar fields are binary Hamiltonians of degree $j+1$ and dimension $j+2$. All planar letters are exterior and only orders zero, one and two have positive contribution. Consequently
$$
 d\le13+2\cdot\frac32+3\cdot1+4\cdot\frac12=21.
$$
No later page can exceed this bound. For support at $f=0$, the augmented localization complex has only the all-negative Laurent row in support degree ten, by taking Čech cohomology first. The support long exact sequence gives the claimed isomorphism since the puncture vanishes in both degrees $d-1,d$.

## Restriction at lower degrees

For integer $T\ge7$ the map
$$
 H^\bullet(E(5|10))_{5T}\longrightarrow H^\bullet_{f\ne0}(E(5|10))_{5T}
$$
is zero in every degree. For $T=1,3,5$ the target itself vanishes by the planar calculations at weights [five](../../curvature-coupling/second-order/README.md), [fifteen](../../curvature-coupling/third-order/uniqueness/README.md) and [twenty-five](../../curvature-coupling/third-order/uniqueness/weight25/README.md). Thus for every $k\ge2$ the physical obstruction comes from the origin.

A polynomial class has an $SL_5$-invariant representative. Linear fields act by commutators of $Q$ with insertion and each fixed ordinary degree and weight is finite dimensional. Take a component with $w$ form letters. The order-$j$ vector and two-form slots have respectively $j-1$ and $j+2$ more covariant than contravariant indices, and principal weights $2j-2$ and $2j-1$. Thus the total excess is $5(T+w)/2$. Invariance under the block torus $\operatorname{diag}(s^3 I_2,s^{-2}I_3)$ forces the normal excess to be $3(T+w)/2$.

By invariance evaluate (1) in its moving frame. The constant form, all planar fields and both diagonal matrix blocks have zero normal excess. The two off-diagonal blocks $\theta_{PN},\theta_{NP}$ have excess $1,-1$, respectively. Each nonzero first form jet $\iota_{Cz}\nu_3$ has excess three. Higher form jets vanish. Count the occurrences of $\theta_{PN}$ as vector slots by $a$ and the first form jets by $b$. The six odd entries of $\theta_{PN}$ occur also once in each term of $C$. Therefore
$$
 \frac{3(T+w)}2\le a+3b,\qquad a+b\le6,\qquad b\le w,
 \qquad 3T\le2a+3b\le18.
$$
For $T\ge7$ the image of the representative is identically zero on every chart in the glued target. This proves the restriction assertion. The conclusion concerns the image of polynomial classes. The punctured complex can have additional classes.
