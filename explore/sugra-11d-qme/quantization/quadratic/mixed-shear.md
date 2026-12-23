# Two affine opens and the remaining shear equation

Use the [count-four scalar output](mixed-four.md) $v$ at $T=11$, ordinary degree twenty. Retain both powers of the rotation pole in $\mathcal K=\ker\gamma^2$. The noncube restriction of $[v]$ is given by **one overlap coefficient modulo a shear equation and two restrictions**, as in (2) below. The ordinary two-open cover is insufficient by itself to prove vanishing. In fact the symbol with twenty-five quartic factors has dimension at least $151$ in the corresponding count-four cohomology, before higher differentials. This is a test of the target, with no assertion that the given class reaches it.

## The two restrictions of the actual inputs

For $P_3=ay^3+by^2t+cyt^2+dt^3$ put
$$
 p=3ac-b^2,\qquad q=27ad^2-6bcd+c^3 .
$$
Here $q$ is a cubic polynomial in the parameters, unrelated to the spatial radial coordinate. The noncubes $U$ are covered by $p\ne0$ and $q\ne0$. Indeed
$$
              3a q=(9ad-bc)^2+c^2p .
$$
At $a\ne0$ the two equations $p=q=0$ therefore give the [cube condition](mixed-simple.md#exactness-on-vectors). At $a=0$ they imply $b=c=0$. In particular every quasi-coherent sheaf on $U$ has ordinary cohomology only in degrees zero and one. Neither denominator is shear invariant. The action on coefficients is $S=-b\partial_a-2c\partial_b-3d\partial_c$ with $S p=bc-9ad$ and $S q=3d(c^2-3bd)$.

Here is a cochain formula keeping this action. Write $i=p,q,pq$ for the three localizations. Work first with $\partial_0$ on $\mathcal K$. On each affine choose contraction maps $P_i,I_i,H_i$ onto a two-term complex $M_i^2\to M_i^3$ of scalar coefficients. The superscripts are exterior counts including the two translation residues. Denote its differential by $d_i$. Our convention is
$$
               1-I_iP_i=\partial_0 H_i+H_i\partial_0.              \tag{1}
$$

For the construction, filter by signed degree in the deviations from the homogeneous family, with the cubic parameters and the shear ghost of degree zero. The other exterior letters have degree one. Use the [homogeneous gauge columns](mixed-anchor.md#identification-with-the-horizontal-differential) at $\gamma=0$. First leave out the shear. The two translation columns act on the supported Hessian coordinates. Their common residue leaves the determinant of the two columns with the Hessian as a passive coordinate $h$. All other vector columns act on the higher jets with full rank on $U$, by the same homogeneous gauge calculation. These inclusions of finite free modules at each spatial weight split over the three affine rings since their cokernels are locally free. Keep the complementary commuting variables, the poles of $f,h,\gamma$ and the shear ghost. No choice of a global complement is assumed.

In detail, the part preserving deviation degree is the linear gauge differential just used, together with the shear action, including its brackets on the linear columns. The latter carries one shear ghost. For example translations take the Hessian to derivatives of $P_3$ at this degree, while their variations of $P_3$ involve both a translation ghost and a quartic coefficient. Every term of the differentiated shear ghost has positive deviation degree. For the linear gauge differential use the Laurent de Rham contraction on the two supported pairs and the ordinary polynomial contraction on the remaining pairs. Choose these maps preserving shear-ghost number. They act by the identity on the passive parameters, including $\gamma$. If the maps are $p_0,i_0,h_0$ and $N$ is the rest of the differential, take
$$
 \begin{aligned}
 P_i&=p_0(1+Nh_0)^{-1},& I_i&=(1+h_0N)^{-1}i_0,\\
 H_i&=h_0(1+Nh_0)^{-1},& d_i&=p_0N(1+h_0N)^{-1}i_0 .
 \end{aligned}
$$
These are the [pair elimination identities](mixed-four.md#two-translations-on-all-cubics). Terms preserving deviation degree contain the shear ghost and cannot occur twice consecutively in the series. The other terms increase degree, which is bounded in the adjacent effective weights since the denominators have effective weight zero. One can choose all splittings equivariant for the grading torus and reflection. The construction works on the invariant horizontal complex, where the differential squares to zero. On the linear scalar coefficients $d_i$ is the shear derivative. Its higher terms include the induced changes of coordinates.

On each chart $P_i v=0$ by count, so $H_i v$ is a primitive by (1). Order the overlap difference as first chart minus second. The exact remaining test is
$$
 \boxed{
 P_{pq}(H_p-H_q)v=0\quad\text{in}\quad
 \frac{M_{pq}^3}
 {d_{pq}M_{pq}^2+P_{pq}I_pM_p^3+P_{pq}I_qM_q^3} .
 }                                                               \tag{2}
$$
The two restrictions to the common localization are understood. This follows from the exact sequence of the two opens since both chart groups in count four vanish. In the two restriction maps it is essential to lift before projecting to the chosen overlap coordinates.

Equivalently, take $Y=u_7+\epsilon u_9+\epsilon^2u_{11}$ from the [joint equations](mixed-four.md). Use the same maps on the full rotation Laurent row for $\partial=\partial_0+\epsilon\partial_1+\epsilon^2\partial_2$ modulo $\epsilon^3$, now filtering first by $\epsilon$. These maps restrict to the previous ones at $\epsilon=0$ on $\mathcal K$. Multiplication by $\gamma^2$ commutes with the contraction because the rotation curvature is closed. In this notation the exact overlap representative in (2) is the $\epsilon^2$ coefficient of
$$
     P_{pq}I_qP_qY-P_{pq}I_pP_pY
             -d_{pq}P_{pq}(H_p-H_q)Y .                            \tag{3}
$$
Indeed by (1) with $\partial$ this is $P_{pq}(H_p-H_q)\partial Y$ before coefficient extraction, and $\partial Y=\epsilon^2 v$. In particular the terms at the two lower orders in (3) vanish together. The individual terms at order two need not belong to $\mathcal K$.

## A surviving symbol before the nonlinear corrections

Take the linear gauge differential and shear at fixed deviation degree. Write $H_4=\sum_{i=0}^4 Y_i y^i t^{4-i}$, where the sum runs over the five quartic monomials. On each affine the linear functions in the $Y_i$ surviving the gauge columns form a bundle $E$ of rank two. The three columns to annihilate, ordered by increasing $y$ power, are
$$
 \begin{pmatrix}
 0&7d&4c&b&-2a\\
 0&0&3d&2c&b\\
 c^2-3bd&2bc-18ad&3b^2-6ac&6ab&9a^2
 \end{pmatrix}.
$$
These are the variations by $H_{0,1},T_{0,2},V_1$ up to signs from the [binary action](mixed-anchor.md#normalization-and-the-binary-anchor). Use $SY_i=-(5-i)Y_{i-1}$ with the absent term zero. For this calculation write $u,v',w$ for the following three rows acting on the $Y_i$:
$$
\begin{aligned}
 u={}&(180ad-48bc,-9bd+24c^2,-42cd,63d^2,0),\\
 w={}&(-96a^2c+60ab^2,-12abc-3b^3,8ac^2+2b^2c,\\
    &\hspace{38mm}-12acd+21b^2d-8bc^2,16c^3-48bcd),\\
 v'={}&Sw .
\end{aligned}
$$
The three identities are
$$
      Su=0,\qquad Sv'=-4bu,\qquad 3dw+cv'-b^2u=0 .                \tag{4}
$$
They generate $E$ with just the indicated relation. Indeed the nine pairings with the three gauge columns vanish and the three pairs of rows $(u,v'),(u,w),(v',w)$ have minors equal respectively to $-144d,48c,48b^2$ times the signed complementary gauge minors. On $U$ the gauge matrix has rank three and $b,c,d$ cannot vanish together.

Give the cubic coefficients degree one, with $Y_i$ degree zero for this polynomial grading. Use the [shear weight](mixed-one.md#the-shear-character) $\omega$, so $\omega(Y_i)=2i-4$. Let $M$ be the free sheaf on $u,v',w$ prior to (4)'s relation, retaining the displayed shear action. Its generators have (degree, weight) equal to $(2,-4),(3,-1),(3,1)$. The relation has $(4,-2)$ and is killed by $S$ in the free sheaf.

Take the scalar word with the two translation residues, $f^{-1}h^{-1}\gamma^{-1}$, one shear dual, one Čech degree and twenty-five quartic factors. Its coefficient in $\operatorname{Sym}^{25}E$ needs cubic degree $-25$ and weight $-5$. To check the numbers, the [letter table](mixed-four.md#the-letters-before-fixing-a-cubic) at $T=11$ and degree $19$ after removing the Čech degree gives $(E_{\rm eff},e,m)=(53,47,0)$. The two translation residues together contribute $(-6,-2,0)$ since the paired Hessian coordinates divided by a cubic have weights $(-2,-2)$ in the first two gradings. The passive poles give $(12,0,6)$ and the shear dual $(-3,-1,4)$. The remaining $(50,50,-10)$ gives the stated degree and weight on the twenty-five quartics with cubic coefficients. The reflection condition follows from the count congruence.

Thus on this symbol the group in (2) is the cokernel
$$
 S:\ H^1(U,\operatorname{Sym}^{25}E)_{-25,-3}
        \longrightarrow H^1(U,\operatorname{Sym}^{25}E)_{-25,-5}.
                                                                    \tag{5}
$$
Indeed the only two remaining degrees are ordinary Čech degree one and the shear ghost. The linear gauge quotient has no higher pair cohomology on either chart or the overlap, and its scalar transition is the intrinsic bundle transition. In particular no other polynomial profile is mixed into (5) at this step.

## Character computation

Write $V_l=\operatorname{Sym}^l\mathbb C^2$ for the irreducible string of highest weight $l$. Denote by $b(m,l)$ the multiplicity of $V_l$ in degree $m$ of $H^1(U,\mathcal O)$. The calculation uses the auxiliary binary $SL_2$ on the cubic parameter ring only, with $S$ its lowering operator. The degree-$m$ group is the cohomology of $\mathcal O(m)$ on the complement of the twisted cubic in $\mathbb P^3$, by the nonzero scaling fibre. This complement has the same two homogeneous affine opens. Hence cohomology above degree one is zero.

On the twisted cubic $[x^3:3x^2z:3xz^2:z^3]$ the normal bundle is $\mathcal O_{\mathbb P^1}(5)\otimes V_1$. Indeed the three quadratic equations give a conormal quotient of $\mathcal O(-6)\otimes V_2$. The line of relations is the square of the parameter line by the [translation syzygies](mixed-four.md#two-translations-on-all-cubics). The contraction of the binary doublet with the parameter using the alternating form takes $V_2$ onto $\mathcal O(1)\otimes V_1$ with precisely that line as kernel. Dualizing gives the assertion.

The local cohomology sheaf for support on this smooth curve has only degree two. Its order-$j$ layer for $j\ge0$ is the determinant of the normal bundle times its $j$th symmetric power, with the restriction of $\mathcal O(m)$. This follows by taking the two simple poles and $j$ normal derivatives. Thus this layer is
$$
               \mathcal O_{\mathbb P^1}(3m+5j+10)\otimes V_j .
$$
By the support sequence the degree-two group with support is the desired $H^1$ of the complement and the degree-three group with support is $H^3(\mathbb P^3,\mathcal O(m))$. Consequently $b(m,l)$ is the multiplicity of $V_l$ obtained by the following signed additions.

* Start with $\operatorname{Sym}^{-m-4}V_3$ for $m\le-4$ and zero otherwise, by projective duality.
* At normal order $j$ put $n=3m+5j+10$. Add $V_j\otimes V_n$ for $n\ge0$ and subtract $V_j\otimes V_{-n-2}$ for $n\le-2$. At $n=-1$ add nothing.

The character calculation is finite for every $l$. At large $j$ the lowest constituent has highest weight $3m+4j+10$, which exceeds $l$. The finite-dimensional weight strings are semisimple, and passage to the union of the order filtrations is exact. One can therefore count each multiplicity by this alternating sum.

Let $B(m,l,r)$ be the multiplicity after tensoring with $V_r$, zero for $l<0$. By the binary tensor product rule this sums $b(m,i)$ over constituent labels $i=|l-r|,|l-r|+2,\ldots,l+r$. Filter $\operatorname{Sym}^{25} M$ by the number $j$ of $u$ factors, larger numbers first. The induced action on the other factors is the ordinary string $V_{25-j}$ by (4). Before extensions the cokernel of $S$ counts highest weights, and the kernel counts lowest weights. Thus at the two weights in (5) the respective sums are
$$
 \sum_{j=0}^{25}B(-100+j,4j-5,25-j)=3426,\qquad B(-100,3,25)=35 .
$$
The sum is over the $u$ multiplicities. Only $j=0$ contributes to the kernel. Higher differentials for this two-term calculation can reduce the cokernel by at most $35$.

Finally multiplication by the relation in (4) takes $\operatorname{Sym}^{24}M$ injectively to $\operatorname{Sym}^{25}M$ with cokernel $\operatorname{Sym}^{25}E$ on $U$, since the relation is a subbundle there. Ordinary $H^2$ vanishes, so after $H^1$ this still presents the desired group. Taking the shear cokernel is right exact. The relation can remove at most the sum over its $u$ multiplicities
$$
              \sum_{j=0}^{24} B(-101+j,4j-3,24-j)=3240.
$$
In particular (5) has dimension at least
$$
                         3426-35-3240=151 .
$$
Terms of higher deviation degree can still give incoming boundaries, and (3) constrains the actual projected image. This lower bound concerns only the stated symbol.

Run `python3 -IB mixed-shear.py | cmp - mixed-shear.log` with SymPy for the [polynomial and character checks](mixed-shear.log).
