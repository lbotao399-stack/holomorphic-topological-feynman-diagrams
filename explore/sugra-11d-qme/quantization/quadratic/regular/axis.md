# A seven-ghost test for the scalar equation at order seven

Assume the [two Bianchi equations](bianchi.md) and their hypotheses, including the vanishing of the degree-five coefficient after setting aside the two closed frame generators. Take the kernel of the regular fifth-interaction class. The remaining scalar output is determined by **one rational linear functional on ordinary quintics of total Taylor order eighteen in a single spatial variable**. More precisely, for the joint positive-level class of (3) there, vanishing of the functional below implies the class is zero, hence the whole scalar output is zero. This concerns the positive-level class after the indicated choices. It does not show that a physical source attains any nonzero value, or that the initial fifth-interaction class is zero.

## The restriction

In (3) take the coefficient $C_6$ of exterior count six at $T=11$. Use the normalization in which multiplication by $U=\beta\cdot\beta$ lowers radial level by one. Take level two and retain only
$$
 a_j=A_{0,j}\quad (0\le j\le2),\qquad
 d_j=D_{0,j}\quad (0\le j\le3),\qquad
 H(y)=\sum_{r\ge1}Y_r y^r,\quad Y_r=Y_{0,r}.
$$
Thus $a_0,d_0$ are the two scalar translations and $f=Y_1$. Use the orientation $a_0a_1a_2d_0d_1d_2d_3$. This test has no spatial $z$ dependence. In the [rotation lift](rotation.md) at $U=0$ its independent vector data at $y=0$ are the polynomials $a_0+a_1 q+a_2q^2$ and $d_0+d_1q+d_2q^2+d_3q^3$ in the transverse quadratic $q$.

At the count-one increment this is a chain projection before translation normalization. The initial weight is the first of the two weights, so there is no incoming first Hamiltonian variation. Every positive power of $U$ disappears on this projection. In (4) of the rotation lift the only source of such a power is a $z$ derivative, and the same holds for (6) there. For the constant power use the [scalar differential](../../odd/regular.md#the-scalar-differential). The surviving equations are
$$
 \begin{aligned}
 Q a_j &=-(j+1)d_0 f a_{j+1},&
 Q d_j &=-(j+3/2)d_0 f d_{j+1},\\
 Q H&=d_0 f-\sum_{j=0}^3 c_jd_j H^j H_y,&
 c_j&=\frac{(2j+1)!}{4^j(j!)^2},
 \end{aligned}                                                    \tag{1}
$$
where $a_3=d_4=0$. Indeed the $A$ action on $H$ uses a $z$ derivative. For the $D$ action use the coefficient of $\partial_y H^{j+1}$ in the [potential formula](pairs.md#a-coefficient-formula-for-the-nonlinear-action). In the vector brackets only the $D_{0,0}$ terms remain. They replace the coefficient at $j$ by one at $j+1$, so the equations on the omitted generators vanish identically. The torus curvature is zero on this restriction. These facts also show that projecting a boundary from any higher radial level gives zero.

## Forgetting the last scalar support

Let $g$ be the resulting six-ghost coefficient with negative powers of $f$. Its differential vanishes modulo nonnegative powers, by the first equation of (3) of the Bianchi calculation at positive levels. Lift $g$ to a Laurent polynomial $\widetilde g$ and take the top exterior coefficient of
$$
                         Q\widetilde g .
$$
It is an ordinary polynomial. Its class modulo ordinary boundaries is independent of the lift and is unchanged by any Laurent boundary. Equivalently use the nonnegative part of $Q\widetilde g$ in this test even on an arbitrary six-ghost input. For a Laurent cocycle this is the map forgetting support at $f=0$ in the one-coordinate localization sequence, up to the common orientation.

The result is a quintic in the $Y_r$ of total Taylor order eighteen. In fact the [first-index equation](pairs.md#weight-bounds-and-filtrations) at $(T,n,h)=(11,6,-7)$ gives $V=3-b$. Thus the retained terms have three $D$ letters and all three $a$ letters. Their signed form order is $17$ and the sum of exterior second indices minus signed form length is $4$. In passing to the top coefficient the form order increases by one, and the exterior second indices sum to $9$.

Write $L_j$ for the ordinary derivation on polynomials defined by
$$
               L_j Y_r=(r+1)[y^{r+1}]H^{j+1}.
$$
The ordinary boundary space in the top coefficient is spanned by
$$
 \big(L_j-2\mathbf1_{j=1} f\big)G,
 \qquad 0\le j\le3,\quad
       \deg_Y G=5-j,\quad \operatorname{ord}_y G=17.               \tag{2}
$$
Here $\operatorname{ord}_y$ is the sum of Taylor indices in a monomial. To see (2) omit $d_j$ from the orientation in a six-ghost primitive. Differentiating $G$ supplies $(-1)^jc_j L_jG/(j+1)$. Differentiating $d_0$ supplies $3fG/2$ precisely when $j=1$. All other ghost terms repeat a generator or miss an $a$ letter. The relative factor in (2) follows since $c_1=3/2$.

There are $57$ quintics and $118$ relations of rank $54$ over the rationals. Define the functional $\ell$ by annihilating (2) and taking the three values
$$
 \ell(Y_1^2Y_2Y_6Y_8)=-7,\qquad
 \ell(Y_1^2Y_3^2Y_{10})=4,\qquad
 \ell(Y_1Y_2Y_3^2Y_9)=1 .                                     \tag{3}
$$
These values fix a unique functional by [rational elimination](axis.py). They choose a detecting functional from the three-dimensional dual quotient. The test is $\ell$ applied to the preceding top coefficient.

## Normalized evaluation and rank

This functional descends through both [translation quotients](pairs.md#the-two-quotients). It kills eliminated inputs without $a_0$ since (1) cannot produce it. On a six-ghost input containing $a_0$ but omitting $d_0$, all six other ghosts must occur. The shift terms in (1) repeat a ghost or lose $a_0$. The $d_0$ term acting on the forms has no positive power of $f$ in any $QY_r$ and cannot cancel a pole. Thus this input gives zero too. The boundaries of the eliminated inputs already pair to zero by $Q^2=0$ and (2).

The only normalized words needed, in the order of the translation quotient, are
$$
 a_0 d_0 f^{-p} a_1 a_2 d_i d_k G,\qquad
 1\le i<k\le3,\quad j=6-i-k,
 \qquad \deg_Y G=i+k-1+p,\quad \operatorname{ord}_y G=17+p.
$$
Here $p\ge1$, and every index in $G$ is at least two for $p=1$, at least three for $p>1$. With $[\,]_{\ge0}$ denoting ordinary powers of $f$, evaluate a word by
$$
 \ell\left(
 \left[\frac{(-1)^jc_j}{j+1} f^{-p} L_jG
       +\frac32(p+1)\mathbf1_{j=1}\,f^{1-p} G\right]_{\ge0}
       \right).                                                \tag{4}
$$
The additional $p$ comes from differentiating the pole. Moving $d_0$ past $a_1a_2$ gives positive sign. There are $91$ words and $85$ nonzero entries, all regular at the prime $251$.

Append (4) as one further outgoing row in the [joint positive-level calculation](bianchi.md#the-last-rank). The original incoming matrix still maps to the kernel over the rationals by the chain argument. The [rank replay](axis.log) gives
$$
    \operatorname{rank}_{\rm in}\ge159472,\qquad
    \operatorname{rank}_{\rm out,aug}\ge265980,\qquad
    425452-159472-265980=0 .
$$
The incoming bound is the unchanged [Bianchi rank](test_bianchi.log). The [additional row](axis.cpp) is placed after all diagonal blocks, with no selected diagonal pivot, then treated as an actual column in the outgoing transpose. Thus the same triangular rank proof applies. In particular vanishing of (4) kills the entire joint class over characteristic zero, without inferring that any unaugmented cohomology class survives there. Run `bash axis.sh | cmp - axis.log` in this directory.
