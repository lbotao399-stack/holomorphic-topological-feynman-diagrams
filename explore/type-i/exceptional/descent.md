# Nonzero exceptional disks above the primary diagonals

Use the [fivefold one-disk operation](../../taxonomy/10d-order-three/exchange/primary/onedisk.md). When the closed rank is five and the level $\ell$ is positive and even, its constant mode is the odd scalar $B_{0,\ell}$ of length $-1-2\ell$. The ordered gauge arity is $6+2\ell$. The following family extends the [exceptional primary solution](top.md). At level two it gives a nonzero ten-gauge coupling. Arbitrary formal coefficients on the higher diagonals need not yield distinct or even nonzero evaluated disks by [finite colour](descendants.md#restriction-at-finite-colour).

For the adjoint representations $V_i$ of the two simple factors, take the trace on $V_1\otimes V_2$ minus $248$ times each of the two individual traces. This is a linear combination of disk operations. On the Lie algebra its degree-$m$ invariant at $m=6+\ell$ is
$$
 P_m(X)=\sum_{\substack{2\le j\le m-2\\ j\ \mathrm{even}}}
   \binom mj \operatorname{Tr}_{V_1}X_1^j\operatorname{Tr}_{V_2}X_2^{m-j}.
$$
Here $X_i$ acts in $V_i$. At $m=8$ and the first [Cartan coordinate](measure.md#two-mixed-experiments) in both factors it is $56\cdot60\cdot30+70\cdot36^2=191520$. This trace can be multiplied by any disk coefficient independently on each such diagonal.

## The ordered disk and its transgression

Use $Q_0 A=A^2$ and holomorphic exterior differentiation $d$. Temporarily totalize coefficient parity and form degree. For a homogeneous expression $x$ let $|x|$ be coefficient parity. Multiply $x,y$ with the extra sign $(-1)^{\deg_{\rm form}(x)|y|}$, writing $\star$ for this product. The total differential and curvature in the formal algebra are
$$
 \begin{aligned}
 D x &= Q_0 x+(-1)^{|x|}dx,\qquad D^2=0,\qquad \mathcal A=-A,\\
 F&=D\mathcal A+\mathcal A\star\mathcal A=dA,\qquad
 F_t=t F-t(1-t)A^2 .
 \end{aligned}
$$
For a homogeneous invariant $U$ of degree $k>0$ use the Chern–Simons transgression with symmetric polarization,
$$
 c_U(t)=k U(\mathcal A,F_t,\ldots,F_t),\qquad
 \operatorname{CS}(U)=\int_0^1 c_U(t)\,dt.
$$
All products here are totalized. Since $F_t$ is the curvature of $t\mathcal A$, the Bianchi identity and invariance give
$$
 D c_U(t)=\frac{d}{dt} U(F_t),\qquad
 D\operatorname{CS}(U)=U(F).
$$

On the constant wave the closed momentum vanishes. With $B_{0,\ell}$ first, take the coefficient $\ell!/(6+2\ell)!$ on each allowed ordered word, including the cyclic denominator. This specifies the sign being tested. Moving the odd closed field past the spectator changes it. Each word after $A$ uses five copies of $dA$ and $\ell$ pairs $A^2$, since each complementary block has even length. In $\operatorname{CS}(\operatorname{Tr}X^m)$ the same words in form degree five have common coefficient
$$
 (-1)^{1+\ell+\binom52}m\int_0^1 t^{m-1}(1-t)^\ell\,dt
                 =-\frac{m!\ell!}{(6+2\ell)!}.
$$
The ten crossings reorder the five one-forms back to coefficient-first products. Thus the disk with the stated sign is
$$
            -\frac1{m!}\int B_{0,\ell}\,\operatorname{CS}(P_m)^{(5)} ,
$$
where the superscript takes form degree. In particular the transgression uses degree $6+\ell$, whereas the number of open fields is $6+2\ell$.

## An explicit primitive

Suppose the invariant is a product $UV$ with both factors of positive degree and $\deg V\ge6$. A two-parameter primitive follows from
$$
 \begin{aligned}
 K_{U,V}&=\int_{0\le s\le t\le1} c_U(s)\star c_V(t)\,ds\,dt,\\
 D K_{U,V}
 &=\int_0^1 \big(U(F_t)c_V(t)+c_U(t)V(F_t)\big)\,dt
                        -\operatorname{CS}(U)V(F)\\
 &=\operatorname{CS}(UV)-\operatorname{CS}(U)V(F).
 \end{aligned}
$$
The minus sign in the Leibniz rule is from the odd total degree of $c_U$. The last product on the right has form degree at least six. In $P_m$ one can always put the larger power in $V$ except at $m=8$, $j=4$. There use $\operatorname{Tr}_{V_i}X_i^4=36a_i^2$, $a_i=\operatorname{Tr}_{V_i}X_i^2/60$, and split off just $a_1$, leaving a degree-six factor. Equality of invariant polynomials gives equality of the polarized transgressions.

Let $K$ be the corresponding sum of $K_{U,V}$ with all coefficients of $P_m$. It has total degree $2m-2$. Taking form degree five gives
$$
 \operatorname{CS}(P_m)^{(5)}=Q_0 K^{(5)}+d K^{(4)},\qquad
 G_\ell=\frac1{m!}\int B_{0,\ell} K^{(5)} .
$$
The gauge variation of $G_\ell$ is the displayed disk modulo total derivatives, with the minus from the odd constant. The $5+2\ell$ gauge fields give length four after including the constant and the five derivatives give weight five.

Use [the integrated marked correction](top.md#the-correction-at-higher-orders) once per constant, in increasing order of $\ell$. This generator has no contractible closed flag. At order one only the gauge cubic acts. Every new term has the new odd constant as an external factor and its square is zero. No term alters the restriction to previous constants. The finite bound in [the relative lifting argument](descendants.md) makes the construction coefficientwise finite. The same proof works for any degree-$m$ invariant expressed as the indicated sum of products. The [primitive adjoint octic](octic/) has a nonzero obstruction at order three.

## A ten-gauge measurement

On each rotation subalgebra choose $T=E_{12}-E_{21}$, $Y=E_{13}-E_{31}$ and $Z=E_{32}-E_{23}$, with $[Y,Z]=T$. The $E_{ij}$ are matrix units. Use $\ell=2$ and the following conserved waves. Subscripts on colours distinguish the factors.

| Slots | Momentum | Colour |
|---|---|---|
| 0 | $-(e^1+e^2+e^3+e^4+e^5)$ | $T_1$ |
| $1\le i\le5$ | $e^i$ | $T_2$ |
| 6 through 9 | zero | $Y_1,Z_1,Y_2,Z_2$ in order |

Take the coordinate covectors $e^i$ in volume order. Choose slot zero as spectator. The five differentiated slots permute freely, since the determinant sign cancels the odd sign. There are $\binom72$ placements of two adjacent pairs among these five letters. The four constant slots antisymmetrize into the two indicated commutators in either order. The mixed trace is
$\operatorname{Tr}_{V_1}T^2\,\operatorname{Tr}_{V_2}T^6=(-60)(-30)=1800$.
Cyclicity gives ten equal spectator contributions. The full polarized coefficient is
$$
                \frac{2!}{10!}\,10\cdot5!\binom72\,2\cdot1800=50 .
$$
In particular exactness of the integrated deformation does not imply that its first disk is zero. This coefficient depends on the disk and sign specified above.

The [independent replay](review/degree5/ten.py) keeps each spectator separately, with all noncommuting orders. Restricting the rotation part of the adjoint to the three axes gives one adjoint triplet, thirteen further triplets from the off-diagonal block and 78 singlets. The spin part gives 64 doublets. The resulting [ten coefficients](review/degree5/ten.log) are all five. The [transgression replay](descent.py) compares the free cyclic differential up to degree twelve and every ordered top word through level ten with [the simplex implementation](../descendant_disk.py). [Exact results](descent.log).
