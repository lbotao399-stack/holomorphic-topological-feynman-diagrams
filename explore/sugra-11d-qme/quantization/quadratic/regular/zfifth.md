# A three-derivative test for the fifth input on the regular frame

Under the [Bianchi hypotheses](bianchi.md), the first regular quotient class $[A]$ vanishes if and only if one rational number vanishes. It can be read from a **relative** cochain, using only ordinary polynomials in the last scalar constant $f$, seven exterior letters and total spatial $z$ derivative order at most three. Together with the [axis test](axis.md) this gives two successive scalar evaluations. The construction does not evaluate the physical interactions.

## Passing to the relative fifth equation

At $T=7$ use the representative $e_3 U$ of $A$ from the [first input calculation](bianchi.md#transfer-and-the-fifth-input). The radial cocycle $U$ starts at exterior count six. In the [relative frame](radial.md) multiplication by $s=\operatorname{tr}_3(\beta^2)$ obeys $s v_m=v_{m-1}$ for $m>0$ and $s v_0=0$. As in the [rotation calculation](rotation.md) take the basis $(-2)^m v_m$, so $\beta\cdot\beta=-s/2$ lowers the level with coefficient one.

The connecting class of $A$ in the relative complex is represented by
$$
      Q(e_3 U)=(s+8\Omega_s^2)U .
$$
Before support this connecting class is the [fifth defect](../../fifth.md) $-R_5/c$ with $c=14\,155\,776\pi^{10}$. The supported class here uses the same lift as the Bianchi equations. No independence of an arbitrary choice of supported lift of $R_5$ is needed.

At count six only $sU_6$ contributes, since the curvature starts at count two. Thus divide the count-six relative term by $-2$ and call the resulting polar coefficient $g$. Equivalently project $U_6$ away from level zero and shift $m\ge1$ to $r=m-1$. This is a chain projection at exterior increment one, since every positive power of the squared rotation curvature lowers the level. Write $d$ for this increment on the shifted levels, including the [rotation terms](rotation.md#the-vector-bracket-and-the-rotation-axis).

The relative calculation may use any representative of the same connecting class starting at six. Indeed a primitive for the difference can first have count one or five. At one its leading differential must vanish. The normalized count-one space is empty by the [index equations](pairs.md#weight-bounds-and-filtrations), since $V=-b-2r$ and the first prefix requires $V\ge1$. Remove this part by a full boundary, starting at highest level and descending. The count-six difference is now a $d$ boundary. This also proves independence from a change of the quotient representative.

## The ordinary polynomial

Before the [two translation quotients](pairs.md), lift $g$ to a Laurent polynomial $\widetilde g$ in $f=Y_{0,1}$. Take the level-zero term of the ordinary seven-ghost polynomial
$$
                         d\widetilde g .
$$
It is regular in $f$ since $dg=0$ in the polar quotient. The test below kills the ordinary differential of every change of lift, including those at higher levels. It therefore also kills every polar boundary, by $d^2=0$. Only this one scalar support is forgotten.

For the six inputs and seven outputs use $h=3-n-4r$ in the index equations, with $n$ the exterior count and $b$ the number of $D$ letters. Here $V$ counts first indices, $W_0$ is the sum of form second indices, $L$ counts form factors, and inverse powers contribute negatively. The equations reduce to
$$
 V=n-1-b-2r,\qquad W_0=8+b+2r,\qquad
 \sum_{\mathrm{exterior\ letters}} j=L+3-r .
$$
Retain $V\le3$ and $L-r\le6$. Terms outside these bounds cannot reach a retained target. In fact the increment of $V$ under a term lowering the level by $k$ is $1+2k-\Delta b$. A form replacement adds at most one $D$. A vector replacement adds at most one except for the two-$D$ term with $k=1$. Thus $V$ never decreases. The exterior second-index sum also never decreases, by the vector bracket and the nonnegative index of the new vector in a form variation. Consequently $L-r$ never decreases.

At level zero in the seven-ghost coefficient retain only words whose individual first indices satisfy
$$
          i(A)\le3,\qquad i(D)\le1,\qquad i(Y)\le2.
$$
These last three cuts specify the support of a **functional**, with all incoming relations imposed. They need not specify a subcomplex. Write $\ell$ for the functional determined as follows, zero on all omitted coordinates. With increasing letter order $A,D,Y$ and lexicographic index order, give the word
$$
 A_{0,0} A_{0,1} A_{0,2} A_{0,3}
 D_{0,0} D_{0,1} D_{0,2}
 f Y_{0,2}Y_{0,3}^2Y_{1,1}Y_{2,1}
$$
value one. Set $\ell d=0$ on all ordinary six-ghost inputs. To specify one solution, clear denominators in each relation, use the [sparse pivots](pivot.hpp) modulo $251$ in the [enumerated order](zfifth.py) and assign zero to every other free coordinate. The prescribed word is free. On the pivot coordinates the selected square minor is invertible over the rationals. The [solve](zfifth.cpp) lifts the relations through one hundred digits in base $251$ and reconstructs rational candidates. The script verifies every relation over the rationals and that all denominators are units at $251$. The counts are
$$
 \begin{array}{c|r}
 \text{ordinary six-ghost inputs}&34096\\
 \text{seven-ghost words in the two bounds}&16576\\
 \text{retained coordinates}&13710\\
 \text{nonzero rational coefficients}&7379 .
 \end{array}
$$
The squared-curvature powers through two suffice by $V\ge0$ on the input. The tested number is $\ell(d\widetilde g)$. In particular no derivative of a negative power of $f$ can be discarded before taking the ordinary part.

## The two ranks

For evaluation on the normalized six-ghost matrix, start on raw polar words with the row $\ell$ applied to the ordinary part of their differential. The row kills boundaries by the preceding argument. Add a linear combination of outgoing polar rows so it vanishes on the two sets of omitted inputs in the [translation quotients](pairs.md#the-two-quotients). Use the pivots $xF_{p+1}lH$ for inputs without $x$, and $xyF_{p+1}tG$ for $xF_pG$ without $y,l$. Here $x=A_{0,0},y=D_{0,0},F_p=f^{-p},l=Y_{1,1},t=Y_{0,2}$. At fixed level the leading coefficients are $p,-2p$ in prefix order, with the first set of pivots taken first. The other terms reduce by pole order or by descending level, as in the [radial substitutions](rotation.md#the-two-translation-quotients-at-nonzero-curvature). This gives the same value on cycles and annihilates all discarded boundaries. The calculation needs only the reduction modulo $251$ of this rational operation.

For raw polar words with $p>0$, the $L+p$ remaining forms each cost at least two summed indices. If $v$ is the unused first-index sum after the exterior letters, then $2L+p\le v+W_0\le n+7$. This gives the finite polar ranges in the enumeration. At seven ghosts $r=3$ would require all seven exterior letters of type $A$ and first index zero, whose second indices already sum to at least $21$. This is excluded by $L\le6$. At six ghosts $L\ge0$ also follows by enumerating the distinct exterior letters. In particular a form replacement contributing to a polar or retained ordinary target needs at most seven form factors. The raw $10566$ inputs include $1893$ omitted inputs and leave $3664$ normalized words after the paired outputs are removed. The row has $2942$ nonzero entries modulo $251$ and kills every normalized incoming column.

Append this row to the outgoing matrix first on the positive levels alone and then on the joint $T=7,9$ complex of the [first variation](insertion.md#the-two-weight-matrix). The projection from the latter to positive levels at the first weight is a chain map. In the joint run retain the [incoming bound](test_insertion.log) and place the new row after the last ordinary block. The [replay](zfifth.log) gives
$$
 \begin{aligned}
 3664-2224-1440&=0,\\
 306831-132273-174558&=0 .
 \end{aligned}
$$
The second equality shows that vanishing of the number makes the joint count-six input exact. Hence $[A]=0$ by [exactness above count six](bianchi.md#transfer-and-the-fifth-input). The converse follows from the connecting class. A positive excess in an unaugmented matrix is not used to assert a nonzero class.

Run `bash zfifth.sh | cmp - zfifth.log` in this directory.
