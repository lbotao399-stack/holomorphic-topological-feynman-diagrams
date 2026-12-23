# Two curves at length six

We give the local three-field tests needed at $\sigma=6$ in the [three-normal calculation](one-depth.md). Use the bidegrees, abbreviations for the three normal coefficients, and column splittings of [the matrix calculation](one-block.md). In particular $c$ in this note denotes $c_0$, of bidegree $(0,2)$.

The two curves supporting $M^3$ away from the tangent centre are the transverse line $a=b=0$ and the cusp curve
$$
                           (a,b,c)=(3s^4,-2s^3,-3s^2).
 \tag{1}
$$
For (1) use $w=1$ and complete the square in $u$. The remaining quartic $a+bv-(v^2+c)^2/4$ has a triple root $s$. Its first two derivatives and value give exactly (1). The original singular point of the tangent cubic is in this chart, so this calculation suffices on the formal slice. Both curves meet $c=0$ only at the origin. After inversion of $c$ they are disjoint, so the localized finite module is the direct sum of its two local parts. At either generic point split all unit columns, then use the ideal of its two transverse parameters and the six mixed variables. The normal direction filtration on the cohomology is finite by the support condition, and the mixed degrees are bounded at fixed $z$ weight. Equivalently one can complete at these points, remove a lowest term by a boundary and repeat, using separatedness of the finite modules.

## A linear calculation with one ordinary test

We record details to allow for the exchanges of the ordinary slot with an exterior letter at another cost. Suppose the first variations of a group of distinct fields use the same independent coordinates $x_i$, with active tests whose differentials are $x_i$ times their field letter. Ordinary tests and fields at a fixed cost have their usual symmetric and alternating products. Work first in the polynomial ring, allowing extra independent variables, then impose the translation relation $B=N\cdot r+2M\cdot t$.

If all assigned slots in this group are fields, multiplication by any $x_i$ is a boundary whenever one field is present. With just one active ordinary test in the group, a repeated assignment to a field already present gives the symmetric relations $x_i u_j+x_j u_i=0$ in that slot. Every product of two $x$'s kills the quotient by interchanging three labels. Another occupied distinct field kills each $x_i$ individually since the repeated exterior letter contributes zero.

If all assignments are distinct and at least two slots belong to the group, write $e_i^r$ for the term with slot $r$ ordinary, with sign chosen so its outgoing image is $x_i$ times the full exterior product. The incoming relations are
$$
                    x_i e_j^s-x_j e_i^r=0,\qquad r\ne s .
$$
They imply $x_i x_j(e_k^s-e_k^r)=0$. For two labels $r,s$, apply the exchange twice to symmetrize the three indices in $x_i x_j e_k^s$ and then use the exchange once more. Thus in $x$ degree at least two one may forget the slot label and the remaining relations are Koszul. In particular the kernel of the outgoing map at that degree is removed. Over the translation quotient, a lift of the outgoing equation has the form $\sum x_i F_i=B G$. If $B$ involves only the $x$'s among the mixed parameters and the total parameter degree of $F$ is at least two, $G$ has a factor from $(x_i)$ term by term. Subtract multiples of $B$ from $F$ to reduce to the polynomial syzygy. If $B$ also has a nonzero part involving other independent parameters, setting $x=0$ gives $G|_{x=0}=0$ and the same reduction works.

We will also use a group of two neutral variables $n_1,n_2$ with a separate exterior letter and two active ordinary tests. With this letter present and no ordinary test of its group, a polynomial $x$-cycle multiplied by $n_i$ is a boundary by replacing that letter with its $i$th test. In the preceding syzygy calculation one may first lift to a polynomial syzygy and separate the $n$ monomials. Consequently, with both this letter and at least one $x$ letter present, the same removal works in **total** parameter degree at least two. If the remaining ordinary test is itself assigned to the neutral group, the $x$'s are killed individually and two neutral factors kill the symmetric quotient. Passive ordinary slots give the simpler fully occupied calculation.

## Cusp values

In a cuspidal frame the fields are [the $Z_{p,l}$](one-cusp.md#supported-slice-and-vector-fields). The $p=0$ fields in the length-six triples of interest have the eight first variations given by the two pure-cubic normals and six mixed parameters. For $2\le l\le5$ they are independent by [the mixed test](one-fourth.md#higher-field-counts) and the two pure factors $3l,2l$ of the [normal action](one-cusp.md#replacing-the-two-normal-poles). At the same cost $d$ a positive-power field cannot enter these tests to first order. Its largest first-order $z$ weight is $d-1$, whereas the indicated eight tests have weights $d,d+1,d+2$. Thus one may take the $p=0$ differential first in the linear calculation, grading by the other field count.

In the two profiles
$$
                             (1,1,2,4),\qquad(1,2,2,3)
 \tag{2}
$$
every triple contains a $p=0$ field. A triple with positive total $p$ and one ordinary slot has $z$ weight at most $8+2-3=7$ without mixed factors. It requires at least two such factors and vanishes by the preceding calculation. A triple of $p=0$ fields must have exactly one field at each distinct cost and the repeated slot ordinary. All eight parameters are killed since an occupied nonrepeated field is available and the other slot of the repeated degree is occupied. The remaining possibility is precisely $z$ weight ten without mixed factors, with an ordinary linear horizontal monomial times the largest allowed $z$ power. Both quadratic excesses have $z$ weight zero. It follows that localized cohomology is detected by the values on these triples at the cusp with mixed variables zero. The same calculations before the two pure normal parameters are added use only the six mixed entries.

These values have regular lifts with zero transverse projection in the requisite bidegrees. At a cusp the $p=0$ field of cost $d$ can be normalized by its $z$ component $z^{d+1}$. In the original splitting it is $Z_{0,d+1}$ plus a multiple of $T_d=Y_{0,d}$ and the nonexceptional corrections. The multiple is $-(d+1)/(6s)$. Indeed the two columns in the $j=3$ rows are $(d+1)(6s^4,-3s^3,-3s^2)$ and $6s(6s^4,-3s^3,-3s^2)$ by (1) and the quartic table, with $2$ in the first reparametrization replaced by $d+1$. The $z$ homogeneity at zero mixed variables separates these two columns from the positive powers. Its pairing with the $Z_{0,d+1}$ dual is one. A coefficient on any of the three highest ordinary tests needs $s^{W-r}$ where $r=4,3,2$ respectively. Here $10\le W\le14$. Every such power is regular in $b,c$ by (1), as $W-r\ge6$.

* For the first profile use the [quartic table](one-marker.md#the-extra-transverse-test) with columns $E,T$. To lift the value on the $E$ letter take $F E^*+G T^*$ with $E(G)=T(F)$. For the first $j=1$ test use $T(F)=3BC+4Jb+2Pc$, obtained from the $E$ rows of $j=2,3$ with coefficients vanishing at zero mixed variables. For the next two tests take $G=-3F_w/7,3F_v/11$ respectively, where $F_w,F_v$ are the first two $j=1$ tests. The three cusp evaluations are triangular with diagonal one. Each off-diagonal step includes $s^{-1}$ and raises the ordinary weight by one. After at most two steps the coefficient on the first test still has power at least $W-4\ge6$, hence is regular in $b,c$. Use the two other $Z_{0,d+1}$ duals. They vanish on transverse currents, which have no $z$ component.
* For the second profile prescribe the three $Z_{0,d+1}$ duals with the highest quintic test. The differential projects to zero on the four-field projection of [the top-map test](one-block.md#top-maps). Use the version omitting **both** groups of triples to cancel it. At $h=10$ the omitted cusp sources include every nonzero evaluation on the three cusp fields. Thus the correction changes neither prescribed values nor the transverse projection.

This removes the cusp part of the last pole quotient independently of the transverse part.

## Detection on the transverse component with a repeated quintic

Consider the second profile in (2). Use [projections (3) and (4)](one-block.md#top-maps) modulo $I=(a,b,A,B,L,P)$. They act on cycles and vanish on boundaries in degree three, also modulo the translation relation. We show that after inverting $c$ they detect the whole transverse three-field group in the required weights.

At the transverse centre the remaining fields are $T_1,T_2,T_3,T'_3$ and $Z_{1,0}$, with respective costs $1,2,3,3,2$. The three $T_i$ have independent linear rows for the six variables in $I$. The two neutral mixed directions can be chosen to be linear combinations of $C,J$ and the other mixed coordinates, reducing to $C,J$ modulo $I$. In fact the $Z_{1,0}$ column at first order has just the third rows of $j=4,5$ with coefficients
$$
           10Lc/7-20Jc^2/7,\qquad 7Ac/11-28Cc^2/55.
$$
These are independent for $c\ne0$. They are disjoint from the first-order $T_2$ rows. The column of $T'_3$ has zero first variation here, by the projected horizontal formula of [the matrix calculation](one-block.md#column-splitting). Equivalently, for this last column the input has horizontal degree at least one before multiplication by $F$, so at these degrees its nonneutral first variations vanish in the scalar quotient. The full polynomial columns give the stated zero directly.

For the linear calculation suppose the two projections vanish. The part with only $T$ letters then has coefficients in the ideal of the six variables, modulo the translation relation. It must have $T_1,T_2$ and a third current of cost three. Remove it by the incoming $T_1$ rows. The other differential on the ordinary quintic can create only a term with $Z_{1,0}$, because $T_2$ is already occupied. Every remaining term thus has the neutral letter and at least one of $T_1,T_2,T_3$. It needs at least two mixed factors, since again the maximum bare weight is seven. The calculation with the neutral letter above removes these terms. This proves detection in the linear calculation.

For the full calculation at a lowest filtration, the two projections agree with the linear ones. The other unit columns may be split without affecting this assertion. At zero mixed parameters the currents are already kernel vectors modulo the horizontal pivots. Along $I=0$ their full columns vanish, so boundaries project to zero at every step. When a leading term is removed, the new cycle still has zero projection. Induction in the filtration proves the asserted injection.

## The last pole in the repeated quintic

On $I=0$ the frame action is generated by
$$
                 S'=(u+2cw+Cz)\partial_v-2v\partial_w .
$$
It fixes $Q$ and $c,C,J$. The added $Cz\partial_v$ is the available $z$ shift restoring the mixed normalization. The current subspace may be represented by $z^i S'$ and $Q S'$ in cost three for the extra current. These are divergence free, commute with $S'$ and agree with the chosen generators at the tangent origin up to the nonzero scalar in the descent. Their change of basis on the horizontal kernels is regular and invertible there. Hence the frame acts trivially on the current labels. In (1) of the [matrix calculation](one-block.md#column-splitting) the third representatives $z^{5-j}uw^{j-1}$ are fixed in the scalar quotient, since their variation is $-(j-1)z^{5-j}w^{j-2}Q_v$, a divergence-free variation. Thus the projection to the five third test coefficients carries only the passive action. The subspace of the first two tests is stable.

Let $p=0,1$ denote the choice of third current. With $t$ quadratic excesses of $z$ weight $-1$ the coefficient test has $h=10+t$. Including the frame letter, $W=6$ plus the sum of the additive numbers of the two passive excesses. The replay uses [the table](one-marker.md#the-extra-transverse-test) with two added back for each of the $t$ excesses. A monomial $c^l C^m J^n$ on position $r=0,1,2$ in row $j$ satisfies
$$
 \begin{aligned}
       m+2n &= h-(6-3p+5-j),\\
       2l &= W+3+4p-(4-r)-2m-2n .
 \end{aligned}
 \tag{3}
$$
Here the translation relation is $C r_{uw}+2J t_u=0$ and is independent of $c$. Regularity can therefore be tested coefficientwise in $c$ after the relation.

For $r=2$ the only negative power in (3) is
$$
     p=1,\quad j=5,\quad (h,W)=(12,11),\quad c^{-1}C^9 ,
               \qquad\text{passive product }(zu)(zv).
$$
This assertion follows by $0\le n\le(h-11+3p+j)/2$ and the six passive possibilities per factor, enumerated by [one-sixth.py](one-sixth.py). Write $F_j$ for the third test in row $j$. By the two columns of [table (3)](one-block.md#top-maps) the combination
$$
              \left(\frac{C^9}{c}+\frac{1100}{333} C^7 J\right)F_5
                        -\frac{196}{333}C^8 F_4
 \tag{4}
$$
is a projected cycle. Multiply by $c$ to use the regular lifting result at $(12,13)$ and then invert $c$. Use the passive product $-(zu)(zw)/2$ for this preimage. Its frame derivative is $(zu)(zv)$. The third test coefficients have no other frame action, so subtracting the frame image removes the only possible third-position pole. The overall cochain sign may be absorbed in the preimage.

Afterwards the third positions are regular. They obey the two projected equations by themselves because the first two positions have zero columns. They lift regularly at (2) of the matrix calculation and can be removed. This leaves only the first two positions. They are unrestricted in the projected equations. Equation (3), both with the frame and with $W$ reduced by one for its source, shows that any required Laurent coefficient can be lifted by first multiplying by a power of $c$ to reach $10\le W\le15$ and regularity. In fact the maximum required $W$ is fifteen. The lifts of regular target coefficients use the actual target bidegrees. If any lift has a cusp projection, remove that projection by the independent cusp lifts above.

Finally filter the first two positions by mixed degree. At $C=J=0$ these tests span the duals of restriction to the two singular axes, of weights $\pm j$ for the transverse rotation. Indeed $w^j,vw^{j-1}$ restrict independently and $uw^{j-1}$ vanishes there. For negative powers allowed by (3), the [enumeration](one-sixth.py) gives only $j=4,5$ and the total absolute passive weight is less than $j$. The rotation is invertible on every such component over the Laurent field, since its eigenvalues are a nonzero common factor times these nonzero integral weights. Take the inverse there, descend by linear algebra and take the required homogeneous component. The regular lifts and the Laurent lifts just established allow one to discard regular terms and subtract this frame image at the lowest mixed degree. Repetition terminates by fixed $z$ weight. This proves vanishing in the frame cokernel of the last pole quotient for the repeated quintic.
