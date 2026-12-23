# Using the next Bianchi equation on the regular frame

For the [physical quotient](physical.md) take the linear space of solutions of the necessary equations below, including the degree-seven and degree-nine insertion conditions on the fifth interaction. Project the seventh residual away from $e'_7,e'_9$ and take the kernel of its remaining $e'_5$ coefficient, as in that calculation. **The space of scalar outputs has dimension at most two.** Its subspace obtained with zero fifth-interaction class in the regular quotient has dimension at most one. No existence of a seventh interaction is assumed. The two numbers are upper bounds and give no nonzero evaluation of the physical class.

## The extra equation

Write $c=14\,155\,776\pi^{10}$ so that $u=c\lambda^3$ at unit cubic coupling. Retain the common choice through six with [the first four corrections relative](../../frame-insertion.md#one-choice-at-order-four). In the quotient of invariant absolute cochains by linear-basic cochains take $A,B$ initially from $I_5/c,I_6$ as in the [three-term equation](physical.md#keeping-the-lower-interactions). Retain the same degree $-2$, weight $-10$ parameter $\epsilon$ one order longer, now with $\epsilon^4=0$. Use the [grounded derivative](../../grounded-contact.md)
$$
   D=Q+\epsilon V_J+\epsilon^2 V_K+
           c\epsilon^3\big(\widehat{\mathcal O'_2(I)}-V_B\big).
$$
Here $V_B$ uses the third interaction, independent of the name of the second quotient input. There are quotient cochains of degrees $18,20,22,24$ at $T=7,9,11,13$ and an **absolute** pair $P=R_7+\epsilon R_8$ of degrees $23,25$ at $T=11,13$ satisfying
$$
 \begin{aligned}
  D(A+\epsilon B+\epsilon^2 C+\epsilon^3 E)&=\epsilon^2 P
                   &&\pmod{\epsilon^4}\quad\text{in the quotient},\\
  (Q+\epsilon V_J)P&=0
                   &&\pmod{\epsilon^2}\quad\text{before taking the quotient}.
 \end{aligned}                                                     \tag{1}
$$
At the integrated step take the defect of the sixth-order solution with the later interactions zero, stripping $c^2\lambda^7,c^2\lambda^8$ from its first two coefficients. The second line is [Bianchi](../../filtered.md#the-linear-equations). In the first line the two inserted interactions together are $c^2\lambda^5(A+\lambda B)$. Two such insertions start at order ten. Every term through eight with neither of them is relative by the [subdivision identity](../../../curvature-coupling/fourth-order/subdivision.md). This gives (1) initially with $C=E=0$.

For the grounded contact the same subdivision proof commutes with traceless linear insertion before the five-translation projection. Indeed the coefficient of each jet-letter derivative is computed with the distinguished vertex absorbing the compensating momentum. Inserting the linear vector elsewhere, the splitting differential supplies the first power of its momentum. All current words on the distinguished flags are evaluated at zero inserted momentum. The distinguished potential flags are transverse since the input uses $F$. Summing over split edges gives exactly the zero circuit sum of the subdivision proof. The uncontracted letters at the distinguished vertex remain unchanged, so insertion on them is insertion on the input, with the graded sign. The tree derivative has the same property by the varied-vertex condition. Thus the operator preserves basic cochains and descends to the quotient. The identities extend by finite-order differentiation to the augmented support complexes and formal restrictions. In particular $D^2=0$ in the indicated truncation. We will only need the contact in this comparison and for removing a boundary.

## Transfer and the fifth input

The five-translation comparison in [the physical calculation](physical.md#keeping-the-lower-interactions) works through these degrees, including the adjacent relative groups. It intertwines $D$ by the [grounding identity](../../grounded-contact.md#the-five-translations). Use the same comparison to lift (1) to support at $F_0=0$. Here are the details of the last step. At $T=11$ the absolute puncture ends at fourteen and the relative puncture is even. Thus quotient puncture degree $22$ is zero, giving **both** surjectivity for lifting the term $C$ and injectivity for its equation in degree $23$. At $T=13$ both punctures vanish by the [weight-twenty-six calculation](../../planar-chains.md) and the [relative puncture formula](../../odd/support.md#the-relative-puncture). The first two lifts are exactly those at $T=7,9$ of [the support argument](physical.md#lifting-to-support).

Explicitly first lift the absolute pair through its second equation. One may replace $P$ by $P+(Q+\epsilon V_J)Z$ on adjusting the input by $\epsilon^2 Z$ in the quotient. Lift the input equations consecutively. A discrepancy in a solved coefficient is corrected by a closed lift and a full $D$ boundary, retaining every later change. The last obstruction is in quotient degree $25$ at $T=13$, where injectivity suffices. This proves the common lift without separately lifting unclosed coefficients. One can restrict further to the formal regular frame before the pair eliminations. If imposing the common-factor normal support, use the [off-integrable comparison](../../mixed-gluing.md#the-two-restrictions-at-the-mixed-orbit) on both complexes filtered by $\epsilon$. At the preserving step this is the original comparison for $Q$.

The degree-nine and degree-seven insertions of $[A]$ vanish in absolute cohomology. For the integrated terms this follows from [the four- and six-input tests](../../frame-insertion.md#four-and-six-inputs). In ordinary absolute cohomology at $T=7$ the target degrees $9,11$ also vanish. Indeed through four positive inputs the common annihilator would require determinant exponent $(7+w)/2>w$ for $w$ form slots. From five positive inputs on, the translation row leaves five translations. At five remaining slots the balanced momenta span at most four dimensions and the exponent $(9+w)/2$ still exceeds $w$. At six slots the same signed seven-wave ranks $39,116,29$ exhaust the first nonzero form counts. These are the [low-degree translation and linear-field arguments](../../eight-frame.md) at $T=7$. The preceding absolute puncture degrees $8,10$ are absent from $2,9,11,18$, hence both insertions vanish with support too. All positive group operations go from the quotient to absolute cochains since they kill basic cochains.

At order zero use the [relative and absolute frame comparison](radial.md#comparing-the-two-frame-complexes). In the quotient the direct summands containing $e'_9$ have as coefficients the **absolute** complex with that generator omitted. The operation $\Delta_9$ takes such a summand to its coefficient, up to a nonzero scalar, and the inclusion of these coefficients in the absolute complex is split since $e'_9$ is closed. This also detects every product containing $e'_9$. With it removed the identical argument applies to $e'_7$. The detection uses the [triangular frame operations](cube.md#the-degree-five-transgression-on-the-regular-frame) and still holds on the quotient since the positive group operations kill relative cochains. For $e'_5$, projection to its coefficient is a chain map into the absolute complex with just $e_3$ adjoined, shifted by five. That coefficient lies in degree thirteen at $T=7$, computed after eliminating $e_3$ by the scalar calculation with $h=6$. It vanishes by [the lower ranks](lower.md). Subtract the boundary of a primitive times $e'_5$, including the term from differentiating $e'_5$. Thus $A$ can be represented by $e_3$ times a radial cocycle alone.

The count-two term of this cocycle can be removed by the [physical ranks](physical.md#dimension-bound-for-the-physical-coefficient). At count six the cocycle must be extendible through the next input at $T=9$. Indeed for this pair one may use the full first-order deformation of the frame. The first term has only $e_3$ and the second can be projected away from the closed $e'_7,e'_9$ factors. Its $e'_5 e_3$ coefficient is closed and its count one can be removed as in the physical calculation. The term from the differentiated $e'_5$ then starts at count eleven. The two count-six coefficients obey the [first variation test](insertion.md#the-two-weight-matrix). This bounds the possible initial count-six classes by one, since projection onto the first coefficient is a cohomology map.

There is no further ambiguity for the class of $A$. If count six is exact, subtract a full radial boundary. At count ten the ordinary consecutive ranks are
$$
 \begin{array}{c|rrr}
 m&\text{dimension}&\text{incoming}&\text{outgoing}\\ \hline
 0&9857&9247&610\\
 1&227&224&3\\
 2,\ldots,6&0&0&0 .
 \end{array}
$$
The [first-index equation](pairs.md#weight-bounds-and-filtrations) gives $V=13-b-2m$ at this count, excluding $m\ge7$. Remove the count-ten term in descending radial level. At count fourteen the twelve nontranslation letters already cost at least $1+4\cdot2+4\cdot3+3\cdot4=33$, exceeding the [upper bound](ranks.md#finite-ranges) $7+14+2\cdot6-1=32$ even at level zero. Each further letter costs at least four against growth $3/2$ of the bound. It follows that the space of possible regular quotient classes $[A]$ in (1) has dimension at most one.

## Keeping the absolute pair when the first class vanishes

It suffices now to bound the outputs in the kernel $[A]=0$ **on the regular quotient**. Make the change before horizontal pair reduction. If $A=QH$ there, subtract $DH$ from the input of (1). This retains the grounded term in the change of $E$. The input now starts with $\epsilon$, so the remaining equations after division by $\epsilon$ use only
$$
 D'=Q+\epsilon V_J+\epsilon^2 V_K,qquad
 D'(B+\epsilon C+\epsilon^2 E)=\epsilon P\pmod{\epsilon^3}.       \tag{2}
$$
There is no assertion that a primitive for $A$ is available globally. For this step the regular quotient means the supported complex in the formal neighborhood of the adapted frames, before reducing the ordinary and supported pairs. One may use the pullback to the adapted frame bundle with its redundant frame directions retained. The grounded operator acts on this restriction by the same jet differential operator, extended in the original jet coordinates with the frame parameter held fixed. It commutes with the linear frame substitutions by equivariance and the linear insertion identity above. Equivalently apply it before the moving-frame substitution in the completed augmented complex. No differential operator of order three on a quotient by a pair ideal is required.

Use the [deformed horizontal comparison](physical.md#the-two-coefficients-needed-on-the-regular-frame) for (2). The comparison is joint for the absolute pair and the quotient inputs by the mapping cone of the inclusion, filtered by $\epsilon$. The closed corrected generators $e'_7,e'_9$ can now be projected out on both sides. In the absolute pair eliminate $e_3$ by the [radial kernel](radial.md#eliminating-the-first-transgression) using the deformed $\sigma$ and $\kappa$ modulo $\epsilon^2$. These substitutions still hold over that ring by nilpotence. Write a representative of the projected pair as
$$
      e_3\kappa\big(a+\epsilon b+\epsilon e'_5 w\big).
$$
The assumed zero fifth-degree coefficient at $T=11$ allows its removal by an absolute pair boundary. All such changes of the right side are made simultaneously in (2). Arrange $a$ to start at count seven by the [ordinary calculation](ranks.md). The coefficient $w$ is closed for the undeformed substituted differential at $T=13$, $h=5$, so it can start at count six. Indeed at count two its $1855$-dimensional space has outgoing rank $1855$. Next $b$ can start at count seven. At count three its equation is homogeneous since the variation of $a$ starts at eight and $\Omega_\sigma^3 w$ starts at twelve. The ordinary dimensions and ranks are $4421=199+4222$. These eliminations use only the leading differential and preserve all higher induced changes. In particular $\kappa$ contributes only level zero at count seven in both scalar coefficients since $\sigma$ starts at count four.

For the input of (2) keep the $e_3$ and $e'_5 e_3$ coefficients $U,W$. At each of the three orders the count-one equation for $W$ is homogeneous after the earlier count-one terms are removed. In fact the only fifth-degree source is $w$, starting at count six. Each ordinary normalized count-one space is empty by the same [translation test](physical.md#dimension-bound-for-the-physical-coefficient). Remove these terms by boundaries in the quotient. Thus $\Omega_s^3W$ starts at eleven. The count-two terms of $U$ can likewise be removed. At $T=13$ level zero use the incoming rank $199$ at count three, exhausting the count-two space, and positive levels have no count-two words. At $T=9,11$ use the previous ranks. At $T=9$ remove count six as well by the [all-level calculation](rotation.md#coupled-ranks), with upper bound zero. These boundary changes include the two subsequent coefficients. The count-six inputs at $T=11,13$ now satisfy, at exterior increment one,
$$
     D_s C_6=v_0 a_7,\qquad D_s E_6+ (V_J)_{\rm transferred} C_6=v_0 b_7,     \tag{3}
$$
up to the common suspension sign. Here $C_6,E_6$ denote the count-six parts of $U$ at the indicated orders, and $D_s$ in (3) means its undeformed count-one increment. In particular no second-order insertion on the original count-six part at $T=9$ may be kept after that input has been removed.

## The last rank

Quotient (3) by level zero at **both** weights. This is a quotient complex since the action only lowers the level. The resulting joint class determines $[a_7]$ modulo ordinary boundaries. Indeed if it is a boundary, subtract its full lifted boundary. The first coefficient then has only level zero and (3) makes $a_7$ an ordinary boundary. This argument uses the input equation through the next order. Absolute Bianchi on $a_7$ by itself would give only a closed lift of the varied positive-level class.

For $m\ge1$ use initial $h=-3$, decreasing it by four at each additional radial level. All normalized count-six words satisfy $m\le3$ by $V=7-b-2m$, and the tested adjacent spaces include all needed levels. The [joint replay](test_bianchi.sh) gives
$$
 \begin{aligned}
  \dim(\text{incoming},\text{middle},\text{target})&=(206597,425452,493727),\\
  \operatorname{rank}_{\rm in}&\ge155908+3564,\\
  \operatorname{rank}_{\rm out}&\ge260965+5014,\\
  425452-159472-265979&=1 .
 \end{aligned}
$$
The only excess is at $T=11,m=2$, signed form count four. As in [the first insertion calculation](insertion.md#the-two-weight-matrix) the positive excess by itself proves no nonzero rational class. All divisions remain by units modulo $251$. In the largest profile $T=13$ with $m\ge1$ the exterior second-index sum is bounded by $6+(13+7-1)/2$ for the adjacent spaces, below the stated cutoff. The ordinary checks use the same [finite ranges](ranks.md#finite-ranges). Run `bash test_bianchi.sh` for the [rank data](test_bianchi.log).

Finally $[a_7]$ detects the full scalar output by [exactness above seven](radial.md#the-count-seven-test). The output from the kernel of the first class has dimension at most one, and the first class itself varies in dimension at most one. This gives the asserted bound $1+1=2$.
