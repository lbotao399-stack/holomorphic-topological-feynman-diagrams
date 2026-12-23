# Eighth order on the full invertible three-space stratum

At principal weight $65$ and degree $25$ **every global class supported at $f=0$ restricts to zero on the invertible three-space pencils**. This includes the resonances, repeated roots and Jordan matrices. It needs no assumption about the existence of a seventh-order solution. In addition, at every order $k\ge7$, $T=2k-3$, the image of a global class in degree $T+12$ and weight $5T$ on each of the invertible charts can have positive normal index only in the range
$$
                            1\le R\le (T-1)/2.                    \tag{1}
$$
The uniform bound is on chart restrictions. The gluing argument below gives the full vanishing at $T=13$.

## The normal projection at arbitrary weight

Use the [generic](generic.md), [distinct resonant](resonances.md) and [repeated-root](doubles.md) comparisons, with the Taylor cutoff $5T+50$. Their linear identifications and normal homotopies have no restriction to $T=11$. Keep the same moving frame, with $a$ the frame degree, $h$ the number of exterior nonlinear normal letters before the weighted contraction $H$, and $n$ the planar degree. The normal weight is $2R$ on the auxiliary Hamiltonian modes. The physical plane has weight and degree
$$
                    2(T-R),\qquad n=6+2R-a-h .                  \tag{2}
$$
This follows from the block weight and excess exactly as in [the chart formula](resonances.md#positive-weights-and-the-plane-constant). Index zero vanishes by [the linear family](planar-low.md). At $R>0$ it suffices to test $HP$ in exterior degree $h+1$ on $\ker H$, where $P$ denotes the ordinary restriction at $b=0$. The splitting by $\delta,H$ makes the cohomology of this kernel a direct summand of the ordinary invariant calculation.

Take the ambient frame coefficient first, by [the frame map](toric.md#two-consequences-of-the-moving-frame). Forget support except in the three normal constants, and restrict to the direct product of the full normal sector and the plane as in [the scalar test](scalar-normal.md#what-the-scalar-test-removes). Project onto planar cohomology of the degree and weight in (2). Write $w$ for normal Taylor weight and $r$ for signed count of normal forms. Block weight and principal weight give
$$
  2w+6(T-R)=6T,\qquad 2w+r+4(T-R)=5T,\qquad
                   w=3R,\quad r=T-2R.
$$
The normal derivation $H_0Y=[Ly,X]$, $L=\operatorname{diag}(1,0,1)$, now gives the group
$$
 H^{T+12-a-n}_{v=0}(\mathfrak s\ltimes\Pi\mathfrak s)_{
                    w=3R,\ r=T-2R-1},\qquad \mathfrak s=\mathfrak{svect}_3 .
                                                                    \tag{3}
$$
Its restriction computes $HP$. Indeed on every resonant lift the eigenvalue of $[Ly,-]$ is $i+j-2$, and on a diagonal mode $t^j C y$ it is $2j$. In the latter formula $t=y^1y^2y^3$. The correction from translating these fields is the same homotopy $IY=Ls$ on all charts, also over the full repeated-root block. This calculation uses the direct product **before** restricting $M$, so exactness in (3) gives exactness in families of matrices. Taking normal invariants is exact by reductivity. Forgetting planar basicity is injective on the cohomology in question, as in [the ordinary reduction](generic.md#forgetting-the-plane-support-in-positive-index).

By the [normal puncture bound](scalar-normal.md#the-puncture), if
$$
                    w+3r=3(T-R-1)>0
$$
the group (3) is ordinary cohomology. It is zero at negative $r$. This proves (1) for $(T+1)/2\le R\le T-2$. The weight at $R=T-1$ is two, with zero [planar cohomology](toric.log). We check the last two indices separately.

## The endpoints of the index interval

No index exceeds $T+1$ by the two planar translations. At $R=T$ the relative planar degree is zero or four. At $R=T+1$ it is two. We retain the possible absolute classes three degrees higher. In particular one must allow degree seven at weight zero, since the coefficient of its planar transgression can be a curvature polynomial that is exact in the absolute plane.

The endpoint at $T=11$ is already handled by [the order-seven bound](doubles.md). At $T=13$ the [high-frame vanishing](../eight-frame.md) removes each monomial containing the pair $5,9$, so $a\le19$. For $R=13,14$ there are at most nine distinct modes at normal weight at most twenty-eight. Indeed for the double-root lift the first ten have cost $5\cdot2+5\cdot4=30$, for $N=3$ the first ten have cost $2+2+6+12+10=32$, and for $N\ge4$ the first ten cost at least thirty. Thus $h\le8$. For $R=13$ relative degree four or lower needs $a+h\ge28$. For $R=14$ even degree five needs $a+h\ge29$. These are impossible.

For the remaining possible degree-seven row at $R=13$ we will use the following frame observation. In the [planar basic model](generic.md#forgetting-the-plane-support-in-positive-index) at $b=0$, the factor adjoining $\eta_3$ to the relative plane has $D\eta_3=p_2$. The other frame generators have degrees $5,7,9$. A weight-zero absolute planar degree-seven term can only arise from $\eta_3$ times a relative degree-four class, with a subset of the other generators. In the unrestricted model the pure frame-degree-three partner may be zero in cohomology because $p_2$ is exact in the absolute plane. Thus we retain this row. At $T=13$ it needs $a+h=25$ with $a$ a subset sum of $5,7,9$ not containing $5,9$ or $7,9$, by [the high-frame theorem](../eight-frame.md). Such sums do not exceed twelve, so this is excluded. Equivalently a term already containing the frame generator of degree three can never have this planar primitive as well: the substitution from the basic model sends the single generator to the sum of the planar transgression and the group primitive.

At $T\ge15$ the same observation bounds $a$ by $21$ for the planar degree-seven term and by $24$ for degree four. Both give $h\ge 2T-22$ at $R=T$. At $R=T+1$ the relative degree-two case needs $h\ge2T-18$, and the possible absolute degree-five term has the same bound since its $a\le21$. Thirteen distinct modes have cost greater than thirty-four on every chart. At most two modes have weight one, at most five have weight through three and at most twelve through four, so the cost is at least $2+6+28+5$. This rules out both endpoints from $T=17$ on, since increasing $T$ by two requires four further distinct modes for four extra units of weight. It also rules out $R=T+1$ at $T=15$.

At $T=15$, $R=15$ the only possibility is $h=8$, with $a=24,n=4$ or $a=21,n=7$. Indeed the next smaller frame degree than $24$ is $21$, and the next smaller subset sum than $21$ without the degree-three factor is $16$. Twelve distinct modes already cost more than thirty. Nine distinct modes at cost thirty require $N=2,3$, by the [enumeration](eight-pencil.log) through $N=17$ and the minimum cost $2(N-2)$ of a charged pair thereafter. The same [special-rank criterion](doubles.md#the-remaining-ranks) as at order seven gives

| $N$ | Dimension in 8 | In 9 | In 10 | Generic rank $8\to9$ | Special lower bound |
|---:|---:|---:|---:|---:|---:|
| 2 | 14133 | 547 | 3 | 544 | $255+232+57=544$ |
| 3 | 2505 | 46 | 0 | 46 | $18+18+8+2=46$ |

These are dimensions on $\ker H$ in charge zero. Higher degrees and diagonal cohomology in this range vanish by the cost of distinct letters. The generic rank is therefore the degree-nine dimension minus that in degree ten. The summands are bracket ranks at prime $1009$ in successive lengths starting at eight. For $N=2$ this gives a lower bound at the nonzero nilpotent: on the highest vectors the bracket part preserves the charge and the nilpotent term raises it. The bracket rank on highest vectors equals that on charge zero by complete reducibility of the even binary representations. Thus the two maps retain full generic rank, excluding torsion in the detecting degree. This proves (1).

## Scalar normal cohomology at weight eighteen

At $T=13,R=6$ the count in (3) is zero. The normal group is now $H^{25-a-n}(\mathfrak s)_{18}$. The following ordinary vanishing will be used:
$$
                       H^j(\mathfrak s)_{18}=0\qquad(j\le9).        \tag{4}
$$
Repeat the relative translation proof of [the weight-nine calculation](scalar-normal.md#ordinary-cochains), now extracting the coefficient of $(6,6,6)$ by the Weyl alternating sum. With $m$ positive vector letters, the [character calculation](eight-pencil.py) and [outgoing tests](scalar-eighteen.cpp) give

| $m$ | 0 translations | 1 | 2 | 3 | Integrated | Outgoing rank at least |
|---:|---:|---:|---:|---:|---:|---:|
| 0, 1, 2 | 0 | 0 | 0 | 0 | 0 | 0 |
| 3 | 2 | 4 | 4 | 2 | 0 | 0 |
| 4 | 87 | 286 | 318 | 120 | 1 | 1 |
| 5 | 1552 | 5778 | 7260 | 3087 | 53 | 52 |
| 6 | 12077 | 50446 | 71197 | 34061 | 1233 | 1181 |

The positive symbols alternate $m$ evaluations $p_{a_i}(u_i)$ times seven three-momentum determinants. Every momentum occurs at least twice. Their total momentum degree is $m+21$, giving Taylor weight eighteen after restoring the three translations. Evaluate the outgoing differential by the signed fusion on $m+1$ waves as in the weight-nine calculation. The prime is seventeen. A preliminary evaluation on $m$ waves only chooses which columns to test. No spanning claim is made for these chosen columns. The actual modular lower bounds are the ranks of the fused evaluations, with integral lifts of all momentum and polarization data. They give
$$
                         1+52=53,\qquad 52+1181=1233 .
$$
Since consecutive differentials compose to zero, these bounds prove exactness through six positive letters. Taking the linear-field cohomology first proves (4).

For the arithmetic, each nonzero field element is stored by its exponent on $3$ modulo seventeen. A zero entry is marked by $255$. At most thirteen factors and two signs have total exponent at most $13\cdot15+16=211$, so saturated byte addition detects a zero factor without losing a nonzero product. The portable implementation uses the same comparison without saturation. The alternating sum at each fusion is bounded by $6!\cdot16$ before reduction. The character count retains positive weights through twenty-one. After adjoining a slot each weight component can decrease by at most the number of remaining slots. This permits discarding partial components too large to reach nine, the largest component used in extracting the coefficient.

## The remaining indices at $T=13$

By (1) we need only $1\le R\le6$. The [planar ranks](../../further-twist/coherence/translations/area.md#other-weights-used-in-the-calculation) and [the lower weights](toric.log) leave $R=2,6$, both with relative degree nine. At weights twenty-two and fourteen there is no other relative degree. Thus any accompanying absolute degree-twelve class is detected in planar degree nine by the [planar frame operation](toric.md#two-consequences-of-the-moving-frame). In particular the relative degree-nine groups inject into the absolute groups at these weights. For $h=0$ the [companion selection rule](companion.md#resonant-spectra) applies after the ambient frame projection in every degree, as in [the moving test](toric.md#two-consequences-of-the-moving-frame). Its only possible indices are one and two. At two the required $n=10-a$ cannot equal nine or twelve for a frame degree $a$.

The cost of $h+1$ distinct modes and (2) now leave

| $R$ | $h$ | $a$ | Test |
|---:|---:|---:|---|
| 2 | 1 | 0 | Special rank |
| 6 | 1 | 8 | Normal scalar degree 8 |
| 6 | 2 | 7 | Normal scalar degree 9 |
| 6 | 4 | 5 | Special rank |

The middle rows are zero by (3)–(4). For the other two, $h+1$ distinct diagonal indices cost more than $R$ in index units. Thus the generic image vanishes. At every special point use the outgoing map from degree $h$ to degree $h+1$ on $\ker H$. The [replay](eight-pencil.log) gives the following ranks, each equal to its generic value:
$$
\begin{array}{c|rrrrrrr}
 (R,h)\backslash N&2&3&4&5&6&7&8\\\hline
 (2,1)&2&4&1&0&0&0&0\\
 (6,4)&6&10&0&0&0&0&0
\end{array}
$$
At $(2,1)$ the first entry uses the nonzero nilpotent matrix, by [the stacked-rank calculation](doubles.md#equivariant-coefficients-at-the-collision). At $(6,4)$ the bracket lower bound suffices already on charge zero. Again $N>R+2$ allows no off-diagonal pair. The unit minors exclude torsion at every relevant point. This proves zero restriction over each spectral chart.

Finally apply the [ordered-curve gluing](resonances.md#gluing-on-the-ordered-curve) and [descent through the double root](doubles.md#descent-across-the-double-root) with preceding degree twenty-four. To check the change of degree, the index-zero calculation there has planar relative degree at most five and vanishes by the low planar theorem. At positive indices the generic calculation is the same kernel of $\delta$ in ordinary planar basic cohomology, with the same two filtrations by index and nonlinear length. Both filtrations are finite by $R\le14$. The change of diagonal representative acts by a unit on each associated quotient by the two insertion identities there, which do not use the degree-twenty-three ranks. Clearing denominators in the finite local modules and interpolating the resulting finite jets on the ordered curve gives surjectivity of the degree-twenty-four difference maps. These arguments apply to every distinct spectrum, including all coprime choices of the lift at fixed $N$, since only the assignment of Taylor orders to individual modes changes. Finite trace descent now proves the full degree-twenty-five assertion.

Run `python3 -IB eight-pencil.py | cmp - eight-pencil.log` with a C++20 compiler in this directory. The replay uses the existing normal mode routines from the resonance and double-root calculations.
