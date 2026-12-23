# The physical equation in the quotient by linear insertions

At principal weight $55$, degree $23$, on the [regular frame](puncture.md), the [absolute scalar bound](ranks.md) is $167$ in the component with no surviving group generator. For the seventh-order equation the corresponding bound is **51**. More precisely take the subspace of absolute classes satisfying the necessary quotient equation (1) below, and project to the terms omitting the two closed generators $e'_7,e'_9$. In the resulting space take the kernel of projection to the $e'_5$ coefficient after eliminating $e_3$. This kernel has dimension at most $51$. Thus the bound applies to the scalar part after the other frame tests or to differences at fixed degree-five coefficient. It does not assert that the physical class itself has a relative representative.

## Keeping the lower interactions

Write $Q$ for the classical jet differential and $V_J,V_K$ for the [Hamiltonian derivations](../../origin/physical-pencil.md#transferring-the-previous-two-equations). Work in the quotient of invariant absolute cochains by $\mathfrak{sl}_5$-basic cochains, taking the same support in both. Equivalently use the mapping cone of the inclusion. A positive group component $\Delta_i$ of the [frame operation](../../frame-insertion.md#projection-to-a-group-degree) kills basic cochains and gives a map from the quotient to **absolute** cochains of degree $i$ lower. All three differentials preserve the basic complex. For the variations this uses the differentiated Euler vertices, whose remaining vector slots have order at least two, so that the derivations commute in the graded sense with linear insertion. This applies on localizations by the quotient rule as well.

Introduce an even variable $\epsilon$ of degree $-2$ and weight $-10$ with $\epsilon^3=0$. Use $D=Q+\epsilon V_J+\epsilon^2 V_K$, so $D^2=0$ by Jacobi. The supported image $R$ of the actual residual satisfies in the quotient
$$
                  D(A+\epsilon B+\epsilon^2 C)=\epsilon^2 R .
 \tag{1}
$$
The three left coefficients have $(d,5T)=(18,35),(20,45),(22,55)$. Changing $R$ by an exact term changes only $C$. All choices of signs use the same five-translation orientation.

First take the integrated quotient of symbols with differentiated vectors by symbols with vector orders at least two, allowing all form orders. In this quotient (1) follows from [order five](../../fifth.md#the-first-two-marked-vertices), [order six](../../sixth.md) and [order seven](../../filtered.md#the-seventh-order-class). Take $A=I_5/(14\,155\,776\pi^{10})$, $B=I_6$, $C=0$ in integrated notation at unit cubic coupling. Every other term is relative by the [common lower choice and subdivision identity](../../frame-insertion.md#one-choice-at-order-four), applied before extracting any individual group degree. To see the simultaneous vector cutoffs, use the [balanced momentum argument](../../../curvature-coupling/fourth-order/STRONG.md#application-to-the-primitive) with no extra form cutoff. Away from the origin eliminate a nonzero momentum. The remaining independent slot cutoffs intersect in their tensor product, and depth at least two extends this element to the origin in the lengths here. Equivalently each integration-by-parts quotient with the stronger vector cutoffs injects into the weaker one in these lengths. For the latter assertion enlarge one slot at a time. Its quotient has finite length in that momentum. The other slots have vanishing positive total-momentum Koszul homology by [the momentum lemma](../../../curvature-coupling/third-order/uniqueness/#a-momentum-vanishing-lemma), so balancing preserves injectivity.

The five-translation map is a comparison on [absolute cochains](../../../curvature-coupling/third-order/constant-forms/tower/translation.md) and on [relative cochains](../../../curvature-coupling/fourth-order/STRONG.md#the-two-filtrations) in all degrees needed: $18$ at $35$, $20,21$ at $45$, $23$ at $55$, including adjacent relative degrees for the quotient sequence. Its chain map to the relative integrated complex here is the one allowing the constant forms. The operations intertwine by the varied-vertex property as in the Hamiltonian derivation calculation. Thus one can lift (1) to the ordinary quotient.

For clarity, at any comparison it suffices to lift the first class, have both injectivity in the degree of the second equation and surjectivity on its primitives modulo cycles corrected by closed lifts, and have injectivity in the final degree. Indeed choose a representative of the first lift. Its exact discrepancy downstairs can be subtracted by a full $D$ boundary, adjusting the next coefficient too. The second equation now has zero obstruction upstairs by injectivity. Correct its solution by a closed lift of the remaining downstairs discrepancy and remove the exact difference by a boundary starting with $\epsilon$. Finally the discrepancy of the right-hand class is zero by injectivity in its degree. This proves the assertion equally for quasi-isomorphisms in either direction.

## Lifting to support

Use the [absolute puncture](../../origin/frame.md) and [relative puncture](../../odd/support.md#the-relative-puncture) with the [planar ranks](../../../further-twist/coherence/translations/area.md#relative-chains). The latter puncture means the linear-basic complex on $f\ne0$. At $T=7,9,11$ the only possible relative planar degrees at weight $2T$ are $9$, none, $9$, respectively. The absolute puncture degrees are thus
$$
 \begin{array}{c|c}
 35&2,9,11,18\\
 45&\varnothing\\
 55&-2,5,7,14 .
 \end{array}
$$
The relative puncture has only even degrees at weights $35,55$ and is zero at $45$. In the quotient puncture, degree $22$ at weight $55$ is zero by the absolute degree $22$ and relative degree $23$ vanishings. Thus the final map from supported to ordinary quotient cohomology is injective in degree $23$. At weight $45$ it is an isomorphism throughout.

At weight $35$ the degree-$18$ quotient puncture is a quotient of the absolute degree-$18$ puncture, since relative degree $19$ is zero. The map $\Delta_9$ from this quotient into absolute puncture degree $9$ is injective. Indeed the only possible absolute representative is the degree-$7$ times degree-$9$ frame product times the relative planar class. The [puncture transgressions](../../origin/frame.md#lifting-both-frame-classes) transform under an additional left frame change by their pure-gauge primitives modulo boundaries. This follows by the transgression triangle with the split connection fixed. Thus $\Delta_9$ gives a nonzero multiple of the degree-$7$ generator times the same planar class, and the operation kills relative cochains.

But $\Delta_9$ on the ordinary quotient in degree $18$ lands in ordinary $H^9(E(5|10))_{35}=0$. For this vanishing repeat the [low-degree argument](../../origin/toric.md#lower-global-groups-at-weight-fifty-five). At most four nontranslation inputs cannot supply determinant exponent $(7+w)/2>w$ for $w$ form slots. At five or more inputs the translation row requires all five translations, giving relative degree at least ten. The linear-field filtration gives the same vanishing in absolute degree nine. By naturality the ordinary quotient therefore maps to zero in puncture degree $18$, so its first class lifts. This establishes (1) with support at $f=0$ by the preceding lifting argument, taking the supported lift of the actual absolute residual, which exists by the same absolute puncture calculation.

## The two coefficients needed on the regular frame

Restrict (1) by the moving frame and use the [horizontal Laurent presentation](radial.md). The additional common-factor support may be imposed in both complexes. Indeed off the integrable pencils the nonzero quadratic normal term contracts a quadratic-vector ghost, horizontal for linear insertion. Equivalently use the filtered [off-integrable comparison](../../mixed-gluing.md#the-two-restrictions-at-the-mixed-orbit) on both absolute and relative cochains. The terms with a linear curvature lower the Laurent and missing translation filtration there, and the contraction is used on the preserving complex, equivariantly on the chart of a nonzero normal equation. Thus the same comparison holds in the quotient. In this application it also suffices to restrict to the formal neighborhood of the regular frame, where the twenty-two normal equations can be paired directly.

All these restrictions and pair reductions can be used for the three terms of $D$ jointly. Indeed the variations commute with moving frames by the varied-vertex property. Use $D$ to compute the two connection curvatures and the second members of each pair in [the radial presentation](radial.md#the-supported-curvature). The substitutions differ from the earlier ones by the nilpotent ideal $(\epsilon)$, so the support radicals are unchanged and expansions on localizations terminate. The Euler and residue comparisons work modulo $\epsilon$, hence by the three-step filtration as in [the mixed calculation](../../mixed-physical.md#eliminating-pairs-with-both-variations). The transgressions are taken from the same flat connection to the new jet connection, so (1) of the radial presentation remains valid. On the quotient the comparisons follow by the exact sequence of the two complexes at each step. A filtered comparison here transfers (1) with the right side determined only by the undeformed map on cohomology: a new coefficient of order two on the left can change the right side only by an undeformed boundary.

Write $D_s(\epsilon)$ and $\Omega_s(\epsilon)$ for the resulting scalar differential and torus curvature. They are power series in $s$, acting on $\mathcal L$ by (2) of the radial calculation. Thus they can only decrease the radial level $m$. The coefficient at $s^i\epsilon^j$ in the differential changes $(T,E)$ by $(2j,4i+8j-1)$, with $E$ again the scalar excess. In the curvature the second increment is $4i+8j-2$. The weight congruence $E-2T+n=0$ modulo four therefore proves that each differential coefficient raises exterior count $n$ by at least one, since each is a derivation. Each curvature coefficient has count at least two. No dependence on the varied support residues is lost: action on the remaining coordinates is by derivations because the supported inclusion uses the whole product of residues for $D$.

Projection off $e'_7,e'_9$ commutes with this joint differential, as they are closed. Suppose the projected right side has zero class in the $e'_5$ coefficient after eliminating $e_3$. Then choose a representative $e_3\kappa a$ up to overall sign, with $D_\sigma a=0$. This follows by subtracting a primitive of the $e'_5$ coefficient in the reduced complex. By [the scalar ranks](ranks.md) arrange $a$ to start at count seven. Use the generators on the right and denote the coefficients of $e_3,e'_5 e_3$ on the left of (1) by $U,W$. Matching these two terms in the relative quotient gives
$$
 \begin{aligned}
   D_s(\epsilon)W&=0,\\
   D_s(\epsilon)U+\Omega_s(\epsilon)^3 W
                     &=\epsilon^2\kappa a ,
 \end{aligned}                                                     \tag{2}
$$
absorbing the fixed suspension sign into $a$. The $e'_5$ term alone cannot contribute to these equations, and the differential of $e_3$ cannot produce an $e_3$ term. No class of positive frame degree has been discarded by imposing a new linear insertion condition on the lower interactions.

## Dimension bound for the physical coefficient

At $\epsilon^jv_m$ put $T=7+2j$. The degrees of $U,W$ before the radial shift are $T+8,T+3$ in the horizontal complex. Thus their scalar weights in (9) of [the translation quotient](pairs.md) are respectively
$$
 \begin{array}{c|cc}
 &h=E-4T+5& n\bmod 4\\ \hline
 U&1-4m&2\\
 W&6-4m&1 .
 \end{array}
$$
At count one the normalized $W$ space is zero. Such a word would have to be $xF_1 lG$, with $V=2-2m\ge1$, forcing $m=0$. But then $M=(T+1)/2>0$, impossible with zero exterior second indices and nonnegative signed form count.

Process the coefficient positions first in increasing $j$, then in decreasing radial level. At each leading position the count-one part of $W$ is an ordinary cocycle, by the first equation of (2). Remove it by subtracting a full boundary in the quotient with a primitive in that position times $e'_5e_3$. This only alters later positions at that count, and is finite starting from the largest radial level present. Now $W$ starts at count five, so the curvature product in (2) starts at eleven. Next remove count two from $U$ in the same way, using a primitive times $e_3$. For positive radial level the normalized count-two space is empty as in [the radial test](radial.md#the-count-seven-test). For $m=0$ the count-two outgoing ranks are the full dimensions $28,53,109$ for $T=7,9,11$.

Consequently in count seven the second equation of (2) uses only the count-six part of $U$ and has right side $\epsilon^2 v_0 a_7$, since $\sigma$ starts at count four. Up to the final position $(j,m)=(2,0)$, a leading input at each position is an ordinary count-six cocycle. If exact it can again be removed by subtracting a full boundary. At the final position it contributes only an ordinary boundary to $a_7$. This bounds the possible ordinary classes of $a_7$ by the sum of the ordinary count-six dimensions at the earlier positions. Formally filter the input solutions by their first nonzero position. At each position the map taking its ordinary class has kernel equivalent for output purposes to solutions starting later, by the boundary subtraction. The same proof applies on any finite radial range. Above level three all these ordinary groups are zero by $V=7-b-2m$.

The [lower-order replay](test_physical.log) with [this script](test_physical.sh) gives the nonempty count-six cases below using the same ranks as [the scalar test](ranks.md).

|$T$|$m$|Middle|Incoming rank|Outgoing rank|Upper bound|
|---:|---:|---:|---:|---:|---:|
|7|0|47212|22821|24381|10|
|7|1|3607|2180|1425|2|
|7|2|57|43|14|0|
|9|0|234834|96723|138111|0|
|9|1|20618|10199|10393|26|
|9|2|503|303|200|0|

Adding the three positive levels at $T=11$ gives
$$
                 (10+2+0)+(0+26+0)+(0+12+1)=51.
$$
For every permitted $a_7$ the higher-count lifts, when they exist, give at most one scalar cohomology class, by exactness at counts eleven and fifteen. Passing to the absolute class can only lower this dimension. In particular no injectivity of a chosen scalar splitting into the full frame cohomology is needed.
