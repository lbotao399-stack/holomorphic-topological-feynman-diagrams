# Relative degree three

In the [quadratic term](../) take the leading relative symbol at degree three in $k=(p_+-p_-)/2$. Its potential covectors $u,v$ alternate. The total excess of the strict vector orders over one is fifteen. For $h$ vector slots and $r$ nonzero pairings $k(v_i)$ use the [primary filtration](../pairings.md) with $a=3$, $\mu=(1,1)$.

The [primary character](primary.py) uses the [degree-five calculation](../five/#dimensions-on-the-filtration) with $5-r$ replaced by $3-r$, hence distinguished momentum degree $1+r$ in the four-variable calculation. Subtract the three quotient dimensions from the [full five-variable character](../dimensions.py) separately at each profile of vector orders. The [results](primary.log) are

| Subquotient | $h=7$ | $h=8$ | $h=9$ |
|---|---:|---:|---:|
| $F_0/F_1$ | 154111 | 689605 | 1696205 |
| $F_1/F_2$ | 259901 | 1606232 | 5211618 |
| $F_2/F_3$ | 99718 | 862378 | 3743475 |
| $F_3$ | 1346 | 26537 | 221911 |
| Total | 515076 | 3184752 | 10873209 |

The [five- and six-slot projections](tail/) give
$$
                  26537=1326+21075+4136.
$$
Thus the cohomology of $F_3$ at eight slots is zero. For any closed degree-three symbol take a rational section of the image of the projection from cycles to $F_0/F_3$, fixing pivots once. The difference from that section is a closed symbol in $F_3$ and is the bracket of a seven-slot symbol there. Lift the latter by [formula (1)](../four/lift.md) with $d=3$ and add the lift to the [power-seven generator](../#ranks). This prescription retains the forced terms in $F_3$, including both lower relative degrees from transport, the change to $A''_4$ and both terms in $Y''$. Apply this to the physical coefficient after the [degree-five reduction](../five/#one-pairing-and-the-full-primitive) and the [degree-four primitive](../four/#the-coupled-bracket).

Run `python3 -IB primary.py | cmp - primary.log` and `python3 -IB tail/replay.py`.

## Coupled tests at two pairings

The [ordered tests](branch/) separate the horizontal and two potential directions. On $F_2/F_3$ the individual incoming and outgoing ranks leave at most eight classes. A projection onto one active potential direction of excess at least five gives the [joint constraint](branch/#two-primary-pairings)
$$
             862378-95035-767335-(3534-3526)=0 .
$$
The exact sequence with $F_3$ therefore gives $H^8(F_2)=0$.

For the actual closed symbol choose a rational section on its projection modulo $F_2$ as above. The difference from its chosen lift is closed in $F_2$. First solve its seven-slot primitive modulo $F_3$, lift and subtract the whole bracket. Apply the preceding $F_3$ primitive to the remainder. Lift both terms to the two potential momenta by the [transport formula](../four/lift.md) and add them to the same [power-seven generator](../#ranks). Thus no independent class supported at two or more pairings remains. This preserves the one-field-strength primitive, the terms forced by the projection and the induced changes at power fourteen.

## The part at one pairing with at least three additional marks

Within $F_1/F_2$ use the [ordered tests](branch/) at a fixed five-dimensional frame. In addition to one nonzero pairing with $k$, count the other polarizations outside the common kernel of $k,u,v$. Take the subcomplex that vanishes on tests with at most two of these additional marks. Indeed the bracket of two polarizations lies in their span. If a fusion loses the primary mark its term is zero already in this quotient. Otherwise the number of additional marks cannot increase. Tests with the two independent transverse components chosen separately suffice by multilinearity, since a transverse polarization can be corrected in the first two directions for generic momenta. Interchanging the two potential directions preserves the test up to the exterior sign.

At eight slots, the [four earlier sets of independent columns](branch/span1.log) bound the dimension of this subcomplex by
$$
       1606232-37669-335032-435695-341881=455955 .
$$
For sectors $130,121,122$ all incoming and outgoing trial columns are in this subcomplex. The required three or four additional marks follow from the dimensions of the exterior products. Their [triangular ranks](low/#rank-leaving-eight-slots) give
$$
 \begin{aligned}
  \operatorname{rank} b_7&\ge 0+29919+774=30693,\\
  \operatorname{rank} b_8&\ge 36243+362286+26733=425262,\\
                 455955-30693-425262&=0.
 \end{aligned}
$$
Thus the subcomplex has zero cohomology at eight slots. Its inverse image inside $F_1$ does too, by the preceding vanishing for $F_2$.

For the actual leading degree-three coefficient of $A''_2$, project cycles modulo this inverse image. Fix a rational linear section on the image of cycles and subtract its value from the coefficient. The difference is a cycle in the inverse image. Solve for a seven-slot primitive in the displayed subcomplex, lift it to $F_1$, and subtract its full strict bracket. Apply the $F_2$ primitive to the resulting difference. Lift the sum by [the two-momentum formula](../four/lift.md), increasing $Z_2$ in the [same order-seven flow](../#ranks). This fixes the projected representative without changing $Y'_1$. The full $d_0$ and $d_2$ changes, including the lower momentum degrees and the two terms in the power-fourteen correction, are made with the new total generator. No independent term at three or more additional marks remains at one pairing.

## The remaining projections

The [tests at zero and one pairing](low/) give incoming ranks at least $138351$ and $241821$, respectively. At zero pairings the [matched directions](low/#matching-the-two-sets-of-coefficients) and [joint high-excess test](low/#the-joint-test-with-high-excess) give
$$
 \begin{aligned}
     551136-131044+131137+3 &= 551232,\\
     10040-10019 &=21,\\
     \dim H^8(F_0/F_1)&\le689605-138351-551232-21=1 .
 \end{aligned}
$$
The last test includes the nineteen pivots from the single-direction calculation. At one pairing the [mixed directions](low/#mixed-directions-at-one-pairing) add one pivot to their individual tests. The [two slots in the same direction](low/#two-slots-in-the-same-direction-at-one-pairing) contribute another $109-56=53$ pivots, in addition to $373770$ from the ordinary columns at $120$. Thus
$$
 \begin{aligned}
 25068+254636+53+373770+36243+647908+26733&=1364411,\\
 1606232-241821-1364411&=0.
 \end{aligned}
$$
This proves $H^8(F_1/F_2)=0$. Use the [crossing from zero to one](low/#from-zero-pairings-to-one) on the same probes. It gives $25069-25068=1$ further pivot **only on the joint quotient**. Consequently
$$
 \begin{aligned}
 \dim(F_0/F_2)^8&=689605+1606232=2295837,\\
 \operatorname{rank} b_7 &\ge 138351+241821=380172,\\
 \operatorname{rank} b_8 &\ge 551253+1+1364411=1915665,\\
 2295837-380172-1915665&=0 .
 \end{aligned}
$$
Since the strict bracket has $b_8b_7=0$, the [two ranks](low/#exactness-at-relative-degree-three) are exact. This removes the last possible class in the image from the full complex. It leaves the separate dimension of $H^8(F_0/F_1)$ undetermined.

## One primitive and its lower terms

For a closed symbol choose its seven-vector primitive modulo $F_2$ by rational elimination. Lift the primitive to $F_0$ and subtract its full bracket. The result is a cycle in $F_2$, so add to that primitive a solution in $F_2$ by the preceding calculation. Lift the sum to the two momenta by [formula (1)](../four/lift.md) with $d=3$, $\sigma=-1$, denominator $2\cdot5=10$. In formula (3) the only remaining summand is
$$
 \frac{\epsilon_i}{2} D\left(C_f(k;A F,G)-C_f(k;F,A G)\right).
$$
Here $f$ is the primitive symbol, $D$ differentiates in the omitted momentum direction at fixed forms, $A$ is its covector wedged with contraction by that vector, and $\epsilon_i=(-1)^{i+1}$ at slot $i$ numbered from zero. Include this term at every omitted slot and the full momentum dependence of the lift. This retains the component in the alternating four-form as well as the degree-two term.

Add the lifted primitive to $Z_2$ in the [total power-seven flow](../#ranks). It leaves $Y'_1$ fixed, changes $A_4$ by $-d_2Z_2$ and includes both terms of the power-fourteen flow. Thus $A''_2$ is closed and has relative degree at most two. The [three-plane primitive](../two/planes/) now applies to its degree-two component. Subtract that lift with denominator six by the same prescription. Formula (3) is empty at two, so the degree-two symbol may be chosen zero for polarizations in the common three-plane while retaining its values elsewhere as changed by the full bracket.

Run `python3 -IB branch/replay.py` and `python3 -IB low/replay.py`. Both accept `--check` for their shorter tests.
