# Exact degree-three two-loop row away from the opposite double charge

In the [zero-level two-loop setting](pure_three_d2.md) assume
real nonzero charges of unequal magnitudes. Put $b=v/u$, $n=J-a$
and keep $a\ge6$. For $b\notin\{-2,-1/2\}$ the answer after
the two-loop differential in relative degree three is
$$
 \sum_n t^n\dim(E_3^{3,a})_{a+n}
      =\frac{t^5+4t^6+t^7}{1-t}.
 \tag{1}
$$
For $b=-2,-1/2$ the series is bounded coefficientwise by
$$
 \frac{t^5+4t^6}{1-t}
 \quad\le\quad
 \sum_n t^n\dim(E_3^{3,a})_{a+n}
 \quad\le\quad
 \frac{t^5+4t^6}{1-t}+\frac{t^{11}}{(1-t)^2}.
 \tag{2}
$$
These are statements on the page $E_3$. They do not assume
degeneration there.

## Restricting the source

Use the comparison with double poles of [the classical
calculation](pure_three.md). It is an isomorphism at the source
and injective on the two-loop target, even at $a=6$.
All words below have both scalar poles. An extra pole means an
additional factor $p_i^{-1}$ for either species $i$, beyond
$1/(p_1p_2)$. The positive scalar jets are fixed in number by
flavour neutrality. Use $B^r/r!$ for the undifferentiated $B$
positions and charges $q_1=1,q_2=b$.

By the [two-curl test](pure_three_d2.md#the-source-and-the-two-curls)
a surviving curl must be independent of the marked variable.
After removing the incoming images, the remaining possible
generators before overall differentiation are as follows.

| $n$ | curl generators | one-ghost generators |
|---|---:|---:|
| 5 | 0 | 1 |
| 6 | 2 | 2 |
| 7 | 1 | 2 |
| 8 | 1 | 2 |
| $\ge9$ | one at resonance only | 2 |

Here we retain the two one-ghost generators for every $n\ge6$,
including those already known to be detected by the outgoing
test. The generators are $A_0c_{n-2},A_1c_{n-3}$ whenever the
ghost index is at least three. At $n=5$ we may ignore the
lowest nonconstant curl since an incoming image with exactly
this curl and all its derivatives is already in the kernel.

Each admissible curl independent of the marked variable has
a representative with only $\psi_{i,1}$ and simple poles in its
partner part. Indeed the dual relation $M$ at marked variable
zero is $X_1X_2Y_1Y_2$. A polynomial functional annihilating
its multiples uses at least one scalar slot of exponent zero
in every monomial, hence a factor $\lambda_i=\phi_{i,1}$.
These are exactly the curls of the stated representatives by
[the one-mark formula](pure_three.md#classifying-the-one-partner-terms).
The one-ghost correction can be restricted to the following
types, recording only positive $B$ slots and extra poles:
$$
 (\varnothing,0),\qquad (B_2,0),\qquad (\varnothing,1).
 \tag{3}
$$
To check this, the gauge variation on a fixed ghost has positive
partner coefficient only at index one. Its curl vanishes, so
the coefficient pair is a common multiple of
$(q_1\lambda_1,q_2\lambda_2)$ by coprimality. Remove it by the
partner replacement of $B_2$, then remove the remaining
zero-index partner by an extra pole and an undifferentiated
$B$. The resulting two-ghost term is $\delta$-closed, with no
positive $B$ slots except possibly $B_2$. Its $B_2$ coefficient
vanishes by the $\psi_{i,1}$ term of $\delta B_2$ and the
remaining terms must have simple poles by $\delta$-closure.
They have a simple-pole gauge primitive because the original
curl lifts by [the classical result](pure_three.md#constructing-the-lifts-in-all-higher-degrees).
Indeed the gauge complexes split by overall derivative order,
so no total derivatives are needed for this primitive.
This proves (3). Conversely the one-ghost classes represented
in this restriction have no additional overall-derivative
generators. If the partner curl vanishes, the same $B_2$ and
extra-pole primitive removes the partner component, leaving
only simple-pole ghosts with no positive $B$ slots.

## Removing the two-partner output

For a source partner term with coefficient $F_i$ on
$\psi_{i,1}$, suppress the common simple denominator and the
divided power of $B$. Write $h=a-2$. The three-$B$ fan is
the only source of a ghost-free term. Including the divided
power and denominator, it gives
$$
 -\frac{B^{h-2}}{3(h-2)!p_1p_2}
 \sum_{l,i}q_l^3\lambda_l\psi_{l,1}\psi_{i,1}F_i .
$$
This is the $\delta$ of
$$
 \frac{1}{p_1p_2}\left(
 \frac{B^{h-2}B_2}{(h-2)!}
 -\frac{B^{h-1}}{(h-1)!}\sum_l\frac{\phi_{l,2}}{p_l}
 \right)\sum_i\frac{q_{3-i}^2}{6}\psi_{i,1}F_i .
 \tag{4}
$$
Indeed the first part of $\delta B_2$ with partner index one
gives the factor $-2q_l\lambda_l$, and the equal-species
products vanish. The part with partner index two loses a pole.
The terms with partner index zero cancel against the second
term of (4).

This already settles $n=6$. After subtracting the full
differential of (4), the one-ghost test is in coefficient
degree $n-2=4$, where it vanishes by the [gauge homology
calculation](pure_three_d2.md#the-one-ghost-subspace).
The remaining two-ghost test starts at derivative degree nine,
whereas $n+2=8$. Thus both curl generators at $n=6$ survive,
as do the two one-ghost generators there and the one at $n=5$.

## A sufficient list of primitives

For the remaining finite tests we give details ensuring that a
rank on a restricted list computes the full obstruction.
Use the following positive $B$ slots and extra-pole counts for
primitives in the target. Allow all nonnegative partner jet
indices or positive ghost indices unless specified.

| odd letter | allowed slots and extra poles |
|---|---|
| $\psi_{i,d}$ | $(\varnothing,0)$ |
| $\psi_{i,1}$ additionally | $(B_2,0),(\varnothing,1)$ |
| $c_j$ | $(\varnothing,0),(\varnothing,1),(\varnothing,2),(B_r,0)$ for $r\ge1$, $(B_2,1),(B_2 B_2,0)$ |

After subtracting (4), the one-ghost term is $\delta$-closed.
Before taking its curl one may reduce it to a simple-pole term
with no positive $B$ slots by the listed primitives. Here are the
details. The one-ghost outputs of the fan and cycle on the
restricted input, including differentiation of a denominator,
and the gauge part of (4), have only the following types.

* With a positive $B$ slot, it is $B_2$ and the partner index is
  zero or one, with simple poles. Indeed the only spectator
  positive $B$ comes from (3) or (4).
* With one extra pole and no positive $B$, the partner index is
  zero or one. The differentiated denominator leaves the original
  partner at index one. A three-$B$ fan on an extra-pole ghost
  also gives index one.
* Other terms have simple poles and no positive $B$.

First remove any $B_2\psi_{i,0}$ by a primitive with $B_2$ and
one extra pole. Next the $\psi_{1,1}\psi_{2,1}$ coefficient of
the cycle equation forces the $B_2\psi_{i,1}$ pair of coefficients
to be a common multiple of $(q_i\lambda_i)_i$. Remove these
by $B_2^2$, then any resulting $B_2\psi_{i,0}$ by the previous
step. Neither extra-pole primitive produces a new $B_2\psi_{i,1}$.
They may produce simple-pole terms at partner index two, which are
allowed. From here on there are no positive $B$ slots.
The remaining extra-pole terms with partner index one vanish by
the $\psi_{l,0}\psi_{i,1}$ equations. Those with partner index
zero are removable by a primitive with two extra poles. Indeed
if their coefficients on $\psi_{i,0}/p_l$ are $R_{il}$, then
$q_l R_{il}=q_i R_{li}$ from the two distinct partner indices
of species. Thus the mixed double extra pole and the two
repeated ones supply exactly these coefficients.

The simple marked term now gives the test in $H_G^1(H_\delta^1)$
of [the previous argument](pure_three_d2.md#the-one-ghost-subspace).
It uses no overall derivatives. If it vanishes, choose a simple
marked gauge primitive with no overall derivatives, using the
splitting there. The remaining zero curl at each ghost is a
gradient. The [simple gradient count](level_three_lift.md#exact-solvability)
or its largest-index proof supplies one $B_r$ with simple poles
for its positive partner coefficients and one extra pole for
index zero. Subtracting the full differentials leaves a
$\delta$-closed two-ghost term. Its only possible positive $B$
slots are single $B_r$ with $r\ge2$, or $B_2^2$, or $B_2$
with one extra pole. Here we never needed the allowed $B_1$.
Any such $\delta$-cycle is a sum of overall derivatives of
simple-pole bilinear ghost terms by [the double-pole
basis](pure_three.md#reduction-to-two-scalar-poles).
In fact only order zero is possible. A highest positive total
derivative order $d$ would have at top momentum degree the full
$d$th power of the summed $B$ momenta. This contains a term
with $B_1$ since $h\ge4$, whereas none is present.
Thus the last test is the simple two-ghost gauge class.
No hidden further boundaries enter that test since every
gauge-invariant classical one-partner class lifts. Its vanishing
can be witnessed by the listed simple ghost primitives.

This argument also justifies testing each generator weight
separately. In any relation among overall derivatives of the
images, the first test splits by the number of overall
derivatives. On its kernel the same holds for the second test.
Thus a cancellation between different generator weights cannot
affect the ranks. The leading classes and incoming images also
split under differentiation by the source argument above.

## Exact ranks

Let $S$ be the restricted source of (3) and its partner terms,
and $P$ the target primitive list. The matrix of
$$
 (s,p)\longmapsto (Ds,\widehat Q_2s+Dp)
$$
has rank exceeding that of $(Ds,Dp)$ by exactly the desired
image dimension, by restriction to $\ker D|_S$ and reduction
modulo $D(P)$. Every entry with divided powers is independent
of $a\ge6$. Indeed the allowed lists have at most two positive
$B$ or partner slots and the operators consume at most three
undifferentiated $B$ letters. All ordered choices cancel the
divided-power factors. Thus ordinary-power ranks at $a=6$
suffice.

| $n$ | $b$ | $\dim S$ | $\dim P$ | diagonal rank | combined rank | image |
|---|---|---:|---:|---:|---:|---:|
| 7 | nonresonant | 59 | 426 | 392 | 394 | 2 |
| 7 | resonant | 59 | 426 | 391 | 394 | 3 |
| 8 | nonresonant | 93 | 636 | 616 | 619 | 3 |
| 8 | resonant | 93 | 636 | 615 | 618 | 3 |
| 9 | resonant | 135 | 916 | 914 | 917 | 3 |
| 10 | resonant | 189 | 1265 | 1293 | 1296 | 3 |

The [replay](pure_three_rank.py) uses the ordinary-jet fan and
cycle matrices, differentiating each scalar pole by adjoining
one dummy constant scalar, retaining the paths that consume
it and multiplying by the negative exponent. To restore pole
orders on every output use flavour neutrality. Discard outputs
losing either pole.

For $n=7,8$ it eliminates over $\mathbb Q[b]$ with two pivot
orders, logging all nonconstant pivot factors and removed contents.
The computed ranks are valid away from their common zeros.
Swapping the two species preserves both ranks, so one need
only check those common factors whose reciprocal is also a
common factor. The [receipt](pure_three_rank.json) lists them.
After the excluded charges, nonreal roots and the resonances,
only $b^2+4b+1$ at $n=7$ remains. Both ranks are verified
over its quadratic field. A direct check at $-2$ and exchange
cover both resonances.

Subtracting these ranks from the source table proves (1)
using [generation through degree eight](pure_three_d2.md#generation-and-stability).
At resonance the zero-marked-variable curl quotient has one
generator in each remaining weight, and the one-ghost test
alone is injective on undifferentiated weights above seven.
Thus at most one further generator per weight from eleven
onwards is possible, giving (2).

~~~sh
python3 -B pure_three_rank.py | cmp - pure_three_rank.json
~~~
