# Two-loop lifting in undeformed $\mathcal N=4$ Yang–Mills theory

[LLC, concluding questions](../../../../sources/LLC_main.tex#L4742)
asks whether lifting beyond one loop occurs in this theory.
The [quantum-lifts $G_2$ calculation](https://github.com/lbotao399-stack/quantum-lifts-results/blob/89c6476a8b36e419f9e6c550fc71c69989f712ef/algorithms/g2_d2_20261219/README.md)
already gives a positive answer at level 36. Its length-thirteen
singlet has charges $(6,6,6;0,0)$ in the order used here, and
both terms contribute on the reported dual.

Here the gauge group is $SU(2)$. The [original census](https://github.com/lbotao399-stack/quantum-lifts-results/blob/89c6476a8b36e419f9e6c550fc71c69989f712ef/data/N4_SU2_levels.csv)
covers all levels through 33. The
[threshold products](https://github.com/lbotao399-stack/quantum-lifts-results/blob/89c6476a8b36e419f9e6c550fc71c69989f712ef/supplement/supplement.tex#L2241-L2273)
use the closed core $O_0$. Below the core is excited, the first
example has level 52, and the detecting functional vanishes on
the direct two-loop fan.

Use the [ordered primary $O_m$, odd translations $L_i$ and gravitons
$(w_2)^i$](README.md). At each excitation $m\ge1$ take **two**
gravitons, with all flavours and all eight odd translates. On this
48-dimensional space the [first differential](dressing.md) is zero
and the second differential is injective. The targets include jets.
The result concerns the perturbative supercharge in the
[normalization of LLC](../BPS.md#1-conventions).

For example the untransformed state $\big((w_2)^3\big)^2O_1$ and
its partner have the following sectors. Here the first three
entries count the odd coordinates, the next two count the plus and
minus derivatives, and the subscript is the length $Y$.

$$
\begin{aligned}
 (8,8,10;0,0)_{13}&\xrightarrow{d_2}(6,6,8;2,2)_{12},\\
 (E;R_1,R_2,R_3;J_L,J_R)
 &=\left(\tfrac{39}2;\tfrac32,\tfrac32,\tfrac72;\tfrac{13}2,0\right)
 \longrightarrow (20;2,2,4;6,0).
\end{aligned}
$$

Both have $2(E+J_L)=52$. This is an example at level 52. A lower
bound on the level of all possible two-loop lifts would require
other sectors.

## The two equations

It suffices first to take the last translate
$V=\big((w_2)^3\big)^2 L_3 L_2 L_1 O_m$.
Write $X,Z$ for the first and second corrections after the
[rescaling](../BPS.md#1-conventions) by the powers of
$-i/(32\pi^2)$. Vanishing of $d_2[V]$ is equivalent to simultaneous
solvability of

$$
\begin{aligned}
 \widetilde Q_0 X+\widetilde Q_1 V &=0,\\
 \widetilde Q_0 Z+\widetilde Q_1 X+\widetilde Q_2 V&=0 .
\end{aligned}
$$

Indeed the first equation has a solution by the
[two-graviton primitive and marked product](dressing.md).
Changing $X$ by any classical cycle accounts for the full quotient
by $\operatorname{im}d_1$ in the second equation. Changing $V$
by a classical boundary can be undone by subtracting a full
quantum boundary. The input and correction sectors are

| | $Y$ | $(\theta_1,\theta_2,\theta_3)$ | $(n_+,n_-)$ |
|---|---:|---|---|
| $V$ | $11+2m$ | $(7+2m,7+2m,9+2m)$ | $(0,0)$ |
| $X$ | $10+2m$ | $(6+2m,6+2m,8+2m)$ | $(1,1)$ |
| $Z$ | $9+2m$ | $(5+2m,5+2m,7+2m)$ | $(2,2)$ |

These are forced by the grading. The two equations have deficits
$(Y-\theta_i)_{i=1,2,3}=(5,5,3)$ in their respective target lengths.
The triple translate is an $SL(3)$ singlet and $(w_2)^3$ is a
singlet under the $SU(2)$ rotating flavours 1 and 2. All three
operators commute with this group, colour and right spin by
invariance of the Berezin integral, structure tensors and derivative
contractions. Averaging a putative solution therefore gives a
solution invariant under these three $SU(2)$ groups. Each sector
is finite-dimensional.

## A functional on the two equations

The [112 rows](second.tsv) give two coefficient functionals $A,B$
on the first and second equations. Use the order of the word
as printed. For example `13h-` is the minus derivative of $x_{13}^h$
in the [colour basis](ward.md), and `123f++` would be the second
plus derivative of $x_{123}^{\mathrm f}$. Complete the word with
$x_{123}^h$ to length $11+2m$ on the first equation or $10+2m$ on
the second. A negative number of copies gives the zero functional.
Multiply the extracted coefficient by the polynomial in that row,
in ascending powers of $m$, and add within each equation.

| Functional | Positive derivative orders on its letters | Rows |
|---|---|---:|
| $A$ | $1,1$ | 47 |
| $B$ | $2,1,1$ | 2 |
| $B$ | $1,1,1,1$ | 63 |

The [exact identities](second.log) on the simultaneous singlet subspaces are

$$
 A\widetilde Q_0+B\widetilde Q_1=0\quad\text{on }X,\qquad
 B\widetilde Q_0=0\quad\text{on }Z .
$$

On any input without jets, $\widetilde Q_2$ makes just two
differentiated letters. Hence $B\widetilde Q_2 V=0$. In particular
the detection of the lift uses the forced first correction. For
any singlet solution of the first equation,

$$
 B\big(\widetilde Q_2 V+\widetilde Q_1 X\big)
 =-A\widetilde Q_0 X=A\widetilde Q_1 V .
$$

### Four input coefficients

In the following table complete each word by
`13e 13h 13f 23e 23h 23f` and enough `123h` to reach the length
of $V$. The second column divides the row of $A\widetilde Q_1$ by
$12m(m+1)(2m+1)$. The last divides the coefficient in $V$ by
$2560\cdot4^m(m+3)(2m+5)$. The transposed row has no other
coefficients.

| Word | Transposed row after division | Input after division |
|---|---:|---:|
| `12e 12h 3h 123f` | $(m+1)(2m+1)$ | $-2$ |
| `12e 12f 3e 123f` | $-(2m-1)$ | $1$ |
| `12h 12f 3e 123e 123f` | $-1$ | $-1$ |
| `12h 12f 3e` | $(m+1)(2m+1)$ | $0$ |

The contraction is

$$
\begin{aligned}
 -2(m+1)(2m+1)-(2m-1)+1&=-4m(m+2),\\
 A\widetilde Q_1 V
 &=-122880\cdot4^m m^2(m+1)(m+2)(m+3)(2m+1)(2m+5).
\end{aligned}
$$

It is $-247726080$ at $m=1$ and nonzero at every $m\ge1$.
This contradicts the two equations.

## Verification over the rationals

The following steps specify the finite certificate check
[second.py](second.py). They do not require solving a system for
$X,Z$.

1. **Transpose.** For each distinct unordered pair of output letters,
   remove it and place it at the front with its Koszul sign. Look up
   every input letter for $\widetilde Q_0$ or input pair for
   $\widetilde Q_1$ giving this pair in the
   [component formula](../n4su2.py). Put those inputs at the front,
   sort again and include this second sign. For each distinct input
   letter occurring $s$ times among the selected inputs and $t$ times
   in the reconstructed word multiply by $\binom ts$. This counts
   all possible choices of differentiated factors. An odd repeat
   gives zero. The lookup includes differentiated ghosts, all
   derivative orders through four in the classical variation and
   through two in the input to the first fan. Higher orders cannot
   contribute by the derivative counts. At $m=1$ the full forward
   operators check the four single-row transposes on 148, 3, 88
   and 4 distinct reconstructed inputs, respectively.
2. **Singlets.** On any of the three groups let $E,F$ denote the
   two opposite root derivations. On right spin $E$ turns a minus
   derivative into a plus derivative, with multiplicity. On flavour
   it replaces 1 by 2 in the ordered subset. In colour use the
   infinitesimal action of $e$. In each case $F$ is the opposite
   substitution or the action of $\mathrm f$. For any coefficient
   row $p$, use the following finite reduction, with transposes on
   coefficient rows:

$$
 p\ \longmapsto\
 \sum_{\substack{j\ge0\\\mathrm{root\ string}}}
 \frac{(-1)^j}{j!(j+1)!}(E^{\mathsf T})^j(F^{\mathsf T})^j p .
$$

   Here $j$ counts the root operations until the string ends.
   Its value on every singlet is unchanged since $E$ kills it.
   No completeness property of this reduction is needed.
   At $m=1$ apply it for right spin, flavour and colour to the
   transposed equations with **all colour components retained**.
   The two rows have 150 and 86 terms before reduction, and zero
   afterwards.
3. **Colour at $m\ge2$.** Suppress $x_{123}^h$ and set
   $x_{123}=h$. For an invariant of ordinary field-strength degree
   $k$, use the [orbit derivatives](band.md#restriction-to-a-regular-orbit)
   with $D_E,D_F$ acting on the other letters, including all jets.
   The coefficients with one off-axis letter are $D_E/2,-D_F/2$.
   Those with two off-axis letters, in order $ee,e\mathrm f,\mathrm f\mathrm f$, are

$$
 \frac{D_E^2}{8},\qquad
 \frac{k}{2}-\frac{D_E D_F}{4},\qquad
 \frac{D_F^2}{8}.
$$

   Indeed, writing $u,t,v$ for the $e,h,\mathrm f$ coordinates,
   gauge invariance gives $2t\partial_u=D_E+v\partial_t$ and
   $2t\partial_v=-D_F+u\partial_t$ on the invariant.
   Differentiate once and use $\partial_t=k$ at $(0,1,0)$.
   Divide a repeated second derivative by two. The two root
   orders agree on the weight-zero restriction. These identities
   suffice since only two letters can be selected.
   Add the Weyl mirror of the restricted row with sign $(-1)^k$
   from the omitted letters. This doubles its value on invariants.
   Apply the reductions for right spin and flavour. The residuals
   of both rows vanish.
4. **Degree bound.** For $m\ge2$ every listed word fits the target.
   On removing a pair in the transpose, there is no missing
   contribution from a potential output $x_{123}^h$ with exponent
   zero. The first fan makes two jets. A classical split producing
   an ordinary $x_{123}^h$ needs a ghost and no row contains one.
   Thus the list of merges stays fixed as $m$ varies. The five
   powers above the constant term in the table give degree at
   most five. Selecting at most two ordinary field strengths
   increases the degree by at most two. Equivalently a radial
   derivative gives $k$, two give $k(k-1)$, and the mixed orbit
   coefficient above is affine in $k$. Here $k$ changes by two
   when $m$ increases by one. The Weyl parity and reductions are
   constant. The eight exact tests $m=2,\ldots,9$ prove the
   identities, including the four-entry transposed row, by
   polynomial interpolation.
5. **Primary.** Every $L_i$ kills $f\cdot f$, so the translation
   acts only on the remaining factors.
   In the [three terms of the primary](README.md#the-primary)
   the prefactors have degree at most two in $m$. After dividing
   by $4^m$ each selected word uses at most one off-axis pair
   from the spectator squares
   $4((x_{123}^h)^2+x_{123}^e x_{123}^{\mathrm f})$.
   It therefore has degree at most three. Expansion at $m=1,\ldots,6$
   gives the last column of the table.

## Multiplets and survival

The six graviton quadratics form the irreducible symmetric square
of the flavour triplet. Its map on the last translate is injective
by equivariance and the nonzero component just proved.
The odd translations anticommute with the fans and kill each
graviton. In any relation among images choose a set of translated
slots of smallest size and apply the complementary translations.
This kills all terms except those with precisely this set.
Injectivity on the last translates forces every coefficient in
the set to vanish. This proves rank $6\cdot8=48$ for each $m$.

At length 13 the [complete derivative-free basis](spectrum.md)
and [first obstruction](dressing.md) now give

$$
 8\binom63=160,\qquad
 \operatorname{rank}d_1=32,\qquad
 \operatorname{rank}d_2=48,\qquad
 160-32-48=80=8\binom52 .
$$

All 80 are completed products of the threshold multiplet and three
gravitons. No positive-order incoming differential can have
a derivative-free target. This accounts for every such leading
state through length 13. For a larger odd length these 48 images
are a lower bound on the second rank whenever $m\ge1$ occurs
with two gravitons.

Run `python3 second.py` here with `python-flint` and `sympy`.
[Certificate](second.tsv) · [replay](second.log).
