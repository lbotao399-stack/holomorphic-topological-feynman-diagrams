# All ranks of the repeated flavour action

Fix a neutral flavour matrix $M$ and repeat it on finitely many
independent marks in the [rank-one calculation](contacts.md).
The following gives the full cohomology of this auxiliary module
as a module over $\mathbb C[[\hbar]]$. The scalar and dual jet
bases can be changed separately. The result is a vector-space
calculation and does not require a change of basis preserving
translation.

## Active marks

For each label $i$ the even operator
$s_i\partial_L/\partial b_{{\rm aux},i}$ replaces $b_{{\rm aux},i}$
by $s_i$ and kills the other three states $1,s_i,s_i b_{{\rm aux},i}$.
Keep fixed which labels are empty and which are doubly occupied.
For the remaining $R$ labels each has a single letter, either
$b_{{\rm aux},i}$ or $s_i$. Write $U$ for the sum of these
replacement operators. Its summands commute and have square
zero. Thus $U^r/r!$ sums replacements on subsets of size $r$.
For one repeated insertion [the fan formula](contacts.md#exact-fan-contribution)
on this block is the operator
$$
 -\sum_{\substack{m\ge0,\ 2m+1\le R\\\mathrm{even\ loop\ orders}\ 2m}}
 \frac{1}{(2m)!}\left(\frac{\hbar}{2\pi}\right)^{2m}
 (\partial^m\psi_i)(M^{2m+1})^i{}_j(\partial^m\phi^j)
 \frac{U^{2m+1}}{(2m+1)!}.
 \tag{2}
$$
The minus sign compensates moving the odd output past $2m+1$
odd parameters on the selected inputs. Unselected auxiliary
letters are spectators. Moving these to the left commutes with
both sides with the same odd-operator sign. The summands
anticommute because the jet multipliers are odd.

## Active matter pairs

At derivative order $m$ reduce $M^{2m+1}$ in each charge block
by invertible row and column operations. Every nonzero pivot
gives a product of an odd variable and an even variable.
The other jets are spectators. For each paired even variable
$z$ and odd variable $\xi$, fix the exponent of $z$ minus the
exponent of $\xi$. This difference is preserved by (2).
A difference of $-1$ leaves only $\xi$, killed by $\xi z$.
At a difference $j\ge0$ one has the two states
$$
 z^j\longmapsto \xi z^{j+1}\longmapsto 0 .
$$
Both states have the same charge. Keep precisely the blocks
of total charge zero. Call these two-state pairs active.
If none are active or $R=0$, the differential is zero.

Let $p>0$ be the number of active pairs and $m$ the smallest
derivative order among them. Multiplication by their odd-even
products on the $2^p$ states is exterior multiplication on
$p$ generators. The coefficient of one generator at this
least order divides every other coefficient in
$\mathbb C[[\hbar]][U]$. Indeed for order $j\ge m$ the ratio is
$$
 \frac{(2m)!(2m+1)!}{(2j)!(2j+1)!}
 \left(\frac{\hbar}{2\pi}\right)^{2(j-m)} U^{2(j-m)} .
$$
Replace that generator by itself plus the other generators
multiplied by these ratios. This is a triangular automorphism
with triangular inverse, preserving the filtration by parameter
degree. It needs no division by $U$ or by $\hbar$. Only the
one new exterior generator occurs in the differential, with
its original coefficient. In this block only the differential
at filtration step $2m+1$ can be nonzero.

## Multiplicities

On the $R$ two-state marks, $U$ is the raising operator on the
tensor power of the defining $\mathfrak{sl}_2$ module. The
lowering operator reverses the replacements. Their commutator
acts by $2j-R$ when exactly $j$ marks are parameters. Each
irreducible string has one vector at every position from
some $l$ to $R-l$. A power of $U$ from $j$ to $j+2m+1$ is
nonzero on precisely the strings containing both positions.
The two sets of strings containing the respective positions
are nested, since they are both initial segments in $l$.
Their intersection therefore has the smaller of the two
weight multiplicities. Consequently the number of nonzero
diagonal entries of the differential after independent
source and target basis changes is
$$
 \boxed{\displaystyle
 2^{p-1}\!
 \sum_{\substack{0\le j\le R-2m-1\\\mathrm{parameter\ degrees}}}
 \min\!\left\{\binom Rj,\binom R{j+2m+1}\right\}.}
$$
Denote this integer by $d$ in the following dimension formula.
All $d$ entries are $\hbar^{2m}$ times units. Each acts from
a state without the selected exterior generator to one with it.
The cohomology of this block is
$$
 \mathbb C[[\hbar]]^{\,2^{R+p}-2d}
 \ \oplus\
 \left(\mathbb C[[\hbar]]/(\hbar^{2m})\right)^d .
$$
For $m=0$ the second summand is zero. For instance at seven
single marks and two active pairs the data are

| Least derivative $m$ | $d$ | Free rank | Torsion per nonzero entry |
|---:|---:|---:|---|
| 0 | 186 | 140 | none |
| 1 | 74 | 364 | $\hbar^2$ |
| 2 | 18 | 476 | $\hbar^4$ |

[Direct matrices](contacts.py) in the original basis give
$d\max(0,a-2m)$ for the ordinary rank modulo $\hbar^a$ in all
[102 tests](contacts.log). The matrices keep all the higher
terms in (2).

For rank-one ABJM each charge block of $M$ has size two.
A nilpotent $M$ has $M^2=0$, so all higher terms in (2)
vanish. Otherwise a nonzero eigenvalue supplies a pivot at
every order. To realize least order $m$, occupy the unpaired
odd state of every lower pivot, and compensate its total
charge by jets beyond the active range. Both signs of charge
are available. At $R=2m+1$ the displayed multiplicity is
positive. Thus a fixed repeated flavour action detects
unbounded torsion exponents as the number of marks varies
exactly when its matrix is not nilpotent.
