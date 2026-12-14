# Direct ten-action test for the simultaneous primitives

[Proof](../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/planar-nine/simultaneous.md) ·
[Independent computation](2026-12-13-simultaneous.py) ·
[Output](2026-12-13-simultaneous.json)

I checked the coupling counts, the ordered odd signs and the
differential on the entire indicated family. The result concerns
the four restrictions with three, five, seven and nine forms.

The two seeds have four vector slots and five form slots. If
$m$ is the resulting form count, exactly $(m+5)/2$ of the ten
actions must convert vector coefficients into form coefficients.
Each adds a momentum and one power of $g$. Therefore the nine-form
term contains $g^7$ and 26 momentum powers. Together with its
nine potentials this requires 21 transverse covectors. The six
transverse momenta must occur twice each, leaving no further
transverse momentum powers.

For each ordered list of nine form inputs I applied the ten
generators in increasing order to the tests, one at a time.
At each application I used the actual number of odd preceding
slots to obtain the sign. This avoids the generator shuffle
table. Each of the four vector slots of the seed must change
exactly once, and the two transverse form slots of the seed
cannot change. The remaining three slots carry the moving
polarizations through all six other actions. Retain the four
five-variable determinants with their original factor orders.

The direct signs agree with the shuffle rule. On a term whose
slot counts are $n_i$, the parity difference is
$\sum_{i<j} n_i n_j$. Exactly four counts are odd, so this
difference is even. Summing the 720 transverse assignments
for each of the six planar orders gives respectively
$(-144,-72)$ and $(-24,-48)$ at $g=1$. The two rows after
summing the planar orders are
$$
 \begin{pmatrix}-864&-432\\-144&-288\end{pmatrix},
 \qquad \det=186624 .
$$
For the two test values $(U,V)=(-288,0),(0,72)$ this yields
$(3U-2V,3U/2-4V)$.

The ten actions give the top exterior product of the constant
two-form generators because the total momentum vanishes.
It is killed by each such generator. A constant form insertion
also vanishes since the external momentum order on potentials
is always at least two. These two properties imply the Ward
equations on the differential by Cartan's formula.

In the differential, a planar-transverse fusion produces a
planar vector. Replacing that vector by a potential independent
of the other two planar potentials and acting by its dual
two-form kills this term. In a planar-planar fusion keep the
whole vector at its conserving momentum. If $t$ is its transverse
part and $b$ is dual to the auxiliary potential $\alpha_0$ with
$\alpha_j(b)=0$, the needed orientation is
$$
 (-\iota_t\iota_b\omega)\wedge\alpha_0\wedge\alpha_j
       =-\alpha_j(t)\omega,\qquad
 \alpha_j(t)=-g[kl]W .
$$
The second minus sign moves a planar momentum across a potential.
The auxiliary variation at position zero has one preceding odd
input. Moving it across the Ward equality gives a positive sign.
The fusion and Lie derivative terms therefore add. I expanded the
planar factors in the three independent determinants
$[12],[20],[01]$ and verified $L+H=7R$ identically.
The resulting multiples give the two claimed primitives.
The [minor transfer](2026-12-13-planar-one.md#check-of-the-intermediate-form-counts)
applies on all four families because the differential obeys
the constant two-form equations. No claim of equality on
unrestricted momenta is needed for these tests.

~~~sh
python3 -B 2026-12-13-simultaneous.py | cmp - 2026-12-13-simultaneous.json
~~~
