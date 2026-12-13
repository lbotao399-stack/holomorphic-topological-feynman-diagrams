# Opposite arms and the first nonzero current

Consider the opposite pair of edges with both pairs of external
vertices on them. This means case 6 or 55 of the
[classification](classification.md), including both placements of the
two innermost vertices. Let $k>n\ge0$ be their numbers of layers,
$2h+1=k+n$ and $L=2h+4$ the loop order. A **split** below means
one terminal vertex on each innermost path, the square domain. An
unsplit terminal pair has both vertices on the same path in their
given order, the triangle domain. At $n=0$ the second pair lies
on an ordinary chain, always unsplit.

**Theorem.** At $L$ congruent to two modulo four, every one of the
$2L-6$ opposite-pair graphs has nonzero bare polynomial. Its only
momentum factor is
$$
 [p_0,p_1]^{h+2}[p_3,p_2]^{h+2}.
$$
At $L$ divisible by four every bare polynomial in this family
vanishes. Among original current products the least length giving
a nonzero polynomial is one, except that it is two when *both*
pairs are split. These statements concern the geometry before color
summation. The length counts original edge occurrences.

## Rational density

Use the [normalized momentum coordinates](../base.md) and the
[canonical directions](classification.md). The transverse coordinate
is the first. For the two tail pairs write $m_1,m_2$ and $m'_1,m'_2$.
Use $X=\prod_{i=1}^k x_i$, $X'=\prod_{i=1}^n x'_i$ with empty product
one. The transverse offsets are $z=X(m_1-m_2)$ and
$r=c X'(m'_1-m'_2)$. This also defines $r$ in the ordinary-chain
case, replacing the two ordinary tails in the earlier core chart.
Set
$$
 Z=T_2 z,\qquad R=T_3 r,\qquad
 \Delta=T_0T_5-T_1T_4 .
$$

For either direction convention the transfer entry of the inverse
metric is $J=-\Delta/U$. Indeed the first transverse tree flow is
zero since each pair sums to zero in that direction. Substitution
in the [two exterior products](core.py) gives
$$
 \Phi=\frac{R\Delta}{UZ},\qquad
 a=3T_2^2T_3^2 Z R\Delta,\qquad
 b=T_2^2T_3^2 Z^2R^2\Delta^2 .
$$
Here $a$ multiplies $1/(U^4 Z)$ and $b$ multiplies $1/(U^5 Z^3)$.
For the ordinary-chain case both $a$ and $b$ acquire the combined factor
$c$. The offset Jacobian is $-c$ and the slot 3 reversal changes the chord orientation.
The identities follow by multiplying out the three by three
adjugate and the nine-form, as checked by check_factors in the
linked code.

The [general contraction](README.md) thus has, after removing
$(2h+1)!!$, the orientation, Gaussian factor and local measures,
the following exact coefficient for the two arms,
$$
 (2h+3)(-1)^n
 \frac{T_2^{2-h+n}T_3^{3+h-n}
       z^{n-h}r^{h+1-n}\Delta^{h+1}}{U^{4+h}} .
$$
Multiply by the extra $c$ above for $n=0$. The same formula holds
at $h=0$, when only $a$ occurs. Including the local measures,
the power of each of $m_1-m_2$ and $m'_1-m'_2$ is $h+1$.
The combined power of $c$ is $h+2$ in both cases. The dependence
on the core times, now including the square root, reduces to
$$
 \frac{T_2^{(n+5)/2}T_3^{(k+5)/2}\Delta^{h+1}}{U^{h+9/2}} .
$$
All other factors have constant sign on each tail chamber. For
$h$ odd the displayed product and both difference powers are
positive off measure-zero sets. This proves nonvanishing and the
claimed momentum formula upon restoring $[p_0,p_1]^L$.

For $h$ even the swap of tetrahedral vertices 1 and 2 fixes the
two marked edge times and negates $\Delta$. It preserves the
projective measure, the determinant and all arm parameters. One may
use the symmetric gauge $\sum T_i=1$ here. This proves bare
vanishing. The two square domains, when present, also have
independent oddness under swapping the two tails of either pair.

## Original-edge witnesses

Take the single balanced assignment
$$
 (p_0,p_1,p_2,p_3)=((1,0),(-1,1),(1,-1),(-1,0)).
$$
In particular $c=1$. The entering transverse currents on the
two original near leads, using the first segment when $n=0$, are
$$
 Y_{2,x}=-H Z+\frac{\Delta R}{U},\qquad
 Y_{3,x}=-H' R+\frac{\Delta Z}{U}.
$$
Here $H=eG^{-1}e^{\mathsf T}$ and $H'=fG^{-1}f^{\mathsf T}$ are the
two diagonal response entries for slots 2 and 3. Both are invariant
under the vertex swap. The terms containing them integrate to zero
against the odd density. If the first pair is split and the second
is unsplit, insert $Y_{3,x}$. In every other case with at most one
split insert $Y_{2,x}$. The remaining transfer term makes the
power of $\Delta$ even, and makes the power of the split tail
difference even whenever present. The resulting integrand has
strict constant sign off the vanishing sets.

With two split pairs every single current has zero integral. At
fixed times, shares and leads each current is affine in the four
tail variables by the linear voltage equations and the series
and parallel lift. No affine term is odd under both tail swaps.
For a length-two witness use $Y_{2,x}$ times the entering current
on the first path of the last layer of the first arm, paired with
the covector $(1,2)$. The latter takes values $1,1,-1,-1$ on the
four momenta. Consequently its current at the entrance to the
last layer depends on the tails only through the two sums.
The first-path current is the share times this entering value
plus the share times $m_1+m_2$, minus $m_1$. Its odd part is
$-(m_1-m_2)/2$. Only the transfer term of $Y_{2,x}$ can be
odd in the second pair. The resulting factor
$$
 -\frac{(m_1-m_2)\Delta R}{2U}
$$
makes all three odd powers even. This is a strictly nonzero
integral. Since the covector is a rational linear combination
of the two coordinates, at least one ordinary two-coordinate
product is nonzero. Conservation at an injected vertex extends
each witness to a nonzero product of any greater length, by
expanding the signed sum of incident currents in either coordinate
with nonzero injection.

The [exact evaluation](opposite.py) integrates the surviving terms
directly. It also computes the zero from the signed binomial sum
when $h$ is even, independently of the vertex argument.

## Independent evaluation

The [second implementation](opposite_check.py) lifts the sixteen
tree flows to original currents and evaluates the scalar and gamma
factors independently of the lead recursion. The [checks](opposite_checks.json)
include 870 grounded solutions, 1,740 terminal-current comparisons,
1,960 cancellations on double splits and the 200 bare and 90 marked
integrals in [the archive](opposite.json). The latter is in the
canonical orientation, as rational coefficients in increasing
order of $\pi^{L/2},\pi^{L/2+2}$.
