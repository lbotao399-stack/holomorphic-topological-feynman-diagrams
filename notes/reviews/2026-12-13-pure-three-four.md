# Fourth-order double curl and the two low ghost lifts

I checked the [two tests](../../explore/physics/3d-induced-level/pure_three_four.md)
and the [one-ghost extension](../../explore/physics/3d-induced-level/pure_three_four_lift.md)
for real unequal-magnitude nonzero charges at count $a\ge8$.
The [replay](2026-12-13-pure-three-four.py) applies the
[full fourth-order routine](../../explore/physics/3d-induced-level/special_fourth.py)
and the second-order routine on ordinary jets before taking the
two curls. It uses the [preceding localized rank check](2026-12-13-pure-three-rank.md).
The [receipt](2026-12-13-pure-three-four.json) gives the unspecialized
coefficients and rank increments.

## Two partners

In the no-ghost output a fan must consume only $B$ letters, with
one partner and one scalar emitted. Thus the coefficient of the
original partner passes unchanged through these fans. The program
keeps both possible initial species separately and acts also on
the two parts of the correction $Y_*$. For an extra pole, write
$p_i^{-2}$ as $x_i$ in units of $p_i^{-1}$. Each marked curl
of order $d$ and species $i$ acts on the remaining coefficient
by
$$
 \frac{(-1)^i}{q_i}
 \left(z^d\partial_{x_{3-i}}+
       \sum_{j=1}^d \binom dj z^{d-j}\phi_{3-i,j}\right),
 \qquad i=1,2.
$$
Use this twice and alternate. All positive $B$ slots, third
scalar jets and extra poles disappear. With $F_1=A,F_2=E$ and
the first two scalar jets $(l,r),(m,n)$ the result is
$(z_1-z_2)(L+(z_1+z_2)M)$, where
$$
 M=-\frac{lr(b^2-1)}{10b}(Ab^3r-El),
$$
$$
 L=-\frac{b^2-1}{90b}
 \left(9Ab^3lnr+Ab(4b^2-1)mr^2+
 E(b^2-4)l^2n-9Elmr\right).
$$
Thus specializing $l=0$ and $r=0$ gives exactly the stated
two obstructions. A change of the correction by a partner cycle
has curl divisible by $lr$ before overall differentiation.
The free $B$ positions at count $a-4$ distinguish the highest
derivative order. This validates the tests also for linear
combinations of derivatives. The quartic gauge identity and
the two degree-three monomials agree under direct elimination
in the four scalar variables. The identity, followed by the
quartic recurrence, supplies all indices from four on. Its
$h_4$ coefficient is one, including at the four exceptional ratios.

## One ghost

In the one-ghost subspace, vanishing of the fourth double
curl forces the correcting partner to have curl independent
of its marked variable. The first lifting equation is
inhomogeneous, but its one-ghost right side has only partner
index one, no positive $B$ slot and simple poles. Thus the
same $B_2$ and extra-pole reduction applies as in the
preceding rank check. The fourth-order term on a ghost source
has at most a simple-pole partner of index two in the one-ghost
output. The two-ghost output has no positive $B$ slot.
These introduce no new primitive types in the second lifting
equation. Once the two-ghost class vanishes the listed primitives
suffice, as there are no higher ghost components. Both tests
therefore split by derivative order, including in the presence
of choices of the intermediate lift.

For a simple denominator the continuation to exponents $(-1,-1)$
uses twice the ordinary polynomial calculation with no constants
minus the calculation with one of each. It is exact since only
one scalar can be consumed. At $n=5$ append the column
$(Q_2 X,Q_4 X)$ for $A_0 c_3$ to the coupled lifting matrices.
At $n=6$ append both columns for $A_0 c_4,A_1 c_3$.
Their entries agree at $a=8,9$. Divided powers cancel the
ordered choices for all larger counts. Unit pivots in the
previous localization, with an invertible Bézout row operation
at $n=6$, give the ranks below. The replay also checks each of
$2,-2,1/2,-1/2$ directly.

| $n$ | Ratio | Before | After |
|---|---|---:|---:|
| 5 | All allowed | 394 | 394 |
| 6 | $-2,-1/2$ | 618 | 620 |
| 6 | Other allowed | 619 | 621 |

This confirms survival through order four of the first line and
loss of both new one-ghost generators at the next weight.
It leaves the mixed partner case at the exceptional ratios
to a separate test.

~~~sh
python3 -B 2026-12-13-pure-three-four.py | cmp - 2026-12-13-pure-three-four.json
~~~
