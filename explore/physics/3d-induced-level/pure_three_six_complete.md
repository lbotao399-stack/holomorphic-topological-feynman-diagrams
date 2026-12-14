# The positive double charge on the sixth page

Use the [sixth obstruction](pure_three_six.md) at count $a\ge10$
with real nonzero charges of unequal magnitudes.
The entire $A_0 c_3$ string dies at order six, **including**
$b=2,1/2$. This resolves the two remaining charge ratios for
this string. The additional condition is compatibility between the
first and second corrections at all marked powers, including those
divisible by both first scalar jets.

## A joint necessary condition

Use signs in which the successive coefficients of a hypothetical
lift are $X,Y,Z,W$. Write $\mathcal C$ for the double curl of
the ghost-free part, in the [marked-slot conventions](pure_three_four.md#two-partner-slots).
For $X=A_0 c_3$ the necessary linear conditions are
$$
 \begin{aligned}
 DY&=-Q_2 X,\\
 DZ+Q_2Y&=-Q_4 X,\\
 \mathcal C(Q_2 Z+Q_4Y)&=0 .
 \end{aligned}                                                    \tag{1}
$$
The last equation follows by applying $\mathcal C$ to the
order-six equation. A classical boundary has zero double curl,
and the spectator $c_3$ is never consumed in $Q_6 X$.
In particular the sixth graph weights drop out.

The [two-step restriction](pure_three_four_lift.md#reducing-the-test-to-two-finite-systems)
gives the lists for $Y$ and $Z$ at excesses seven and nine. We
check that imposing the last row does not require enlarging
them. Replacing $Y$ by $Y+Dv$ changes $Z$ by $Q_2v$ as well
as a possible boundary. In the third equation the change is
the double curl of $(Q_2^2+Q_4D)v=-D Q_4v$. Changing $Z$
by a boundary also gives zero in that equation. The free
classical cycles of $Z$ are retained. Their single-partner
representatives can use simple poles and all partner indices
by the [one-mark theorem](pure_three.md#classifying-the-one-partner-terms).
If an added cycle has a prescribed simple partner part, its
gauge correction can use exactly the target primitive list
by the [simple gradient calculation](pure_three_rank.md#a-sufficient-list-of-primitives).
Its remaining ghost freedom has no effect on the double curl.

Here is a further check for overall derivatives. In the second
equation the required non-cycle partner primitive for $Z$ is
minus the displayed primitive $Y_*$ of the fourth-order test,
formed with the partner part of $Y$. Its subtraction leaves a
partner cycle. On this cycle the double curl of $Q_2$ is a
sum of derivatives of simple two-mark terms by the two-curl
formula. On $Q_4Y-Q_2Y_*$ the same holds by the explicit
fourth-order calculation, which uses only the partner part.
These simple terms depend on no free momentum. At the final
count $a-6\ge4$ there are at least two free positions. The
highest power of their summed momentum distinguishes the
largest derivative order. Descending separates all such
orders. Together with the first two equations this shows
that a lift on any derivative of the string would give a
solution of (1) at the undifferentiated weight.

## Full double curl in the finite matrix

The [calculation](pure_three_six_complete.py) keeps all
59 columns of $Y$ and 426 columns of $Z$. The first two
blocks use the [polynomial continuation](../../../notes/reviews/2026-12-13-pure-three-rank.md#independent-matrices)
on scalar exponents. For the new block only a three- or
five-$B$ fan can contribute, so the input scalars are
spectators. Alternate the two assignments of the odd marks.
On a mark $\psi_{i,d}$ at momentum $z$ the operator is
$$
 \frac{(-1)^i}{q_i}\sum_{r=0}^d
 \binom dr z^{d-r}
 \begin{cases}
 \partial_{x_{3-i}},&r=0,\\
 \phi_{3-i,r},&r>0,
 \end{cases}
$$
where the extra poles $p_i^{-1-j}$ use coordinates $x_i^j/j!$
and the species labels are $1,2$. An undifferentiated scalar
therefore lowers one extra pole or kills the term.
Keep all output monomials on all powers of both marked variables.
Multiply the whole last block by $b^2$ to clear the two charge
denominators. The replay uses $a=10$. With divided powers
the entries are independent of larger counts. In particular
$Y$ has at least seven undifferentiated $B$ letters and $Z$
at least four, enough for their respective fans.

The [ranks](pure_three_six_complete.json) are as follows.

| $b$ | Homogeneous matrix | With column for $X$ |
|---|---:|---:|
| $2,1/2$ | 399 | 400 |
| $-2,-1/2$ | 398 | 399 |
| $3$ | 399 | 400 |

The rank increment one excludes the lift at either positive
double charge. The other rows check agreement with the
previous obstruction. The argument at all other real ratios
is the [polynomial contradiction](pure_three_six.md#a-necessary-condition-on-the-first-correction)
and the negative-double test there. Thus no member of the
one-ghost string survives through order six.

~~~sh
python3 -B pure_three_six_complete.py | cmp - pure_three_six_complete.json
~~~
