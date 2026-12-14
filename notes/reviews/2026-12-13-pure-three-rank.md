# Independent two-loop check in relative degree three

Both the [restricted rank calculation](../../explore/physics/3d-induced-level/pure_three_rank.md)
and the [opposite double charge proof](../../explore/physics/3d-induced-level/pure_three_resonance.md)
pass. This is a check of the $E_3$ statement at counts $a\ge6$ for real
nonzero charges of unequal magnitudes.

## Why the small matrices suffice

After the marked dependence is removed by the two-curl test, the
annihilator of $X_1 X_2 Y_1 Y_2$ under differentiation consists
precisely of sums with at least one exponent zero. A marked jet of
order one produces the missing scalar slot. The full gauge variation
of such a representative has partner indices at most one. Zero curl
at order one makes the coefficient pair a common multiple of
$(q_i\phi_{i,1})_i$, removed by $B_2$. At order zero use an extra
pole on the same species. With the other pole simple there is no
other contribution to this order from an undifferentiated $B$.
The two-ghost remainder then has no positive $B$ by closure under
partner replacement and is a simple-pole term. The classical lift
theorem makes the last gauge obstruction zero. Terms at different
overall derivative orders are independent in the coefficient
complexes. This justifies the restricted source.

In the output the three-$B$ term has two marks and no ghosts.
Its primitive uses the other species' squared charge divided by six,
since the mixed term of $D B_2$ is $-2q_i\phi_{i,1}\psi_{i,1}$.
The same-species wedge vanishes. The zero-jet terms cancel using
one extra pole in the primitive. To check the residual list, removing
a $B_2\psi_{i,0}$ by $B_2/p_i$ may leave $\psi_{l,1}/p_i$ and
$\psi_{i,2}$ but no new $B_2\psi_{l,1}$. The latter pair is removed
by $B_2^2$ since closure forces the same common multiple as above.
Now a term $\psi_{l,1}/p_i$ has no competitor in its
$\psi_{i,0}\psi_{l,1}$ equation. Remaining extra poles on partner
index zero require exactly the symmetric matrix of coefficients
after dividing row $i$ by $q_i$. A second extra pole supplies it,
including on the diagonal. The simple gradient then needs only
one $B_r$ for $r\ge2$ or a single extra pole. Thus no $B_1$ is
needed. A nonzero highest overall derivative in the final
two-ghost coefficient would have a term with a $B_1$ among the
at least four unmarked positions. This excludes a cancellation
from a different derivative order. Exactness of the gauge tests
therefore suffices for a primitive in the displayed list.

## Independent matrices

The [replay](2026-12-13-pure-three-rank.py) uses the ordinary
[polynomial differential](../../explore/physics/3d-induced-level/derivatives.py).
After deleting scalar constants its action on added powers is
affine in their multiplicities since a fan consumes at most one.
At negative exponents $(-x,-y)$ the linear combination of samples
at $(0,0),(1,1),(1,2)$ has coefficients $(1+x,y-2x,x-y)$.
Flavour recovers the poles. All entries in divided powers agree
at $a=6,7$. The source has at least five undifferentiated $B$
letters and consumes at most three, the target has at least two
and consumes at most one. This also proves count independence.

For $n=J-a=7,8$ eliminate over the rationals in $b=v/u$ using
only units after inverting
$b(b^2-1)(b+2)(2b+1)(1+b^2)$. Where a single column is left,
a unit greatest common divisor suffices. This avoids checking
any extra real quadratic root separately. The [receipt](2026-12-13-pure-three-rank.json)
records pivot and cancellation factors and both ranks.

| $n$ | nonresonant diagonal and combined | $b=-1/2$ diagonal and combined |
|---|---|---|
| 6 | | 226, 226 |
| 7 | 392, 394 | 391, 394 |
| 8 | 616, 619 | 615, 618 |
| 9 | | 914, 917 |
| 10 | | 1293, 1296 |

## Opposite double charge

For $b=-2$ the replay acts directly on the full Taylor product
and the stated primitive, with no use of the simplified contact
or scalar fan formulas. It verifies classical closure, removal of
all two-partner terms, and simple poles for every remaining
positive partner index. At $m=4$ the four ghost contributions in
order are
$$
 -2846/1365+6376/585+144/91-232/585=10.
$$
The same sum is ten at every tested $4\le m\le9$.

For the uniform proof, the four coefficients of the gauge cycle
have degree $m+2-j$, the degree of the corresponding curl
coefficient. Pairing requires the factor $j!$ precisely once.
The distinguished scalar slot of exponent $d$ supplies
$(d+1)d!$, so its weight is
$j/((2d+1)(2d+2j+1))$. This is half the integral of
$t^{2d}(1-t^{2j})$ from zero to one. Replacing that slot by $t^2$
leaves $M=0$ and turns $1-t^{2j}$ into $-h_j/q_V$.
Consequently each distinguished-slot sum vanishes. Along the
line $Y_2=z$ through the specified point, the cycle identity
gives the derivative of its first coefficient as minus its second
value, namely $-2$. The two remaining contacts give
$-14/5+64/5=10$, independently of $m$. The one-ghost generators
carry indices at least five there, so they cannot change this
test. This verifies the removal of the entire possible tail.

~~~sh
python3 -B 2026-12-13-pure-three-rank.py | cmp - 2026-12-13-pure-three-rank.json
~~~
