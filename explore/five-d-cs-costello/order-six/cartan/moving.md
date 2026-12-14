# A moving pole in the sixth-power coefficient

The moving real letter $w/v$ in the [five-length rule](five_lengths.md)
occurs with a nonzero simple partial-fraction coefficient on core 64
at rank power six. This concerns the actual signed graph sum with
the shifts in [the triangle calculation](star.md). It does not
assert that the resulting period requires elliptic functions, or
that the integrated physical coefficient is nonzero.

The [independent corank-two proof and replay](../../../../notes/reviews/2026-12-13-cartan-moving.md)
give the exact pole order **ten**. They establish the two higher
vanishings over the rationals and match all 35 cleared polynomial
entries and all twelve Laurent entries using a different grid.

## Setting and result

Of the seven [core 64 placements](post.md), only trivalent index
2135 contributes at this power. Use the triangle in the order
$(0,7,8)$. Its three incident lengths at zero are the first three,
in the edge order of the [census](../census/receipt_10.json).
The fourth and fifth integrations use zero-based edges 14 and 11
respectively. Take all remaining lengths equal to their one-based
edge numbers. The [terminal data](five_lengths.json) are
$$
 V=26539,\quad
 (A_0,B,C)=(117729,300739,222882)/26539.
$$
Keep $t=1$ in the [real path](five_lengths.md#the-real-path), so
$$
 A=A_0+y,\quad x=D=(B+C)A+BC,\qquad
 Q=u^2=v^2+(1+B+C)A,\qquad v^2=B(1+C).
$$
The positive measure in $t,A$ includes the Jacobian $2tD$.
Denote by $R(A)$ the coefficient multiplying $\alpha_1$ after
the three incident length integrations, including $2D$ and
multiplying by $(Vv^2)^{15/2}$. Leave out the common $1/(6\pi^3)$.
These choices make its Laurent coefficients at $A=0$ rational.
The two [computed entries](moving.json) below are reduced modulo
$1000000007$.
$$
       [A^{-10}]R=20066661,\qquad
       [A^{-1}]R=820492939\quad\text{in the field}.
$$

The expansion point is outside the integration interval. At $A=0$,
$a_1=AD/Q$ vanishes simply, whereas $a_2=BD/Q$ and $a_3=C+AB/Q$
are nonzero. The other two angle coefficients are regular there.
Upon setting $\alpha_1=\pi/2-\alpha_2-\alpha_3$, each remaining
angle therefore has the opposite residue. In the coordinate
$s=w/u$, at $s=w/v$ this is again a simple change of local parameter.
Passing to the **positive** measure in increasing $s$ adds a minus
sign since $dA/ds<0$. Hence the residues of the two angle
coefficients in this measure equal the displayed residue after
the same constant normalization. In particular the fractions with
denominator $s-w/v$ in front of the two arctangents both enter
the two-letter rule. These are statements about partial fractions
before any functional identities between iterated integrals.

## Computation

Use the [sharp polynomial](poles.md) after integrating the mark
fractions. Denote its coefficients in the **unshifted** three
incident lengths by $P_m(A)$. Each $m_i\le6$ and $|m|\le11$.
As a polynomial in $A$ every $P_m$ has degree at most 11. Indeed
the two lengths $x,y$ meet at vertex 7, so the total incident
degree bound there applies before the affine substitution above.

In the integral of $\xi^k$ with denominator
$(\xi_1\xi_2+\xi_2\xi_3+\xi_3\xi_1)^{15/2}$, the coefficient
of $\alpha_1$ equals $\beta_k a_1^{|k|-12}$ with
$$
 \beta_k=\frac{4(11-2k_2)!!(11-2k_3)!!(2k_2+2k_3-13)!!}
                {(12-|k|)\,13!!}.
$$
This follows by the [face recurrence](tripod.md#four-functions-for-all-moments)
starting at $p=7$, with $m_i$ there replaced by $6-k_i$. The
[replay](moving.py) checks all 259 constants by the alternative
multinomial expansion in the [shortened rule](poles.md#the-shortened-rule)
at three unit arms.

Translate each monomial using $x_i=\xi_i-a_i$. With
$\binom mk=\prod_i\binom{m_i}{k_i}$ and $k\le m$ componentwise,
$$
 A^{12}R(A)=2D(v^2/Q)^{15/2}
 \sum_m P_m(A)\sum_{k\le m}
 \binom mk(-a)^{m-k}\beta_k A^{|k|}(Q/D)^{12-|k|}.
$$
Expand through degree eleven by the binomial rule. For the second
calculation put $N=(AD,BD,CQ+AB)$ and form the polynomial
$$
 2\sum_m P_m(A) Q^{12-|m|}
       \sum_{k\le m}\binom mk(-N)^{m-k}\beta_k (AD)^{|k|}.
$$
This is $A^{12}R(A) D^{11}(Q/v^2)^{15/2}$, of degree at most 34.
The replay verifies equality through degree eleven by Newton
iteration of the square root at constant term one.

For the samples take $y=1,\ldots,14$ and the full set of 259
unshifted nodes in the three incident lengths. Use the
[64-point integration](../../../../notes/reviews/2026-12-13-cartan-core.md)
on each of the 3,626 settings. Recover the polynomial by solving
the lower-set Vandermonde in the three lengths and the ordinary
Vandermonde in the first twelve $A$ values. Verify both remaining
values on every coefficient. All inverses used are units in the
field. Thus each displayed nonzero value certifies a nonzero
rational coefficient. No singular network solve is used.

~~~sh
python3 -B moving.py /tmp/star.jsonl | cmp - moving.json
~~~
