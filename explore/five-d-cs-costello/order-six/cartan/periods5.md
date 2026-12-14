# Both adjacent coefficients occur on the marked five-loop sum

On the second [marked core](adjacent5.md), numbered one, consider
the full $N^6$ coefficient before the remaining six length
integrations. Both coefficients of the [two common angle
integrals](periods.md#coefficients-of-the-outer-angles) are
nonzero. The two contributing placements have independent vectors
in this reduction. This is a claim about coefficients under
rational differentiation, leaving open functional identities
among the integrals and cancellation after further integrations.

Use the zero-based edge labels and signed chart of the adjacent
rule. The five integrated edges are $0,1,2,7,10$. Set every other
length to its one-based edge number except edge 11, set to 16.
The two distinguished lengths, on edges 11 and 8 respectively,
are now $16,9$. Their square roots **are included**. Omit the
common factor $\pi$ of the [position integration](fold.md#five-loops-with-a-distinguished-square-root),
the exterior factor $894^{-15/2}$ and any normalization outside
that scalar convention. The number 894 is the coefficient of
$x$ in the unnormalized determinant pencil $A$.

The two entries $e_0,e_1$ in equation (5) of the two-integral
rule are as follows in the field of $1000001633$ elements.

| Trivalent index | $e_0$ | $e_1$ |
|---|---:|---:|
| 97 | 866024789 | 736310347 |
| 106 | 822075196 | 748256269 |
| Sum | 688098352 | 484564983 |

The determinant of the first two rows is $913009007$ in this
field. All divisions are by units, so these nonvanishings hold
over the rationals.

## Physical numerators

For each of the 17 terms on this core apply the same isomorphism
choice as in [the adjacent replay](adjacent5.py). Exactly the
two terms above have nonzero bracket in the $N^6$ position
formula. The [finite-field evaluator](periods5.cpp) implements
the two holomorphic determinants and four-row Pfaffian minor
in [the position rule](fractions5.py). The five alternating minors
are already contracted with the constant column by putting that
column transposed in the first row of a five-by-five determinant.
The other four rows are the corresponding cycle vectors in edge
order. Expansion along the first row gives the required
alternating signs.

Seven ordinary current factors remain. Each is affine in the
three mark fractions, so four nodes per fraction suffice with
weights exact through degree seven. The [replay](periods5.py)
checks those eight moments both for an ordinary and for a
distinguished fraction, then uses the tensor product. The
determinant is compared with the cotree calculation throughout.
Six direct characteristic-zero polynomial evaluations from
[the signed rational formula](fold.py) test both columns at the
first, middle and last settings before interpolation.

Write the scalar times $U^{15/2}/\pi$ as
$\sum_m P_m(x,y)t^m$ in the first three length variables, with
$x,y$ on edges 7 and 10. The outside factor $894^{-15/2}$ enters
only when dividing $U$ by 894 in the angle integration. Each
$m_i\le6$, $|m|\le11$ by the adjacent degree bound. Each $P_m$
has separate degrees at most six in $x,y$, since each is an
ordinary length outside the fixed square roots. A degree at
least seven would contradict absolute integrability with the
other variables in an open set and the determinant affine in
that length. Interpolate using the 259 incident points and all
49 pairs $x,y=1,\ldots,7$, giving 12,691 settings per column.
The stream digest in the [receipt](periods5.json) uses this
order, with the incident grid varying fastest.

## Recovering the moving residue

The receipt gives the five pencils before dividing by 894 in
the basis $1,y,x,xy$. Use the normalized pencils below. In the
notation of [the reduction](periods.md) one has
$$
 (a,b,c)=(1293,768,864)/149,\qquad
 \lambda=y+c,\qquad W=(y+a)(y+b),\qquad S=\sqrt{W\lambda}.
$$
Put $x_0=-B_1(0,y)/\lambda$ and $z=x-x_0$. Then
$B_1=\lambda z$, $A=W/\lambda+z$.
For $k\le m$ componentwise, let $\beta_k$ be the
[translated monomial coefficient](moving.md#computation).
The multiplier of $\alpha_1$ before integration in $x$ is
$$
 \sum_{m,k\le m} P_m\binom mk \beta_k
    (-B)^{m-k} A^{9/2-|m|} B_1^{|k|-12},
$$
where $\binom mk=\prod_i\binom{m_i}{k_i}$ and
$(-B)^{m-k}=\prod_i(-B_i)^{m_i-k_i}$. Indeed translating the
incident lengths uses $B_i/A$ in each position and the original
determinant power gives $A^{-15/2}$.

Set $r=m_2-k_2$, $s=m_3-k_3$, $d=11-|m|+r+s$.
The contribution to the residue **times $S$** is
$$
 (-1)^{|m|-|k|}\binom mk \beta_k \lambda^{-d}
 \sum_{l=0}^d \binom{9/2-|m|}{l}
    (W/\lambda)^{5-|m|-l}
    [z^{d-l}] (P_m B_2^r B_3^s)(x_0+z,y).
$$
This follows from the pole order $d+1$ in $z$ and the choice
$\sqrt{A(x_0)}=S/\lambda$. Only the scalar binomial coefficient
and sign with $\beta_k$ need summation in $k_1$.

Multiplication by $D=W^{17}\lambda^{22}$ gives a polynomial
of degree at most 67. In fact $d\le11$, so the exponent of
$W$ is at least $-17$. In the coefficient extraction $x_0$
costs at most $6+r+s$ powers of $\lambda$ in the denominator.
Thus the total cost there and in the two leading factors is
at most $6+r+s+d+5-|m|\le22$. At infinity $x_0$ is bounded,
$W/\lambda$ grows linearly, and the expression before clearing
grows at most as the eleventh power of $y$, since
$6+r+s-d+5-|m|-l\le11$. The clearing degree is 56.

Evaluate the cleared numerator at $y=1,\ldots,72$, interpolate
at the first 68 points and test the other four. The resulting
degrees in the field are 54 for each placement and for their sum.
Finally use the operator $g\mapsto S\partial_y(Sg)$ after
multiplication by $D$. For $g$ use the 56 principal monomials
at the three roots of $D$ through orders $17,17,22$ and the ten
polynomial powers from zero through nine. Append the columns
$D,D/(y+a)$. This gives a nonsingular 68 by 68 system by the
pole and polynomial reductions in equation (5), or by the exact
solve in the replay. Its final two entries give the displayed
coefficients.

With the [folded stream](fold.md#replay-and-rank-scope) run

~~~sh
python3 -B periods5.py /tmp/fold.jsonl | cmp - periods5.json
~~~
