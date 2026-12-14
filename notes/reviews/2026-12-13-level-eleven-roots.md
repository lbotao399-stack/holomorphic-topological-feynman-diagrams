# Spin-eleven specialization and the full polar map

I checked the [polynomial specialization proof](../../explore/physics/3d-induced-level/level_eleven_all.md)
and the [supplementary argument](../../papers/II_supercharges/supp_neutral.tex)
against the [full ordinary-spin matrices](2026-12-13-level-eleven.md).

For each pivot $p$ and entry $q$, replacing the column multiplies
its component away from the pivot by $p/\gcd(p,q)$. This cannot
vanish when $p$ is nonzero, including at a specialization where
$q$ becomes zero. The content divisions record every other
possible loss of invertibility. Thus the exceptional set lies in
the zero set of the recorded polynomial for each ordering. A
mixed entry from count $a$ to count $c$ rescales by
$b^{1+a-c}$ under common charge rescaling by $b$. This is a
product of row and column factors. The matter differential
rescales by $b^2$. Since the derivative quotient commutes with
species exchange, intersecting with the reciprocal exceptional
set is valid for every tested block.

In particular the [odd obstruction](../../explore/physics/3d-induced-level/level_eleven_all.json)
after both orders and reciprocation is
$$
                (b-1)^2(b+1)^2(b^2+1)(b^2-b+1).
$$
There is no admissible real exception here. Factoring the other
reciprocal polynomials leaves only the following three extra
ratios up to reciprocation. For each, the
[independent calculation](2026-12-13-level-eleven-roots.py)
uses every source monomial in spin eleven. Adjoin all derivatives
of spin-ten target monomials, take the resulting rank and subtract
the rank of these derivative columns. Commutation with the
derivative identifies the difference with the required quotient
rank. This avoids straightening any monomial.

| Charges | Counts | Raw inputs | Combined rank | Derivatives | Difference |
|---|---|---:|---:|---:|---:|
| $(3,14)$ | $3$ | 2,065 | 1,182 | 678 | 504 |
| $(1,-4)$ | $1,3$ | 2,216 | 1,230 | 706 | 524 |
| $(1,-2)$ | $2,4$ | 2,890 | 1,597 | 877 | 720 |

For the [polar check](../../explore/physics/3d-induced-level/level_eleven_poles.py)
I kept all ordinary-spin double poles. The two-loop operation on
a pair of constant scalar powers is affine in their exponents,
after matching terms by the remaining jets, since a fan consumes
at most one scalar. To evaluate at $(-i,-j)$ use the three samples
$(0,0),(1,1),(1,2)$ with weights $1+i,j-2i,i-j$. This gives
the Laurent coefficients by polynomial continuation from ordinary
jets without a pole-specific graph rule. See the
[rank routines](2026-12-13-pure-three-rank.py). Here the only
permitted nonconstant pivot factors are $b,b-1,b+1$.

The [checked calculation](2026-12-13-level-eleven-roots.json) uses $68,535$
input columns at counts six and four, with classical ranks $23,297$
and joint rank $321$. The image rank is $321-23-297=1$ over
the entire required range. At count eight all three one-odd-letter
words are accounted for by rank three from five even words.
No such odd word fits above count eight. Together with the
specialization tests this verifies the fourth-order obstruction
and the remaining count-four comparison in the supplementary proof.

~~~sh
python3 -B 2026-12-13-level-eleven-roots.py | cmp - 2026-12-13-level-eleven-roots.json
~~~
