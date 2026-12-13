# Independent audit of the square-chain span

I checked the [density and current formulas](../../explore/five-d-cs-costello/order-six/diamonds/chain/README.md)
with emphasis on the [sharpness proof](../../explore/five-d-cs-costello/order-six/diamonds/chain/sharp.md).
For the geometric kernel on each listed family, including either or
both split ends, the claimed rank $s+1$ follows at a common generic
rational assignment for every fixed coordinate list above the stated
length threshold. This check does not yield a minimal threshold or
a claim about physical colour sums.

[Independent replay](2026-12-13-chain-rank.py) · [Receipt](2026-12-13-chain-rank.json)

## The coefficient of the completed square

With $2h$ the determinant exponent and $i$ the complementary
integer index of the half-integer edge, the critical transition
is between $i=h+1$ and $i=h+2$. I independently expanded the
square denominator in the gauge $\sum l_j=1$ as a positive
series in $(l_1l_4-l_2l_3)^2$. For the two marginals $F,G$
and $0<F<G<1$ my coordinates were
$x=F/(1-F)$ and $t=x(1-G)/G$.
This gives the integral of
$$
 t^{i+n+1/2}
 \int_0^\infty x^{3/2}(1+x)^{-c}(t+x)^{c-5}\,dx,
 \qquad c=2h-2i+3 .
$$
The substitution $x=ty$ gives the main proof's $I_c$ with
outer power $2h+1-i+n$. The factor four uses both simultaneous
row and column exchange to interchange $F<G$ with $G<F$ at
fixed determinant sign, and a single row exchange to interchange
the signs before that division. The beta integrals are positive.
For $c<0$ the symmetric beta coefficients cancel the only potential
double pole. For $c\ge5$ the middle beta coefficient alone gives
the double pole, with nonzero numerator at $n=-h-1/2$.

I checked the cases $c=1,3$ separately. For $0<z<1$ the substitution
$y=x^2$ gives the integral of
$$
 \frac{x^4}{(1+z^2x^2)^c(1+x^2)^{5-c}}
$$
over the full real line. Taking the two upper half-plane residues
at $\mathrm i/z,\mathrm i$ gives
$I_1(z^2)/\pi=(z^2+4z+1)/(16(1+z)^4)$ and
$I_3(z^2)/\pi=3/(8z(1+z)^4)$.
In the main proof's partial fractions the $w^{-2},w^{-4}$
coefficients are $D-2\sum jC_j$ and $-8\sum j^3C_j$.
Both vanish by degree. The residues of $J(z)z^{-2j}$
at $z=0$ are
$(j^3-j)/3$ when $c=1$ and $j^3-j/4$ when $c=3$.
Consequently the residue of $JS$ is $-D/6$ or $-D/8$,
respectively. This cancels the $2a/z$ term exactly.
When $c=1$ the exceptional Laurent correction has
$[z]E=-C_{-1}$. It cancels the contribution of the linear
part of $P$ at infinity. At $z=1$ the condition $P(1)=0$
removes the logarithmic endpoint. The rational primitive and
power-series subtraction at zero thus leave only
$-a\pi^2/8$ above the rational part of $T/(\pi M)$.
This confirms both nonzero central coefficients.

## A position-space check of all powers in the tested range

The replay uses the [one-star position calculation](../../explore/circuit-general/cores/odd_three_point.py)
with a larger cache for its identical terminal recursion.
It evaluates $480$ distinct monomial settings before signed
summation, using row reflection to combine the two orientations.
Both coefficients agree with the momentum result for all $72$
pairs $1\le h\le8$, $1\le i\le 2h$, including all $16$ central
settings. There are $28$ other nonzero cubic coefficients and
$28$ zero ones, as predicted. The position calculation does not
use the partial fraction expression for the cubic coefficient.

## From squares to terminal powers

I reconstructed the two-link constant by fixing one side's
resistance. With integer unit link indices, opposite closure
powers $f,g$ and $x=Q-f,y=Q-g$, the multiplier is
$$
 \frac{\mathrm B(1,Q-1)\mathrm B(1,Q-2)\mathrm B(x,y)}
      {\mathrm B(f,x)\mathrm B(g,y)} .
$$
The first two factors are the successive link integrals and the
third is the relative scale integral. This gives the same rational
coefficients as the completion formula.

For the self response use the relevant middle length on an ordinary
arm or the merged parallel resistance on a split arm. Call this
variable $r$ and fix the scale elsewhere. The remaining denominator
$G$ is affine in $r$. Instead of using a rising factorial directly,
expand $r\partial_r\log G=1-G(0)/G$ to obtain the normalized moment
$$
 \sum_{j=0}^p(-1)^j\binom pj
 \frac{\mathrm B(b,Q-b+j)}{\mathrm B(b,Q-b)} .
$$
Here $b=H+1$ for an ordinary receiving end and $H+1/2$ for a split
receiving end. I integrated each split angular factor directly
as $2/((H+p+1)(H+p+2))$ at even exponent and zero otherwise.
The sign for the receiver and that for the opposite split transmitter
come from the ordered determinant formula.

The resulting $2,360$ complete terminal coefficient lists match
the stated ones. For each $s=1,\ldots,5$ all $36$ ordered choices
of depths with sum $1,3,5$ and permitted split flags have rank
$s+1$ over the rationals. Every matrix uses only terminal powers
in the stated sufficient range. This checks the finite calculations
independently of the all-order degree argument.

## Rank and assignment quantifiers

The leading degrees for powers on the two opposite receivers
sweep the entire integer interval from zero to $s$ since the
allowed exponent difference varies by two. The self-response
transformation is triangular with nonzero diagonal. On a split
receiver when $H$ is odd, replacing $j$ by $j+1$ leaves $j$ as
the highest surviving opposite exponent. The extra slot in this
case is sufficient. At the common specialization in the proof the
two coordinates on each employed receiver agree. Filling unused
slots by incidence sums therefore works for every prescribed
coordinate list. The common bracket is divided out as a polynomial
factor before specializing. Restoring it only after avoiding the
finite collection of exceptional minors is essential. The same
assignment then works at longer lengths because those additional
slots can use the same two nonzero source components.

## Necessary length

I also checked the [upper degree bound at each insertion order](../../explore/five-d-cs-costello/order-six/diamonds/chain/filtration.md).
The two prefix forest counts give $2k+a-d$ extra square powers.
An incoming connection forbids both incident edges to a specified
output from remaining in the tree. This is the inequality needed
for the lower angular offset. At the upper end, substitution of
$b=-C$ gives $I-1+A-N\le I-1$. The reflected chambers obey the
same inequalities. Since the two opposing edge differences have
absolute value at most $k$, all the beta integrals are finite
before summing the rational series.

The odd-$E$ collision deserves a separate check. At the candidate
integer pole the angular denominator coincides precisely when
$2b+2A=-C+N$. The replacement
$(A,B,b)\mapsto(N-A,B,-C-b)$ keeps the binomial coefficient and
leaves $\mu+b$ unchanged. Both beta arguments therefore agree and
the chamber sign reverses. This cancellation is needed since the
numerator has only one copy of the candidate linear factor.
For even $E$ the paired denominators at the half-integer pole
are opposite, so again no double pole survives. The series
argument uses the combined rational summand, with convergence
inherited from the original positive majorant.

I enumerated the sixteen one-tree masks from degree constraints
alone. For a disconnected incoming pair each incoming vertex must
keep an outgoing edge. For a joined incoming pair each outgoing
vertex can receive at most one edge. In either case the number of
omissions fixes the outgoing bit. This gives the same
$1,16,101,396$ distinct sums for $k=0,1,2,3$. The position
calculation used $5,074$ distinct scalar settings. It agreed on
**both** coefficients of all $1,914$ signed local integrals with
$H+k\le10$ and $C\le0$, including $776$ at equality. In particular
all $\pi^3$ coefficients vanish. The filtration proves the lower
bound $2k\ge s+u-v-2$ for full span, independent of coordinate
lists. The sufficient length and this lower bound need not agree.

~~~sh
python3 -B 2026-12-13-chain-rank.py > /tmp/chain-rank.json
cmp /tmp/chain-rank.json 2026-12-13-chain-rank.json
~~~
