# Check of the annular reconstruction on absolute jets

[Ward recurrence](../../explore/twisted-holography-N4/annular-handle/ward.md) ·
[Check](2026-12-13-annular-jets.py) ·
[Exact receipt](2026-12-13-annular-jets.json)

I find the triangular reconstruction valid for the stated contact
class on the absolute complex, before removing the constant ghost.
The full displaced ordered contact is needed. Its trace on the
undifferentiated quadratic singlet determines too few matrix entries
for this argument.

## Scope and triangularity

The existence input is the local bracket identity with the cubic
interaction in the cyclic D3 algebra. Its master-equation term
vanishes by Jacobi on trees and by a repeated odd delta around any
interaction cycle. Deleting the mark leaves no ordinary cycles for
the same reason. In a component with $v$ ordinary vertices, all
uncut relative one-forms kill the common barred Euler direction.
Thus at most $2v-1$ uncut forms can occur there. A component with
a heat edge has two forms on that edge, giving the same bound on
the number of edges including the spokes. The total $2n+1$ with
$n+1$ ordinary vertices therefore forces one component. These
facts use the shared odd-coordinate product and the displaced
heat kernel. Existence for an arbitrary prescription without the
cyclic bracket identity is outside the proof.

The resulting kernel is independent of the common odd coordinate,
except through the input derivatives and output fields. The
one-ghost and $n$ top-letter test reads its full symmetric input
tensor. Each top derivative supplies $-1$ and the ghost supplies
the three odd generators in order. On an all-top source the
additional minus is canceled by crossing the output ghost through
the top monomial. This explains why the same tensor occurs on
both sides of the intermediate contraction in the Ward equation.
The two complementary cases for the first subset agree. If the
subset consumes only top letters, moving the odd operation past
the initial ghost and reversing the surviving outputs supplies
two minus signs.

A direct uniqueness check uses a difference of two putative
solutions at the first order where they disagree. All lower-order
composition terms disappear. In the notation of the recurrence
let $m$ be the total input derivative order and let $j\\le k$
be the two output orders. The output spin product has smallest
highest weight $k-j$, so $k-j\\le m$. Together with $j+k=m+2n$
this gives $j\\ge n$. Split the first output color into brackets
with derivative orders $1,j-1$, and keep the second output
unchanged. For $n\\ge2$ the merger leaving the order-one color
vanishes. The merger leaving order $j-1$ vanishes by induction
on $j$, using skewness. Every surviving action on the input lowers
$m$. Induction on $m$ and then $j$ proves the difference zero
because the color algebra is perfect. Ordering the requested
outputs first avoids a repeated second and third slot in this
test. The argument needs free color slots and a constant ghost
test input. It does not assert uniqueness from a Ward identity
given only on gauge singlets.

## Conversion of the undifferentiated coefficient

With one spoke for every ordinary vertex, no two may meet the
same vertex since the barred relative one-forms would be parallel.
A heat two-form wedged with its parallel propagator vanishes as
well. The remaining tree has valences at most two and must be a
path. Thus on a common input color $a$ the tensor is a scalar
times $\\langle Z,M^{n+1}D\\rangle$, where $M=\\operatorname{ad}_a$
uses the real metric bracket. The scalar is independent of the
color algebra. A single nonzero root test fixes it. In the
extremal Ward equation the displaced far endpoint contributes
$$
 -\\frac n2 \\int_0^1 2s(1-s)^{n-1}\\,ds
 =-\\frac1{n+1}.
$$
This cancels the $n+1$ subset choices up to the sign. Using the
order-one sign gives $(-1)^n$ times the indicated matrix power.
Polarization then applies to all undifferentiated colors in the
cyclic prescription.

For ordered superfield derivatives the input multiplicity and
sign are $(-1)^n(n+1)!$. The two extremal output assignments are
equal and each carries $(n!)^2$ in Taylor coordinates. Undoing the
rescalings of the field and loop order therefore gives
$$
 \\frac{\\mathrm i^{1-n}}{2(n+1)!(n!)^2(32\\pi^2)^n}.
$$
For the diagonal functional $X\\mapsto\\operatorname{Tr}(HX)/2$,
where $H=\\operatorname{diag}(1,-1)$, the inverse metric requires
$t_a=\\tau H/2=H/4$. The ordinary matrix commutator acts on
$e_{12}$ with eigenvalue $1/2$, and pairing with $e_{21}$
in the normalized metric gives $2^{-n}$. The two order-$n$
derivatives contribute $4^n$ on return to the holomorphic
coordinates. The factors $(-1)^n$, $\\mathrm i^{1-n}$ and
$\\mathrm i^{-(n+1)}$ multiply to one. The extremal ghost
coefficient in those coordinates is consequently $(16\\pi^2)^{-n}$.

## Independent finite comparisons

The [check](2026-12-13-annular-jets.py) uses the recursive solver
as the value to be tested. Its comparison tensor in the orthonormal
three-color basis follows from
$$
 Mv=a\\times v,\\qquad
 M^2=aa^{\\mathsf T}-(a\\cdot a)1,\\qquad
 M^3=-(a\\cdot a)M .
$$
I expand the resulting powers of $a\\cdot a$ by the multinomial
theorem and divide each coefficient by the multiplicity of its
incoming color multiset. For the first output at $(n-b,b)$ and
second at $(b,n-b)$ the spin factor relative to the extremal one is
$$
 (-1)^b\\binom nb
 \\frac{((n-b)!b!)^2}{(n!)^2}
 =\\frac{(-1)^b}{\\binom nb}.
$$

For an additional check I differentiate all the input positions
simultaneously along either coordinate. By translation covariance
this equals differentiating both outputs. For a unit derivative
multi-index $e_i$ and two output multi-indices $x,y$, the sum over
the input slots must equal the sum of the undifferentiated tensors
at $(x-e_i,y)$ and $(x,y-e_i)$ weighted by $x_i,y_i$, respectively.
This uses Taylor coefficients, including when a color repeats.
The test checks each such sum, allowing the individual differentiated
slots to differ.

| Test | Orders | Equalities | Nonzero |
|---|---|---:|---:|
| All undifferentiated colors and allowed spins | 1 through 6 | 5,643 | 1,188 |
| Simultaneous first derivatives in either coordinate | 1 through 5 | 13,500 | 3,072 |

These controls compare the recursive output against closed
expressions. They complement the full finite Ward triple tests
in the construction.

~~~sh
python3 -B 2026-12-13-annular-jets.py | cmp - 2026-12-13-annular-jets.json
~~~
