# Smooth counterterms and the flat vacuum

[Statement and proof](../../explore/sugra-11d-qme/curvature-coupling/even-weights/components.md) · [Component calculations](../../explore/sugra-11d-qme/curvature-coupling/even-weights/components.py)

I checked the argument locally on compactly supported tests and
finite jets in each field and parameter order. I use the master
equation and Wick transport on small-scale germs as in the stated
hypotheses. No invariance of the original smooth counterterms is
necessary.

## Linear terms and descent

Integration by parts in the eleven coordinates identifies a
linear term with complementary form coefficients. Their linear
differential first removes the five barred and the real direction
by the local interval and Dolbeault homotopies. The remaining
holomorphic maps have length two. In even parity the two possible
summands are a constant coefficient for the density and a
divergence-free holomorphic vector coefficient for the one-form.
Pairing the next equation with a bottom vector and top one-form
forces the Lie bracket of the vector coefficient with all
divergence-free test fields to vanish. A cutoff equal to one
near the support of the one-form suffices here by locality.
Translations imply constant coefficients, and elementary shears
then kill every component. No linear boundary contains the top
density. Thus its coefficient is well defined on the whole tree
class, and the vacuum assumption singles out its zero value.

On the free polarized jet variables the eleven total derivatives
can be resolved before applying the tree differential. The leading
part in the last momentum is the Koszul differential on eleven
independent variables. The finite exterior degree and increasing
field filtration suffice when nonlinear terms are present.
The insertion homotopies act on the absolute resolution. In
particular the constant-vector insertion on a linear factor can
give a scalar. Dropping field-independent terms before conjugation
would lose that homotopy. After retaining them, the insertions
graded-commute with the translations and anticommute among
themselves. The first commutator therefore removes the total
derivatives on fields without a second commutator term. The
remaining smooth coefficient differential is the local de Rham
complex in complementary degree. Keep its degree-zero cohomology
at exterior degree eleven. The six remaining jet directions on
each field contract by the ordinary Koszul homotopy. The
nonlinear tree differential raises field degree, so successive
corrections determine each Taylor coefficient in finitely many
steps.

Inserting a linear traceless field before undoing the conjugation
gives the infinitesimal frame action by commutator. Integrating
the homotopy and averaging thus changes the absolute representative
by a boundary. The group is compact and the induced maps on each
finite jet order are continuous. Undoing the conjugation and
retaining the density gives the full wedge of the six component
directions. This justifies choosing a constant invariant
representative in a fixed class before taking its square. An
average of the original quadratic equation would not justify
this step.

## Transport with arbitrary derivatives

At order $s^k$ the infinitesimal change starts with the tree
boundary. The connected Wick map on a distinguished insertion
is its derivative at the current interaction. Acting on the
exponential by the free quantum differential gives the canonical
change, with the term multiplying the defect dropped only after
using the equation through the required order. The heat Laplacian
enters at $s^{k+3}$. For $k\ge2$ at most one loop can meet that
insertion through order six. A second vertex of positive order on
that loop would already have order at least seven.

I checked uniqueness by comparing the leading difference at
scales $L$ and $2L$. On a rooted tree transfer the extra
derivatives on each edge by simultaneous translation of the
descendant variables. Every prescribed test seminorm then
requires only a fixed higher seminorm. The remaining heat
derivative has integral norm bounded by a constant times
$t^{-1/2}$. Thus any nonidentity tree gains a positive
half-power. With a heat bracket one edge has bounded mass
instead. This gives the ordinary local bracket in the limit.
For a nonzero leading difference $L^a P(\log L)$ the resulting
polynomial equation is $2^aP(x+\log 2)=P(x)$. Comparing the top
two degrees first forces $a=0$, then a constant polynomial.
The same comparison at each subsequent degree gives uniqueness
up to flat errors.

For a cycle of $n$ edges with $d$ extra derivatives cut the
largest time $T$. The Jacobians of the other times and the
relative coordinates supply $T^{n-1+11(n-1)/2}$, while the
derivatives and heat kernels supply $T^{-6n-d/2}$. Hence
a Taylor monomial of degree $j$ has radial exponent
$(n-13-d+j)/2$. The divergent or logarithmic terms are
exactly those with $j\le11+d-n$, including possible vanishing
coefficients. The remaining tree differences are independent
coordinates. Integrating by parts moves all their derivatives
onto the unit-time Gaussian and the Taylor tests, so the ratio
bounds are uniform even when several times shrink together.
This argument includes a one-edge cycle. Subtracting the
Taylor terms at a fixed upper reference scale with the identical
lower ratio bound cancels the full lower endpoint. Since the
subtraction has all exterior slots free, attaching trees commutes
with it, including derivatives of the attached coefficients.
The unique cycle makes the subtraction compatible with connected
composition without overlapping choices.

For the two-edge test, the Gaussian product in the real
coordinate has variance $2tu/(t+u)$. The two derivatives supply
$x_0^2/(4tu)$, giving the stated $(2j+1)!!$ factor. Ordering
the times, the ratio integral at the lower endpoint reduces
by $z=x/(1+x)$ to the integral of $z^{9/2}(1-z)^j$ from
zero to one half. This is divergent in the scale only for
$j=0,1,2,3,4$. I reproduced all five coefficients and the
component ranks by the exact replay below. The linear class
counts also follow directly as $384-378=6$,
$4224-384-3816=24$, and $25344-3836-21438=70$.

## Obstruction and scope

At order six a vertex of order five has no partner of order one.
The order-three square has zero detector by the even and odd
potential calculations, including the potential-count-zero
possibility after excluding the density term. At fixed nonzero
coupling, twisting each parity sector by the power
$(w-e)/2$ restores formal closure since the cubic term raises
the potential count $w$ by two. One-loop insertions of the
chosen full-wedge representatives vanish by real reflection.
The remaining order-four ambiguity paired with the order-two
curvature term would require count one, degree seven and
determinant exponent two. The previous rank calculation makes
that term exact. The degree-eleven translation class on the
strict single-potential test remains a detector of the sum
against arbitrary smooth tree boundaries. There is no need to
pair the variable-coefficient representatives individually
against conserved waves.

Consequently the surviving integral-loop detector is
$-63g/(256\pi^{10})$. With the order-two coupling present the
necessary equation is
$3483648\lambda^3-63g\hbar^2/(256\pi^{10})=0$.
The argument concerns the flat vacuum and no order-one
perturbation. It does not prove existence at the calibrated
fractional coupling or rule out a shifted vacuum.

~~~sh
cd explore/sugra-11d-qme/curvature-coupling/even-weights
python3 -B components.py | cmp - components.json
~~~
