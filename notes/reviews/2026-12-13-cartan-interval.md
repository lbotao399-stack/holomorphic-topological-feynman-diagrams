# Independent scalar and integral checks on seven signed placements

The [triangle sign change](../../explore/five-d-cs-costello/order-six/cartan/triangle_sign.md)
survives a direct rational evaluation before reconstructing the
multivariate numerator. On $T_0=T_1=T_5=T_8=x^2$, with all other
lengths one, evaluate the original five nonzero sixth-power terms
using the rational position integral in
[fold.py](../../explore/five-d-cs-costello/order-six/cartan/fold.py).
Multiply each returned scalar by $1596672000\,U^7$, since it already
contains $\sqrt U/\pi$. Sum them and compare to the signed polynomial
at all 52 integers from one to 52. All agree. The polynomial degree
is bounded independently of its reconstructed support by twice the
homogeneous degree 25 plus the single square root, hence at most 51.
Thus these controls determine the whole specialization.

The [replay](2026-12-13-cartan-interval.py) also finds the four graph
automorphisms and verifies that each preserves the varied set.
A Sturm count gives one positive root, the derivative has trivial
common divisor with the polynomial, and the signs at
$96/173,5/9$ are $+,-$. This independently checks the simple
zero and the existence of both signs on open sets of the cone.

## Independent numerical inequalities

Take the first, middle and last monomial of each of the seven
certified integer streams. For these 21 cases use the same proposed
Gaussian inputs and discrete cotree laws as the production replays,
then evaluate the two inequalities independently with 256-bit Arb
intervals. The code extracts the proposals from the C++ functions
and rebuilds cotrees by connectivity, including all eight vertices.

For the [Gaussian bound](../../explore/five-d-cs-costello/order-six/cartan/gaussian.md),
the replay performs the matrix multiplication, dot products and
exponentials in (1) directly, with the true $\pi$ and $e$. It
requires the resulting lower endpoint to exceed the integer
certificate after rounding. For the
[sequential Hölder calculation](../../explore/five-d-cs-costello/order-six/cartan/holder.py),
first check the support and every required marginal of the rational
law. At each step form fresh prefixes by set intersection with the
previous labels in the supplied order. If the two unnormalized masses
are $l,r>0$, give this prefix weight $\lambda$ proportional to
$lr/(l+r)$, normalizing over all active prefixes of that step.
With $M$ the total integer mass the term in the logarithmic bound is
$$
 \lambda\log\mathrm B\!\left(\frac{15l}{2M\lambda},
                              \frac{15r}{2M\lambda}\right).
$$
Compute this term using three interval log-gamma evaluations. The
product over all eleven steps is checked to be below the directed
integer upper bound and above the directly evaluated Gaussian test.
All 21 strict interval comparisons pass. These are independent spot
checks of the special functions and arithmetic. The whole-region
proofs use the full integer streams.

In addition the upper replay over all 607,062 positive triangle
monomials reproduces the two ceilings $26280,32080$ at scale
$10^{11}$. Together with the three negative Gaussian lower bounds
this gives
$$
 \frac{-(J_{204}+J_{286}+J_{292}+J_{232}+J_{295})}{\pi}
 > \frac{193381243053357622337153588897}{10^{35}} .
$$
The sign statement is for the folded triangular five-loop core only.

Run from the repository root with the same folded stream and the two
cached signed polynomial directories. The
[receipt](2026-12-13-cartan-interval.json) lists the 21 exponent
codes and the hash of the 52 direct values.

~~~sh
python3 -B notes/reviews/2026-12-13-cartan-interval.py /tmp/fold.jsonl /tmp/triangle /tmp/cube | cmp - notes/reviews/2026-12-13-cartan-interval.json
~~~
