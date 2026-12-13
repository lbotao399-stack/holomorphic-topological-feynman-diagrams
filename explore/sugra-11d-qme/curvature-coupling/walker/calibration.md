# Comparing the physical and twisted coupling conventions

There is a ratio in which the conversion of the three-form and the
overall loop parameter both cancel. It depends on the **phase of the
exponential**. This calculation uses the explicit bosonic sector and
states the matching hypothesis separately.

Use [Haupt, Lukas and Stelle, (2.2), (2.9)–(2.11)](https://arxiv.org/pdf/0810.2685#page=7).
Let the physical exponential be $\exp(\sigma S_{11})$, with
$\sigma=\mathrm i$ for the oscillatory convention. The two terms in
the action, with its common factor $1/(2\kappa_{11}^2)$ stripped,
are
$$
 -\frac16\int C\wedge dC\wedge dC,\qquad
 -(2\pi)^4\beta\int C\wedge X_8,\qquad
 \beta^3=\frac{\kappa_{11}^4}{256\pi^{10}} .
$$
Use the [ordered cubic with positive coefficient $g/6$](../../VERIFY.md)
in the [source exponential](../../collaboration/current_complex/README.md)
$\exp(I/\hbar)$. Normalize the curvature coupling $\lambda$ by
coefficient one for the [four-vector minor](README.md#normalization-on-conserving-waves)
before multiplication by $\lambda$.

## Two bosonic tests

On the [metric test](README.md) the explicit curvature term has coefficient
$\beta/24$ before the common action factor. To test the cubic, use both
$\gamma^{2;0}$ and $\gamma^{1;1}$ from
[the three-form component dictionary, (23)](https://arxiv.org/pdf/2111.03049#page=13).
Each potential has one holomorphic and two nonholomorphic legs. Both
derivatives have to be holomorphic. Exactly one potential contains
the real leg. Using only the real-leg polarization of the metric
test would make the cubic vanish.

Move the three two-leg blocks past the remaining holomorphic legs.
All crossings have positive sign, and the holomorphic word in the
fixed volume is exactly
$\varepsilon^{ijklm}\gamma_i\partial_j\gamma_k\partial_l\gamma_m$.
For instance take the three holomorphic covectors $e^1,e^3,e^5$,
momenta $-e^2-e^4,e^2,e^4$ and complementary blocks
$dy_1\wedge dt,dy_2\wedge dy_3,dy_4\wedge dy_5$. Each of the six
polarizations has coefficient one in the volume used in the metric
test. The factor $1/6$ cancels this multiplicity. No extra sign
arises from passing between the word and the form.

## Phase and matching condition

Assume the transferred terms have these two coefficients in the
same volume and orientation, with a common nonzero conversion
$C=a\gamma$ on the tested components, the indicated identification
of the metric, and no extra contribution to either coefficient.
Equivalently one can use these tests to prescribe a calibration
of the formal twisted action. Comparing the two exponents gives
$$
 g=-\frac{\sigma\hbar a^3}{2\kappa_{11}^2},\qquad
 \lambda=\frac{\sigma\hbar a\beta}{2\kappa_{11}^2\,24},\qquad
 \boxed{\frac{\lambda^3}{g\hbar^2}
       =-\frac{\sigma^2}{1024\,24^3\pi^{10}}.}
$$
In particular for the oscillatory choice the unit third obstruction
needed to offset the
[two-loop pairing](../../collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle)
is
$$
 \frac{63\,g\hbar^2}{256\pi^{10}\lambda^3}
       =252\cdot24^3=3\,483\,648 .
$$
For a real exponential with otherwise identical coefficients the sign
is reversed. Changing only the sign of the three-form normalization
does not change the ratio. These equations concern a locus in coupling
space. Independent formal parameters need not satisfy them.

The two tests do not prove that the complete interacting transfer is
compatible with these choices. In particular one still has to exclude
the [antifield contribution allowed by the gradings](../../../../notes/reviews/2026-12-13-walker.md).
The [compact calibration](compact.md) and [component test](boundaries.md)
exclude this ambiguity for a natural comparison on the stated
backgrounds. The phase test is independent of a computation of the third
obstruction.

Run `python -B calibration.py | cmp - calibration.json` here. The
[check](calibration.py) tests the 90 labelled complementary blocks
in all 120 ordered frames and all six insertions, then eliminates the
symbols without fixing the two scaling parameters. [Receipt](calibration.json)
