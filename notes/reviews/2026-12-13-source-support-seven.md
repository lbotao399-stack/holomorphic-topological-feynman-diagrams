# Seven-loop spatial ladder by real Euler integration

For the [seven-loop kernel](../../explore/circuit-general/source-support/ladder.md)
the previous 125 real moment pivots suffice for all pole equations.
A finite remainder needs more information. Six convergent controls
raise the rank to 131 and determine every coefficient. The inputs
are the common plane polynomial, the previous scalar calibrations
and six combinations from the
[checked simple-pole table](2026-12-13-zigzag.md#additional-checks-for-graph-67).
The result checks the reduction of the full 30,119 rows by a second
method. The high-weight controls share the single-valued word
evaluations with the complex calculation. No seven-loop answer is
used in calibration.

## A check before the last integral

The [inverted Gaussian formula](2026-12-13-source-support-six.md#the-outer-point-by-inversion)
applies with $d=6,q=9$. For the three hub pairs $(7,8),(8,7),(8,8)$
the polynomial degrees are $3,3,4$, respectively. In every case
$v+d-q-j\ge1$, $q-d+j+i+k\ge3$ and $q-v+j+h+k\ge1$.
The expansion therefore uses only convergent terms. The individual
Laurent polynomials have positive coefficients after collection.
Taking their signed sum and multiplying by $5!^6 6!^2/18$
reproduces all fifteen input terms of the right endpoint before
the rational function replacements.

## The six equations

Use [the real Euler notation](../../explore/circuit-general/zigzag-angular/ladder_regulator.md)
with $A=|z|^2$, $B=|1-z|^2$, $L=\log A$, $V=\log B$,
$W=z-\bar z$ and the single-valued numerators $F,G,K$ of
weights two, three, four. Use measure $d^2z/\pi$.

| Integrand | Integral |
|---|---:|
| $K^2/B$ | $-336\zeta(9)$ |
| $WKLV/(AB)$ | $-84\zeta(7)$ |
| $KFV/B$ | $-72\zeta(3)\zeta(5)$ |
| $KFV/(AB)$ | $36\zeta(3)\zeta(5)$ |
| $KFL/B$ | $-108\zeta(3)\zeta(5)$ |
| $GL/(AB)$ | $-4\zeta(5)$ |

These are ordinary integrals. The odd numerators $K,F$ vanish
at both finite hubs to at least first order up to logarithms.
The numerator $G$ vanishes at zero and $L$ at one. All grow at
most logarithmically to finite powers at infinity, with the odd
numerators decaying by an additional radial power under inversion.
The explicit $W$ in the second row is therefore harmless. The
same bounds admit the common regulator on a neighbourhood of
zero. Use the following identities, taking each difference before
letting the common circles shrink:
$$
 \frac1{AB}=\frac1A+\frac1B
 -\frac1{z(\bar z-1)}-\frac1{(z-1)\bar z},\qquad
 \frac W{AB}=\frac1{z(\bar z-1)}-\frac1{(z-1)\bar z}.
$$
Applying the ordinary [simple-pole evaluator](../../explore/circuit-general/zigzag-angular/ordinary_words.py)
gives the table. In the real equations insert the six finite values
and zero for their negative Laurent powers.

The [replay](2026-12-13-source-support-seven.py) reduces the
complete plane by the real Euler equations. It reconstructs each
relation from the original unpivoted rows and verifies every pole
cancellation. The [witnesses](2026-12-13-source-support-seven.json)
use labels beginning with **extra** for the six controls in order.
For example the first enters the finite part with coefficient
$-567188446871/39544072888320$. Multiplication by $-336$ gives
the coefficient $567188446871/117690693120$ of $\zeta(9)$.

Run from the review directory.

~~~sh
python3 -B ../../explore/circuit-general/source-support/ladder.py --loops 7 --export /tmp/support-seven > /tmp/support-seven-run.json
python3 -B 2026-12-13-source-support-seven.py /tmp/support-seven/7.plane.json | cmp - 2026-12-13-source-support-seven.json
~~~
