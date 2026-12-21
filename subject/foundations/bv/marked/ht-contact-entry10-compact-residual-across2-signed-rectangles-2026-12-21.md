# Across radius 2: disjoint residual signed rectangles

This packet addresses only regular compact A with smaller ordinary
radius a<2, larger ordinary radius R in [2,8], both vertices outside
the two radius-1/8 focal balls, after removing all previously
signed bands. In particular it excludes the entire recently closed
[2,8]^2 ordinary radial square and the completed focal B,C charts.
The radial mask on this rectangle union removes:

- R in [2,3], a in [1/2,3/4] or [3/2,2];
- R in [3,8], a in [1/4,3/4];
- R in [4,8], a in [1/8,1/4].

Both physical labelings are evaluated separately. No true collision
tube is subtracted, counted, or required. Any equality endpoints
are radial null seams. The lower polar clipping is exactly
b∈[max(|1−a|,1/8),1+a]; the large angular sphere is full.

## Guarded finite angular prefix

Use the already verified signed addition-theorem angular separation
through L (initially 18). Perform radial/angle integrals individually
on large/small radial rectangle panels before the final signed sparse
coupling. The large local vertex uses t=1/R and y=b_high−R, y in [-1,1].
At either local vertex write X for its height divided by ordinary
radius, and Y=1−X². A separated factor has original powers
(a^A b^B P^C Z^J rho^(2H)) times the Legendre derivative at X.
The measured reciprocal high factor is therefore t^e times
B0^B P0^C X^J Y^H P_l^(m)(X), with e=−2−A−B−C−J−2H,
B0=1+t y, P0=2+t(1+y), X=−y+t(1−y²)/2.

On the lower vertex use ordinary a and normalized y in [-1,1]:

- a<=7/8: b=1+a y, db=a dy; B0=b, P0=2+a(1+y),
  X=−y+a(1−y²)/2, e=A+J+2H+1.
- a>=9/8: b=a+y, db=dy; B0=b, P0=1+a+b,
  X=−y+(1−y²)/(2a), e=A+J+2H.
- 7/8<=a<=9/8: b=1/8+j(a)(1+y), j(a)=(1+a−1/8)/2,
  P0=1+a+b, X=(a²+1−b²)/(2a), e=A+J+2H; retain the
  factor j(a) in the integrand. Here db=j(a)dy.

For the first two chart types the analytic formula for Y may also
be used directly as (1−y²)(1+t*y−t²(1−y²)/4) for X of the
form −y+t(1−y²)/2. All fractional-looking symbols are rational
analytic functions within the sampled panels.

The numerical checker uses two ordered Gauss rules, explicitly
normalized so both interval sums enclose two. Each Gauss weight and
node is bracketed from its exact rational Legendre polynomial
derivative/root checks. For either integration coordinate separately,
bound the analytic variation on a complex disc of radius rho times
its real panel halfwidth (rho selected in 4,3,2), keeping the other
coordinate within its entire real panel. Positivity of the lower
modulus of a, b and P is checked and the panel is bisected if
necessary. Centre perturbation gives explicit bounds for X and Y,
and a Legendre derivative is bounded by the absolute coefficient
sum at the resulting disk radius. The stated 2d Gauss bound follows
from Taylor truncation at degree 2n−1, with measure times the
integral/positive-weight Gaussian error and geometric factor
rho^(−2n)/(1−rho^(−1)). No angular or radial sample determines a
sign or error bound.

Reuse the large radial moment sums over R in [2,3], [3,4], [4,8].
On each small radial panel the mask is constant with respect to
these categories, because every signed band boundary is a panel
cut. The resulting numerical time is linear in radial panel count,
not a double radial tensor quadrature. A grouped implementation
runs the same guard with shared focal-angular factors at fixed
radial node, grouping only terms which differ by an ordinary radius
power. Purely positive analytic norm bounds are then multiplied by
the exact signed sparse coefficients with outward controls.

L=18 whole angular omissions: large-u <2.008895867256e−5 and
large-v <1.832461028347e−5. L=24 angular omissions total <8.905e−8.
Do not use L=14 on this entire macroregion: termwise bound there
exceeds the anticipated signal. No sign is recorded here until the
complete finite signed prefix checker outputs are available.
Primary prototype: ht-contact-entry10-compact-residual-across2-signed-rectangles-grouped-2026-12-21.py
arguments `18 20 u/v 18`, optional final two arguments select a
small-radial panel row interval for additive disjoint replay.

### Completed large physical u orientation

All 21 retained radial interval rows and all eligible high slab masks were
guarded. L18 finite prefix
[0.0003301350573891287,0.0003301350573954120].
With angular omission <=0.0000200889586725580 the full orientation is
[0.0003100460987165707,0.0003502240160679701].
This is the entire large-u orientation of the across-2 residual A
rectangle union, NOT the whole two-orientation macroregion. The
large-v replay is still running.

Independent normalization/correctness diagnostic for the ordinary
[r_small in 3/2..2, R_large in 2..5/2] rectangle, which is excluded
from this residual union: the new low normalization and double Gauss
gave L18 physical-v angular prefix
[4.50012357892265e−5,4.50012357894412e−5], within the previously
verified older high/low bracket. This is a code-path cross-check,
not a new integrated region. Exact separate case file explicitly
sets these endpoints and label and is never added to the residual.

### Completed complete across-2 rectangle union (both labels)

All 21 guarded low radial rows finished in both physical labelings.
Large-u L18 finite signed prefix
[0.0003301350573891287,0.0003301350573954120], omitted angular mass
<=0.0000200889586725580, giving full
[0.0003100460987165707,0.0003502240160679701].
Large-v L18 finite signed prefix
[0.0003576460831665520,0.0003576460831831380], omitted angular mass
<=0.0000183246102834653, giving full
[0.0003393214728830866,0.0003759706934666035].
Thus the whole disjoint macroregion gives

  **[0.0006493675715996572,0.0007261947095345736]**.

The covered entry-10 subtotal after adding this once is
[0.00128882838,0.00219355671]. No true collision tube was added.
The unaccounted domain is now exactly compact A with both ordinary
radii <2, both ordinary and displaced-focus distances >=1/8, and
both physical labels. All earlier signed macro bands have maximum
ordinary radius >=2, so none needs to be removed there (apart from
null seams). This is not yet the full sign.

Cold replay both physical orientations with
ht-contact-entry10-compact-residual-across2-signed-rectangles-grouped-2026-12-21.py
arguments `18 20 u 18` and `18 20 v 18`.
Use ht-contact-entry10-compact-residual-across2-angular-tail-2026-12-21.py
arguments `18 0 u` and `18 0 v`.
The grouped recurrence reuses physical radial moments on each
ordinary-versus-capped branch; algebraic source values and angular
tail geometry are unaffected by clearing its per-panel cache.
The independent known-rectangle replay above uses
ht-contact-entry10-compact-across2-validation-prior-band-2026-12-21.py
`18 22 v 20`; do not count it in the across-2 sum.