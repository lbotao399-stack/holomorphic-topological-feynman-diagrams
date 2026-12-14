# Independent check of the ordered Wilson differential equations

The [joint systems](../../explore/line-defects/4d-cs-crossing/chambers/joint.md)
also admit a direct scalar elimination **before** specializing the
denominator deformation. This gives the stated effective order bound
without computing indicial roots in the deformation parameter.
All normalizations below concern individual ordered diagrams.

## Geometry and measures

For two lines, a spectral derivative differentiating the terminal
Gaussian supplies the outward current with negative sign. Factoring
out the Gaussian conductance per derivative leaves
\(x_i=\sigma_i\delta_i t_e M_e/T\), with the two signs as in (3).
A direct exchange consequently supplies **equal** insertions at its
two slots. The radial scale increases the old factorial
\((h-1)!\) to \((h+J-1)!\) and adds the inverse separation to
power \(J\). Thus the extracted sign is \((-1)^{J_A}\).
For one line the test factorials remove the Wick ordering count.
Replacing one spoke by its differentiated spoke inserts
\(-t_e(N_{eY}+z N_{eX})/U\) after the Gaussian.
The extra extreme coefficients in the polynomial product vanish
on integrating the constant test at its bivalent vertex. This
operation is valid before passing from the Wilson span gauge to
the gap gauge, since the former is independent of the bulk
positions. Absolute convergence also controls the extreme terms by
the original forest estimates. They cannot simply be discarded
inside the heat integrand.

To check the current rank, work at total current one. In each
component of a two-line graph with bulk, remove the leaf edges,
retain the internal resistances and solve for internal voltages
with the prescribed inflows and outflows. The net input vanishes
by (5), so fixing the old voltage of one vertex suffices. Distinct
components can use distinct reference voltages. Terminal voltages
are held fixed. All leaf resistances are then the relevant positive
drop divided by the required share and stay positive locally.
For an isolated direct exchange, consistency is exactly equality
of its two shares. On one line the same construction prescribes
injections \(1,s\) at the tests with \(s>0\), outflows of total
\(1+s\) at the spokes and a common ground. These smooth inverses
survive overall resistance scaling. The ordered inequalities are
horizontal and leave the differential rank unchanged.
Thus pushing forward a nonzero family gives a nonzero absolutely
continuous signed measure on its affine share domain whenever some
moment at the specified parameters is nonzero. At zero dimension
use counting measure.

For two lines, powers of the stride coordinates separate points
on the nonnegative compact closure. A polynomial recurrence kills
the signed measure multiplied by that polynomial and by the offset
monomial. The latter is positive almost everywhere, so a nonzero
measure requires the former to vanish identically on the affine
space. For one line the [finite filter](2026-12-13-wilson-shift.md)
works with the coefficient of \(z^p\) instead of \(z^{p-1}\).
The required Laurent clearing exponent becomes
\(p_0+m_0 \deg_P F\) for the recurrence \(F\).
One nonzero moment polynomial is nonzero at all but finitely many
positive \(s\). No assumption of constant sign is used.

## A scalar operator by a single specialization

Use full conductance and gap charts as in (4) of the joint systems.
On one line the bare horizontal degree is \(v-1-2E=-D\) after
dividing by the gauge gap. The heat degree is
\(E+(v-1)h-v(1+h)-E=-E\).
Each current insertion has degree zero for both scales.
The heat degree of the common denominator polynomial is
\(1+(l+1)v\) for one line and \(1+v+(l+1)(v+1)\)
for two lines. Both have horizontal degree two. For each
horizontal order pair take the normalized volume of the resulting
support hull, bounded as in (4), and let \(V\) sum these bounds.
The number of order pairs is finite even when the endpoint orders
are held fixed.

Write \(s\) for the radial variable multiplying all endpoint
variables. Independently deform the common denominator polynomial of
each chart by multiplying each supported coefficient by \(t^{h_a}\)
at exponent \(a\), with the generic integer heights of the
[volume proof](2026-12-13-rational-poles.md). Use the **same** free
parameter \(t\) in every chart. The following operations take place
over the rational function field in \(t,s\) and the external
variables.

1. Form the original rational numerator over a common pole power,
   then deform the denominator alone. Differentiate this deformed
   integral in \(s\) through order \(V\). All resulting monomials
   are admissible since differentiation raises the pole only by
   adding an exponent in the closed support hull.
2. The height reduction for the generic deformed denominator
   expresses all \(V+1\) integrals as rows on at most \(V\) formal
   box periods. Each generic coefficient is nonzero in the field,
   which preserves the triangular leading minor. Find one nonzero
   dependence by linear algebra and clear denominators. Divide
   the resulting polynomial coefficients by their largest common
   power of \(t-1\).
3. Set \(t=1\) in this **dependence**. Its coefficients cannot all
   vanish. The underlying integrals with radial derivatives are
   analytic near one, since on compact subsets of the convergence
   domain the absolute coefficient sums are bounded by constants
   times the modulus of the full denominator polynomial. Indeed
   each marked forest term is dominated by the corresponding
   tree, and horizontal mixed terms use
   \(2|xy|\le x^2+y^2\) with \(|c|<1\).
   For sufficiently small \(|t-1|\) the relative perturbation
   is uniformly less than one. Thus any poles of the intermediate
   reduction matrix cause no loss here.

This constructs a nonzero scalar operator of order at most \(V\)
on the undeformed series. The same argument on any \(V+1\)
mixed derivatives, without radial scaling, bounds their joint rank
by \(V\). The radial construction suffices for finite determination.
For an operator \(\sum d_{ij}s^j\partial_s^i\), the largest shift
\(a=\max(i-j)\) gives a nonzero polynomial
\(\sum_{i-j=a}d_{ij}n^{\underline i}\) in falling factorials.
Each other term at order \(n-a\) uses a lower degree. Even when
\(n-a<0\), all leading falling factorials then vanish, so the same
exception list suffices. There are at most \(V\) exceptional
**degrees**, each requiring the full corresponding homogeneous
coefficient. At a specified cosine the construction can start over
its coefficient field, with effective root testing when arithmetic
in that field is effective. This does not evaluate the exceptional
moments or bound their degrees by \(V\).
