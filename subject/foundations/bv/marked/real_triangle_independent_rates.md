# Real-derivative triangle contacts with independent cutoff rates

The [single-mark renormalized limit](real_triangle_contact.md) and
[three-mark sum](real_triangle_summed_marks.md) continue to hold
when the three lower heat times \(a_0,a_1,a_2>0\) tend to zero
**independently**, not merely in fixed ratios. The selected
subtraction magnitude is
\[
 \frac{4\pi^3}{3\sqrt{a_0+a_1+a_2}},
\]
and the same already-computed finite parts survive. This leaves
the same nonzero pairwise-diagonal sum after cancellation of the
total-diagonal subtraction. No assumption is made about the
order or relative speeds of the three limits.

## Uniform Gaussian calibration

For the shown mark, put \(a=a_0\), \(A=4a\),
\(U_*=a/a_1\) and \(V_*=a/a_2\).
The first radial integral in the calibration still has the exact
static value
\[
 J(0;U_*,V_*)=
 \frac{4\sqrt{U_*V_*}}{3\sqrt{U_*+V_*+U_*V_*}}
\]
for every positive \(U_*,V_*\); this gives the displayed subtraction.
For its finite part, after writing \(U=A u,V=A v\), the two
scaled denominators in the difference quotient are
\[
 s+Auv+1+A(1+u+2v),\qquad s+Auv,\qquad s=u+v .
\]
The rescaled rectangle now has endpoints \(U_*/A=1/(4a_1)\)
and \(V_*/A=1/(4a_2)\), both tending to infinity with no relation
to \(A\). Split the denominator increment into one unit and
\(A(1+u+2v)\). For the unit increment the same integrable radial
majorants \(Cs^{-1/2}\) and \(Cs^{-3/2}\), including the measure
\(\sqrt{uv}\,du\,dv\), apply. Its dominated limit is \(-2\pi/3\).
For the extra increment use the mean-value estimate on the inverse
power. On \(s\le1\) the contribution is \(O(A)\); on \(s\ge1\),
enlarge the domain to the whole quadrant and set \(q=u/s\).
Its absolute contribution is bounded by
\[
 C A \int_0^1\!\int_1^\infty
 s^{-1/2}\frac{\sqrt{q(1-q)}}{(1+A s q(1-q))^{7/2}}\,ds\,dq
 \le C'\sqrt A .
\]
Indeed the inner integral is bounded by its extension to \(s>0\),
where substituting \(w=Asq(1-q)\) cancels the angular factor.
One can quantify the unit-increment convergence as well: the
omitted rectangle tails are \(O(\sqrt{a_1}+\sqrt{a_2})\), by the
\(s^{-3/2}\) majorant. Replacing \(s+Auv\) by \(s\) in that
increment costs \(O(A)\) on \(s\le1\). For \(s\ge1\), after angular
integration its radial error is bounded by
\(C\min(s^{-3/2},As^{-1/2})\), using the second derivative of
the inverse power and \(uv\le s^2/4\). Splitting at \(1/A\)
therefore costs \(O(\sqrt A)\).
Thus the finite-part and first-jet calibrations have error
\(O(\sqrt{a_0}+\sqrt{a_1}+\sqrt{a_2})\) without a cutoff ratio bound. The same argument with a positive Gaussian
test exponent \(p|x|^2+q_0|y|^2+r|x-y|^2\) replaces the unit
increment by \(q_0+r\). Its finite contribution to the Gaussian
pairing is \(-4\pi^4\sqrt{q_0+r}/3\), as given directly by the
finite-part formula.

## Uniform distributional remainder

For the derivative on the heat edge, all earlier non-Gaussian
remainder estimates use only the uniform bounds
\(|P_t(p)|\le C|p|^{-2}\) and \(|\nabla P_t(p)|\le C|p|^{-3}\)
off the origin, so those estimates already work independently of
cutoff ratios.
For a derivative on the unmarked edge \(y\), refine the near region
into \(|y|\ll|x|\), \(|x-y|\ll|x|\), and the remaining comparable
region with smooth scale-\(|x|\) cutoffs. On the first region
integrate by parts in \(y\), moving its derivative to the other
propagator, the test, or the cutoff. This uses the integrable
undifferentiated \(|y|^{-2}\) bound, while the other edge is smooth
on scale \(|x|\). On the second region the differentiated edge
already has size comparable to \(|x|\), and the undifferentiated
\(|x-y|^{-2}\) singularity is integrable. On the remaining region
both edge lengths are comparable to \(|x|\).
In each case an order-three test remainder bounds the inner
integration by \(C|x|\); the normalized heat Gaussian then yields
\(O(\sqrt{a_0})\). The far-region bounds are unchanged.
This gives the previous distributional limits on arbitrary
paths to the origin in cutoff space.

Run `python subject/foundations/bv/marked/verify_real_triangle_independent_rates.py`
for a Schwinger quadrature check on two paths with all cutoff
ratios diverging or vanishing (the three times are distinct powers
of a common small parameter). The uniform bounds above supply the
proof; these numerical checks compare their two limiting pairings.
