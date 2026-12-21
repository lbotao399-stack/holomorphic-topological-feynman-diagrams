# Obstruction for nonnegative compactly supported native omission profiles

Fix a bounded nonnegative BV function ψ on [0,∞) with compact
support, nonzero as a Lebesgue class, and use the retained
whole physical trace weighted by 1−ψ(L/δ), where
L=h_xy+h_xu+h_yu is original shape perimeter. For a literal
fractional omission one may further impose ψ≤1; neither the
coefficient formula nor the obstruction needs this extra bound.
Smooth nonnegative windows are included. Let
 μ_r=∫_0^∞ ψ(s) s^(r−1) ds, which is strictly positive for r>0.
No assertion here concerns signed profiles, δ-dependent changing
profiles, additions of counterterms, or damping in angular modes.

Let M(ell) be the original physical mass of {L≤ell}. The omitted
profile mass is Oψ(δ)=∫ ψ(s) d[M(δs)]. Integration by parts gives
 Oψ(δ)=−∫ M(δs) dψ(s).
There is no lower endpoint term, as M(0)=0, or upper term by
compact support. Representatives differing at jumps do not change
the result because M is continuous. In fact the pushforward by L
is absolutely continuous: use root normal coordinates and radial
rays in the joint 4D tangent vectors. Along a nonzero ray the two
root-edge lengths sum to a strictly positive constant times radius,
and the third distance is nondecreasing by geodesic convexity
in hyperbolic space from the common origin. Therefore L grows at
least linearly with radius, its inverse is Lipschitz on the radial
range, and null target sets have null pullbacks by radial
integration. A BV profile supported only on a null set is hence
a no-op, not a counterexample.

For ordinary carriers, the hard result was
 M(ell)=(C_ord/6)ell⁴ log(1/ell)+O(ell⁴).
It follows directly that
 Oψ(δ)=(4 μ_4 C_ord/6)δ⁴ log(1/δ)+O(δ⁴).
Indeed −∫s^r dψ=r μ_r, and the additional s^r log(1/s) is
bounded on the compact support (zero at s=0). The hard remainder
is uniformly bounded under the finite total variation of ψ.

For the mixed carriers the hard result was
 M(ell)=A ell⁴−B ell⁵ log(1/ell)+O(ell⁵),
 A=√π/45, B=4√π/675.
The same calculation yields
 Oψ(δ)=4 μ_4 A δ⁴−5 μ_5 B δ⁵ log(1/δ)+O(δ⁵).
These statements use the hard all-root expansion and introduce
no new ideal or angular boundary split.

The retained native scalar is the undamped value minus Oψ.
Its leading logarithm coefficient is strictly negative ordinary
and strictly positive mixed. The retained Abel trace has first
log coefficient strictly positive ordinary and strictly negative
mixed. Thus within this whole regulator class neither leading
log agrees with the corresponding Abel coefficient, even allowing
a positive constant rescaling of δ or addition of analytic terms.
The claim holds for each pinned physical normalized carrier and,
since all normalization multipliers are positive, also for each
individual original Schwinger scalar.
