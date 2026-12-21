# Matching one mixed regular coefficient with the exact ordinary joint nullspace

This extends the finite matching only. For any ONE specified actual
mixed normalized orbit, the Abel regular coefficient at order t⁵
has an independent convergent definition, and a strictly positive
retained native profile can tune its own regular coefficient there
to that value while preserving both exact ordinary cutoff traces
and the two previously matched mixed logarithms. No numerical value
of the regular coefficient, simultaneous match across all mixed
orbits, or equality of lower analytic coefficients is claimed.

## Independent Abel coefficient and existence of native regular term

Write C=7√π/75 and let a_j be the actual positive normalized mixed
mode k=j−1. The [verified mixed mode asymptotic](ht_mixed_K5_four_orbit_abel_regularity_20261222.md) gives
 G(t)=Σ_(j≥1) (a_j−5C/j⁶)e^(−jt)
 with five absolutely uniformly convergent derivatives at t≥0
(in fact six). Since F(t)=5C Li_6(e^−t)+G(t), the coefficient
of t⁵ without a log, after subtracting the lower Taylor polynomial
and the term −C t⁵ log(1/t)/24, is exactly

 B_Abel = [ −Σ_(j≥1) j⁵(a_j−5C/j⁶) −5C H_5 ] / 120,

where H_5=1+1/2+1/3+1/4+1/5. This is a convergent definition
independent of any native cutoff. The harmonic term follows by
taking five derivatives of t⁵ log t; the fifth derivative of the
Li_6 part equals 5C log(1−e^−t).

For a native mixed joint-null band with smooth polynomial angular
factor, the finite contribution at δ⁵ exists, not just a big-O
bound at that order. To check the only non-uniform angular fiber,
write actual perimeter ℓ and d=h_yu/ℓ∈[0,1/2]. For v=1−w² the
fiber is the principal positive real integrand
 f_ell(v)=sqrt[v(v+(1−e^(-2ℓd))(1−v))] /
          [v+(1−e^(-ℓ))(1−v)],
 against dv/[2sqrt(1−v)]. Subtract from f_ell(v)−1
 the term ℓ(d−1)(1−v)/(v+ℓ). On v=ℓ y the remainder tends to
 sqrt[y(y+2d)]/(y+1)−1−(d−1)/(y+1).
This converges uniformly on bounded y intervals away from zero
and is uniformly bounded at zero. For y≥1, expand the square
root and reciprocal on the bounded nonnegative rectangle of
their relative increments. The corrected remainder is bounded by
 C/y²+Cℓ/y, uniformly in d; here the linear coefficient differs
from ℓ(d−1) by O(ℓ²), and changing v to v+ℓ costs O(y^-2).
The bound is integrated against (1−ℓ y)^(-1/2); its tail from
y=M is O(1/M)+O(ℓ log(1/ℓ)), splitting at y=1/(2ℓ).
Thus the remainder divided by ℓ after v integration has a
uniformly convergent finite limit determined by this integrable
y kernel, including d=0. The explicitly subtracted term uses
 ∫_0^1 sqrt(1−v)/(v+ℓ)dv = log(1/ℓ)+κ+o(1)
with finite κ, obtained by subtracting 1 in the numerator.
Consequently the fiber has a uniform
 1 + (d−1)ℓ log(1/ℓ)/2 + ℓ b(d)+o(ℓ)
 expansion for bounded continuous b(d).

The actual root chart now gives the stated native δ⁵ finite
coefficient: expand the smooth Poisson weights and exterior
damping to first order with uniform bounded derivatives in the
full root; the common collision star is integrable. The
true perimeter/side ratios differ from tangent values at
relative O(δ²) on each fixed scaled band, with O(δ²) band boundary
error, and its volume has leading δ⁴. The same argument applies
to the hard baseline containing the origin (extra factors
T log(1/T) are bounded on the unit tangent ball). Thus the
retained band contribution has a δ⁴ term and a
δ⁵[A log(1/δ)+B] term with remainder o(δ⁵). Its A is nonzero
for the antisymmetric polynomial X=(d−p)/2, because the earlier
mixed leading coefficient pairs X with d and yields E[X²]>0.
An explicit evaluation of its B is not needed.

## Exact three-band tuning

Start from the previous joint-null positive-retention profile
(negative unit window and its separate band 3δ<L≤6δ).
Add copies of the single polynomial X on bands
 r_i δ<L≤2r_i δ with r_i=L0,3L0,9L0 and L0>6.
Take their amplitudes λ b_i/r_i⁵, where (b_1,b_2,b_3)=(9,−10,1).
All bands are disjoint. Each correction preserves BOTH ordinary
cutoff integrals exactly via anchor reflection and moving x/u
antisymmetry; no regular coefficient in either is changed.

The mixed δ⁵ log shift vanishes because Σ b_i=0.
The mixed next difference δ⁷ log shift vanishes because
Σ b_i r_i²=0. Meanwhile dilation of the retained band
δ⁵[A log(1/δ)+B] shifts its regular coefficient by
−A r_i⁵ log r_i apart from r_i⁵ B.
Thus the combined regular shift is
 −λ A Σ b_i log r_i = 8 λ A log 3,
which is nonzero per unit λ and independent of L0. Choose λ to
equal the finite target discrepancy divided by 8A log 3.
Then choose L0 sufficiently large: the sup of the added profile
is at most |λ| max|b_i| ∥X∥∞/L0⁵, so can be made <1/2 on
its disjoint support, keeping strictly positive retention.
The δ⁴ coefficient is unchanged by this specific antisymmetric correction, because its leading tangent average E[X] vanishes. This is not a proof that it agrees with Abel's δ⁴ coefficient; see the [simultaneous matching obstruction](ht_mixed_K5_regular_fifth_simultaneous_obstruction_20261222.md). The construction does not match the entire Abel germ. A single λ is chosen for
the one orbit under consideration.
