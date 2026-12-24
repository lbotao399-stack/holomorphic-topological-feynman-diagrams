# Both signs in a single fixed-label chamber force actual finite-part zeros

Fix any N=2k≥6 in the signed one-moving-height tree. The integer-shape theorem in [the exact finite-part signs](EVEN_INTERIOR_CLUSTER_PARITY.md) gives opposite signs for inactive aggregate shapes 1 and 2 near the antipodal boundary. We realize both signs without exchanging any labeled pins, changing any block membership, or passing through any antipodal pair. Thus the first restored square-root coefficient is exactly zero somewhere on an actual admissible path.

## Permanent blocks and endpoint lifts

Fix cyclic block order A,B,C and permanent labels: A consists of two subdivided pins (shape one); B consists of one direct pin and one subdivided pin (shape two); C consists of the other direct pin and the remaining 2k−6 unmoved subdivided pins (shape k−3/2). This last block may be its one direct pin at k=3. Distinct labeled positions, once chosen below, stay distinct with the same within-block order.

Take small positive τ and δ=arcsin τ. At the first endpoint use lifted center angles
(A,B,C)=(0, π/2+δ, 3π/2−δ).
Here A is the inactive aggregate and B,C the near-antipodal pair with exposed shapes at least one. The A=1 beta sign argument applies unchanged to these exposed shapes; the scalar finite part is negative. At the second endpoint use
(A,B,C)=(−π/2−δ, 0, π/2+δ).
Here B is inactive and C,A are the near-antipodal pair in cyclic order. The A=2 beta sign argument applies; the scalar finite part is positive. The shape at the two exposed clusters need not be fixed between the endpoint constructions, only their exponents nonnegative. Choose the same sufficiently small distinct within-block angular offsets at both endpoints, one offset for each individual label and ordered within each block. The endpoint signs persist for actual distinct pins by uniform conditional finite-part continuity. Take τ small enough for both signs, then offsets small at fixed τ.

## Entire path remains in one chamber

Interpolate the lifted center angles linearly and keep every individual offset fixed. At both endpoints each within-block forward ordered angle difference lies in (0,π). For every A→B, B→C or C→A+2π pair, the forward angle difference also lies in (0,π): the center gaps are π/2+δ or π−2δ, and the offsets can be chosen uniformly smaller than their positive margins. Every such inequality is strict and affine in the path parameter, so it holds throughout. This fixes the cyclic label order and every pairwise semicircle sign; no pair is antipodal, and no two pins collide. Every successive gap is strictly below π, whence the origin is in the strict convex hull. Equivalently the path lies in one convex open system of labeled angle inequalities with fixed lifts.

For continuity of the actual finite part, condition on internal Dirichlet shares in the three permanent blocks, the same fixed probability law throughout. At each path parameter their effective vertices are uniformly close to the three centers. Those center triangles contain a common disk around 0 (the centers vary along a compact path with strict gap margins), so this holds also for all effective triangles after making the offsets still smaller. The triangle finite-part proof using the common interior disk and exterior edge sectors gives continuity uniformly over those internal shares; it also gives real analyticity in the path parameter by the same uniform analytic bounds. Averaging preserves both. There is therefore at least one exact interior zero by opposite endpoint signs. Since the scalar is real analytic and not identically zero on the path, at least one zero has odd finite order. This does not prove the derivative there is nonzero.

At this actual configuration the coefficient of the physical ε^1/2 term is zero. This is invariant under nonzero fixed chord, sheet and source factors. The normalized all-even cancellation guarantees boundedness; it does not imply that the next half-power is nonzero or that the entire physical cut is analytic. The conclusion holds for each even N≥6, in a single explicitly connected no-antipodal ordering chamber at that N.
