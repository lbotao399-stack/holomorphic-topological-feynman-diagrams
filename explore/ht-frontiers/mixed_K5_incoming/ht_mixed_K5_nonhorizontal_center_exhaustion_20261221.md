# Full nonhorizontal center bounds at the equal-disk incoming endpoint

Work with the canonical site exponents (x=(3/2,1/2,1)),
(y=(3/2,1,1)), (u=(1/2,2,1)). Write the two positive radial
cosine gaps as (A,B), (E=A+B). Near simultaneous radial endpoints
the two radial measures are smooth multiples of (E,dE,d(A/E)).
This note treats the center sectors not covered by the earlier
opposing horizontal-tail argument, and treats the angular finite part
only along the incoming imaginary axis. It does not establish outgoing
complex continuation. Bounds are on iterated angular integrals, not on
the original absolute integrand.

The angular finite factor is uniformly bounded on this incoming
family, including the two corners: ((T,d)=(0,0)) and
((T,d)=(ipi,ipi)). Use its local finite kernels at these corners
(or the defining v-integral and the comparability of (1-n) to the
largest endpoint gap there); away from them (n
e1), except at the
same benign coincident endpoint. It depends only on the angular
difference (w), not on the center and not on the jointly rotated angle.
All the integrations by parts below preserve (w). In particular they
do not differentiate the angular finite factor.

## Ideal neighborhoods in wider sectors

Conjugate one ideal endpoint to 0 in the upper half plane and write
(x_{m hor}=pm r, p=rv), where (p) is the height and (r>0).
For (0<vle V), at fixed finite (V), the center diagonal weight
times area is bounded by (C r^{s}v^8,dr/r,dv), with
(s=10-2(a_j+b_j+c_j)in{3,4}); the three symbols in the sum
are the site's three powers on the ideal anchor (j).
Indeed the anchor (j) supplies
((x_{m hor}^2+p^2)^{-(10-s)/2}) and the remaining two
denominators are comparable to constants, while the numerator is
(p^{10}) and area (dr,dp/p^2). In this wider sector the two
clustered (nonideal) angular cosines have zero direction separation
comparable to (p) and their separations from the ideal-anchor zero are
comparable to (v), modulo antipodality. The formula follows directly
from the upper-half-plane unit Busemann vectors: for finite anchor
(a), the vector is
((2p(x_{m hor}-a),p^2-(x_{m hor}-a)^2)/
 ((x_{m hor}-a)^2+p^2)); for infinity it is ((0,-1)).
Choosing the fixed (r) cutoff sufficiently small makes these
comparabilities uniform. For (v) bounded below and above the same
estimates hold with (v) viewed as a constant.

Here is the angular estimate used below. Separate (Ale B) and
(Ble A). In a neighborhood of a small-gap-site cosine zero, combine
any clustered factors whose zero separations are (O(E)) by the
positive Feynman beta parameter formula (their real parts are the
same); the convex cosine has uniformly nonzero angle derivative
there. On the core of size (E), use
(partial_{	heta_y}+partial_{	heta_u}) to lower its combined power
to at most 1. Changing the low-site integration coordinate to this
cosine introduces only bounded smooth Jacobians and exact IBP.
The other, regular-gap site and all angular cutoffs have derivative loss
at most (C_j E^{-j}) relative to their absolute envelopes.
Every regular-gap factor is bounded above and below by matching
positive products of its gap and distance to its zero, since the gap
is at least (E/2). The IBP yields scale (E^{1-a}) for a core
with total exponent (age1), times at most a fixed power of
(1+|log(A/E)|+|log(B/E)|), independent of beta parameters.
For exponent (a<1) the estimate holds without IBP in the core.
On annuli farther than (E), absolute integration gives
(E^{-(a-1)_+}(1+|log E|)), retaining all separated factors.
Any differentiated separated low-site factor is at distance
(gg E); hence the same derivative estimate holds.
Joint rotation preserves (w), so this argument can be applied with
the full bounded finite factor as the untouched multiplier. The
positive envelopes after the derivatives may be integrated in the
original two angles by Fubini. All radial ratio logarithms have
uniformly finite integral. Smooth partitions at the zero scales or
at fixed angular windows incur only the derivative losses just used.

* For (vlesssim E), merge all three cosines at each site.
  The independent angular norms cost (E^{-5}) in total
  (each site sum is (7/2)). The center (v)-integral supplies
  (O(E^9)).
* For (vgtrsim E) and (plesssim E), merge the two clustered
  factors at each site. The sum of the two worst E exponents is at
  most 3. For each site with ideal-anchor exponent (a), it is
  (max((a-1)_+,(7/2-a-1)_+)); use the canonical vectors.
  Loss in separated cosine powers in (v) is at most (v^{-11/2})
  in total (coarse bound). Integrating (rlesssim E/v)
  supplies (E^s v^{-s}). Even for (s=4) the extra (v)
  integration from (E) loses at most (E^{-1/2}).
  This sector is integrable against (E,dE) with room.
* For (pgtrsim E), treat all zeros separately. For each
  selected site cosine of exponent (a), use factor
  (E^{-(a-1)_+}) with its two other losses at their
  known separation scales (p) or (v); logs are allowed.
  Far-from-all-zero angles satisfy one of these bounds, by assigning
  the nearest zero and using the triangle inequality on the circle.
  For the two sites jointly write the resulting term as
  (E^{-e}p^{-f}v^{-g}). Then (f+gle7, ele3/2, fle7/2).
  If (f>3), both sites must choose cluster roots and their farther
  cluster powers must be (3/2) and 2, respectively. The selected
  cluster roots then both have exponents at most 1, so (e=0).
  On inserting (p=rv), the exponent (8-f-g) of (v)
  is at least 1. The (r)-integral from (E/v) costs at
  worst ((E/v)^{-(f-s)_+}) times one logarithm.
  Therefore the worst overall E loss is (E^{-3/2}) times
  logarithms, which is integrable against (E,dE).

All comparability constants in the sector boundaries can be enlarged
to leave overlap. At fixed positive incoming regulator every integral
above is absolutely legitimate before IBP. Bounds apply uniformly to the
transformed iterated integrals as the regulator tends to zero.

## Thin center corridor, but not both angular directions horizontal

In thin Fermi coordinates (x_{m hor}=pt), (|t|le t_0),
the singular cosine zeros all lie in a small horizontal direction
window or its opposite. Choose nested smooth windows so outside the
smaller one all three cosines stay uniformly away from zero.
If both sites are outside, there is nothing to estimate. When only one
site is in the potentially singular windows, combine its two clustered
cosines by the beta parameter formula for all (p) (real parts are
positive and equal). Its ideal cosine and this convex cluster cosine
are independent local coordinates in ((t,	ext{common angle})):
at (p=t=0) their transverse derivatives are the same up to a
nonzero constant while their angle derivatives are opposite.
Continuity and compactness in the beta parameter preserve the
nonzero determinant across sufficiently small fixed windows.
For the other site all factors are smooth bounded; the measure and
cutoffs are smooth with bounded derivatives after factoring out
the ideal height profile (p^s dp/p). Lower the two powers
independently by IBP holding the other cosine fixed. This gives only
a fixed power of radial-gap logarithms, uniformly integrable.
The angular kernel remains untouched because (w) stays fixed.

Outside ideal neighborhoods, the regular boundary arcs have diagonal
center weight (O(p^{10})) and area (dp,dx_{m hor}/p^2).
All three zero separations are comparable to (p) uniformly on
compact arcs, because their distinct ideal anchors lie outside the arc.
For (plesssim E) the all-merge estimate (E^{-5}) is dominated by
(O(E^9)) center mass; for (pgtrsim E) the separated estimate costs
at most (E^{-3/2}p^{-7}) times logs and is integrable in both
variables. A finite upper-half-plane atlas covers the boundary
circle off the ideal neighborhoods.

The sectors above have bounded incoming integrals even at the endpoint;
they cannot supply the compact-side radial log. To conclude for the
full center integral, additionally use the checked opposing horizontal
tail estimate and the full compact-center argument, with matched
orientation cutoffs; this note supplies no independent re-audit of their
coefficients.
