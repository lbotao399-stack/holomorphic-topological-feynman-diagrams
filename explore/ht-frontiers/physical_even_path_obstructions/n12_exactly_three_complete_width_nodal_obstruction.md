# Three complete positive internal-width integrations with the fourth held

For the actual signed twelve-loop graph of the [four-width theorem](n12_complete_four_internal_width_obstruction.md), fix the original internal edge (4,13) at width 1. Integrate the three other added original internal widths on (4,10),(4,11),(4,12) independently over their **full** positive axes. Their crossing leaf widths and all other fixed widths keep the same values as in that theorem. The resulting moving-w-cutoff function is not of ordinary algebraic-dlog word-field type, even after finite algebraic covers and algebraic operations. This upgrades the [named compact three-width domain](n12_exactly_three_compact_width_obstruction.md) without integrating the fourth width or changing the source.

## Signed full-domain Schwinger reduction

The frozen inverse width is a4=1/2. For the three varied widths, a_i=(1+t_i)^(-1), σ=Σa_i, and u_i=a_i/σ. On the actual full positive domain, 0<σ<3 and all u_i>0, Σu_i=1, σu_i<1. The signed Schur/Hafnian factorization from the compact-domain proof is independent of the relative coordinates after accounting for the complete Jacobian. Its exact relative multiplier is
\[
 M_3(\sigma)=\sigma^{7/2}\int_{\substack{u_i>0,\ \sum u_i=1\\\sigma u_i<1}}\prod_i u_i^{1/2}\,du_1\,du_2 .
\]
For 0<σ<1 this is (2π/105)σ^(7/2), and for 1≤σ<3 it is the actual bounded nonnegative truncated Dirichlet weight. The effective inverse return coordinate is b=(1000+1/2+σ)^(-1), covering [2/2007,2/2001]. The boundary between the two pieces is b_1=2/2003; the upper endpoint β=2/2001.

The existing Gram positivity proof makes the actual original x,y,z integrations absolutely and locally uniformly convergent on the positive w germ for the entire b interval. In the transformed sum, M_3 is bounded on a finite interval. In particular this argument includes arbitrary tails in all three original width variables. The two original based monodromy contours are uniform on this b range by the exact replay below; their strict signs, compact z detours and uniform O(z^(-5/2)) tails apply to the same signed numerator of degree five and precision power 15/2. Thus the original double variation commutes with this entire actual signed width integral. A separate exact original-matrix replay verifies the split normalization with the fourth width held, in both regimes σ=2/3 and σ=5/2.

After the two original variations and the w derivative, the untruncated piece, up to a fixed nonzero constant and orientation, is the integral from b_1 to β of the same third-kind relative differential as before:
\[
 \eta= \frac{(1-kb)^4}{b^4} R(w,b)\,\frac{db}{Y},\qquad
 Y^2=(1-kb)q(w,b),\quad k=2001/2 .
\]
Its only possible residues are at the two points over b=0 and are ±r(w). The new upper endpoint β is itself the **fixed** branch point of this quartic, unlike either endpoint of the compact three-width proof. At a regular w the integral is well-defined there (the coefficient vanishes to order four in b−β before division by the simple square root).

## A single nodal loop gives one nonzero compact cycle

Choose a w event at which one moving branch root b=ρ(w) meets the fixed branch β. The checker finds three such events, all simple collisions with exactly two branch points meeting, b_1 and b=0 regular and the remaining two branch points distinct from β and each other. The moving branch root has nonzero w derivative at each event. Use the upper w half-plane from the real positive base to the top of a small nodal disk (avoiding the finite relative discriminant set), loop once, and return along the inverse approach. This base transport is compatible with the original real b contour; along an upper approach the possible raw moving branch contacts of any fixed real b in the interval are real.

Here the moving-endpoint Abel argument for a smooth relative quartic is replaced by an explicit local annulus argument. Set x=b−β and δ=ρ(w)−β. In a small common b disk containing the colliding branches but no others, absorb the nonzero analytic unit into the square root. The local cover is y²=x(x−δ), with parametrization
\[
 x=\frac{\delta}{4}(\tau+\tau^{-1}+2),\qquad
 y=\frac{\delta}{4}(\tau-\tau^{-1}) .
\]
The endpoint at the fixed branch x=0 is τ=−1 for all δ. At a fixed nonzero anchor x=x_0 near the outer edge of the local disk, the two lifted values of τ are reciprocal, one asymptotic to 4x_0/δ times a nonzero analytic unit. Under the single small loop, either chosen lift at the anchor therefore winds exactly once around zero, with opposite signs for the two lifts, while τ=−1 stays fixed. The difference of the transported and original local relative paths winds exactly once: integrate dτ/τ over the boundary of the continuously transported path strip, or use the endpoint winding numbers. This is not a half-cycle or the zero variation of an endpoint that leaves the whole local chain fixed.

Outside the disk all projected pieces can be fixed locally on matching analytic sheets. The local τ cycle is the compact vanishing cycle. It is primitive and nonzero in the global elliptic curve: the double covers of the disk containing the two colliding roots and its complementary disk containing the other two roots are annuli, and their core survives when the two annuli are glued. Meromorphic branch-point poles have zero residue. Transporting back along the based path can add puncture loops, which will be accounted for by the same residue normalization as in the compact three-width proof.

## The genuine truncated tail is unchanged

For held real b in [2/2007,2/2003], the three roots of q in w occupy three exact real monotone bands. Each of the three nodal event w values at b=β is outside all three tail bands. The minimum separation, certified exactly below, is
\[
 \frac{844219285631066012}{169352373322794345314983340282625}>4\times10^{-15}.
\]
The only moving w poles and branch divisors of the raw recovered relative form are the factors of q=gL1. The extra factor (1−kb) is a fixed positive unit throughout the real tail interval. Consequently the actual truncated multiplier M_3(σ) can be kept fixed on its real contour and its integral continued through the entire small nodal disk. It has identity monodromy there, so it also has identity variation around the whole based secondary loop. No untruncated replacement of the tail is made.

## Nonzero residue-normalized obstruction

The secondary variation of the actual full three-width integral after the original two variations is the η-period of the nonzero compact vanishing cycle, up to an orientation sign and possible puncture periods ±2πi r(w). The first-w-jet computation of the compact three-width theorem uses exactly this same η at w=1; only integration endpoints have changed. It gives rank 47 for η, rank 50 for its w derivative, and nonzero second-kind quotient of the residue-free derivative:
\[
 (137350,669386)\pmod{1000003},\qquad
 (234043,523584)\pmod{1000033}.
\]
Thus dividing the vanishing-cycle period by r(w) and differentiating kills any puncture-period constants and leaves the period of a genuine nonzero second-kind class. The nonconstant quartic j and irreducible elliptic monodromy give a non-Liouvillian period of that normalized derivative along the nonzero compact cycle. This remains true after any finite cover fixing the algebraic residue. Starting from an algebraic function of finitely many ordinary dlog words would keep the continued differences, derivative, algebraic residue division and final derivative Liouvillian, a contradiction.

## Reproducible checks

Run the [full-range contour and nodal tail-band replay](verify_n12_full_three_width_nodal_geometry.py) and the [direct signed normalization replay](verify_n12_full_three_width_actual_split.py) using Python, SymPy and the repository code/ directory on PYTHONPATH. Run the unchanged [relative residue-normalized jet checker](verify_n12_three_compact_width_normalized_jet.py) at primes 1000003 and 1000033. This result specifically concerns three whole axes with the fourth held; it is separate from the all-four integral and makes no claim about integrating crossing widths or about any fully definite graph constant.
