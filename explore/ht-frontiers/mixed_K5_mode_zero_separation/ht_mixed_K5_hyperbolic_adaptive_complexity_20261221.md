# Hyperbolic cell complexity for physical mixed K5 mode zero

Corrected canonical fixed scalar 2244343341, ordinary xy and xu,
half yu. This is an improvement of the preceding worst-case tolerance
cube-count theorem, not a new numerical enclosure or a run. It uses
both the positive balanced site profile and true intrinsic distance.

## Intrinsic collision charge

Write \(d=h_{ij}\), \(\epsilon\) for the common radial height floor, and
\(\delta\in(0,1)\) for a collision cutoff. In the balanced measures
\(\nu_\alpha=(2/\pi)(P_0P_3)^\alpha P_5\,dA\),
we have \(\nu_\alpha/dA\le(2/\pi)R^{-1}\) and the height
marginal is at most \(dR\). The first follows from
\(P_0P_3\le1/4,\ P_5\le R^{-1}\); the second from the
exact baseline calculation in the independent rim note.
On \(B_{\mathbb H^2}(p,\delta)\), \(R(q)\ge e^{-\delta}R(p)\),
since \(\log\operatorname{sech}\rho\) is 1-Lipschitz.
Hence, using the hyperbolic ball area \(2\pi(\cosh\delta-1)\),
\[
 \nu_\alpha(B_{\mathbb H^2}(p,\delta))
 \le 4 e^\delta(\cosh\delta-1)R(p)^{-1}.
\]
Integrate \(p\) over \(\epsilon\le R\le1\), the third site at total
mass at most 1, and use the bounded positive physical transfers and
distance factor. Summing the three pairs, the actual mode-zero
collision union on the height-truncated domain is bounded by
\[
 1536\sqrt{\pi}\,e^\delta(\cosh\delta-1)\log(1/\epsilon)
 \le1536e\sqrt\pi\,\delta^2\log(1/\epsilon).
\]
The bound does not exclude equal-height orientations and uses no
artificial angle cutoff. Compared with planar epsilon^-4, this only
costs a logarithm. Retained and spare rim charges from the preceding
independent note are unchanged.

## Uniform analytic radius after hyperbolic rescaling

On annulus \(j\le\rho<j+1,\ j\ge1\), divide the azimuth into
\(N_j=\lceil2\pi e^j\rceil\) equal intervals, and use
\((\rho,e^j\theta)\) as coordinates locally (subtracting the local
angular origin). Angular wrap is handled by choosing a local real
lift of the angle. Both widths of each parent rectangle are
bounded above and below by universal positive constants.
Intrinsic displacement is bounded by a constant times coordinate
displacement; near \(\rho<1\) use a finite interior chart with
projected or normal Cartesian coordinates. An exact disjoint five-chart central construction is given below.

Each site position is a unit future vector
\(P=(\cosh\rho,\sinh\rho\cos\theta,\sinh\rho\sin\theta)\).
For complex coordinate perturbation \(|z|\le r\), a **real** Lorentz
isometry moving the site center \((\rho_0,\theta_0)\) to rest gives
\[
 P'=\bigl(\cosh(\rho-\rho_0)+\sinh\rho_0\sinh\rho(1-\cos\Delta\theta),
 \ \sinh(\rho-\rho_0)+\cosh\rho_0\sinh\rho(\cos\Delta\theta-1),
 \ \sinh\rho\sin\Delta\theta\bigr).
\]
Here \(|\rho-\rho_0|\le r,\ |\Delta\theta|\le e^{-j}r\), so
\(P'=(1,0,0)+O(r)\) with uniform absolute constants. This applies
to the central Cartesian chart too by compactness.

For a pair of real center sites separated by \(d\ge\delta\), the
angular denominators, up to real smooth positive site factors, are
\(D(\phi)=\cosh d-\cos\phi\) with \(\phi\) the exact real
relative angular variable of the angular averaging. This follows
also directly from the projected identity: denominator
\((1-p_i\cdot p_j-R_iR_j\cos\phi)/2 =
(R_iR_j/2)(\cosh d-\cos\phi)\).
In common rest coordinates for the first real center and \(d\le1\),
the real pair difference has Euclidean length \(O(d)\), and each
complex change is \(O(r)\) because the second rest frame is related
by a bounded boost and rotations. The hyperboloid bilinear identity
\((P_i-P_j)^2=2(\cosh d-1)\) then shows
\[
 |\Delta D|\le C(dr+r^2),\qquad D\ge\cosh d-1\ge d^2/2.
\]
For \(d\ge1\), place each unknown in its respective rest frame.
The relative real frame transformation can be chosen as a boost
of rapidity \(d\) and spatial rotations. Its norm is \(O(e^d)\).
Thus \(|\Delta D|\le C e^d r\), while
\(D\ge c_1 e^d\) uniformly for \(d\ge1\).
Combining both cases, a radii choice \(r=c\delta\) with absolute
\(c>0\) keeps \(|\Delta D/D|\le1/2\), independently of height.
The true ordinary and half projected angular integrands, the
denominator powers 1 and 1/2 with their positive real angular
laws, have uniformly bounded ratios to their real center values.

The physical one-site factors also have uniformly bounded
analytic ratios: each \(P_a\) is reciprocal of twice the pairing
with a future null vector. In the site's rest frame its purely
spatial Euclidean size equals its positive time component, giving
an \(O(r)\) relative perturbation irrespective of angle or height.
The site height factor is reciprocal of pairing with the future
unit time vector of the original frame, whose spatial norm is at
most its time component. Its ratio is controlled in the same way.
Hyperbolic area in the rescaled polar coordinates has Jacobian
\(e^{-j}\sinh\rho\) with bounded ratio; in the central Cartesian
chart the statement is compact and elementary. These arguments
supply the uniform complex integrand bounds needed for the previous
centered signed fourth-order enclosure.

## Count and a genuinely disjoint central chart convention

Truncate at \(\rho=L\ge1\) (if useful round \(L\) to an integer; then
\(\epsilon=\operatorname{sech}L\) remains within fixed multiples).
For an exact central decomposition: Choose a fixed small \(s>0\) with \(\sqrt2s<\tanh1\), retain central
Cartesian square \([-s,s]^2\) exactly, and represent the complement
to \(\rho=1\) by four polar quadrants centred at each side normal.
On a quadrant \(|\vartheta|\le\pi/4\) the square boundary has
\(\rho_0(\vartheta)=\operatorname{arctanh}(s/\cos\vartheta)\).
Parametrize the annular quadrant by
\(\rho=\rho_0(\vartheta)+(1-\rho_0(\vartheta))v\), \(v\in[0,1]\).
This coordinate rectangle has smooth analytic chart with
nonvanishing Jacobian, bounded displacement, and bounded local
analytic ratios because \(\rho_0\) is bounded away from both
0 and 1. The five regions are disjoint up to boundary.

Subdivide chart rectangles with coordinate widths at most \(2h\)
using an equal-width subdivision per chart axis; all widths are
comparable to \(h\) for \(h\) sufficiently small. The total number
of site cells inside height floor is
\(O(h^{-2}\sum_{j\le L}e^j)=O(\epsilon^{-1}h^{-2})\), so the
triple count is \(O(\epsilon^{-3}h^{-6})\).
Discard only triple cells whose center has a pair distance \(<\delta\).
By the intrinsic Lipschitz displacement bound, all discarded
points lie in the \(2\delta\) collision union if \(h\le c_2\delta\).
On accepted cubes apply centered even Taylor with the verified
\(r=c\delta\); the positive physical sum of enclosure widths is
\(O((h/\delta)^4)\), and angular approximation/rounding can be
allocated separately. This estimates a whole domain as a sum of
disjoint accepted chart cells plus positive omitted charges.

Choose \(\epsilon\asymp\tau\),
\(\delta\asymp\sqrt{\tau/(1+\log(1/\tau))}\),
and \(h\asymp\delta\tau^{1/4}\), with sufficiently small fixed
constants. Then all error contributions are \(O(\tau)\), and
the conservative cube count is
\[
 O\!\left(\tau^{-15/2}(1+\log(1/\tau))^3\right).
\]
This improves the preceding uniform Cartesian exponent \(45/2\)
in the formal guaranteed finite count. It does not estimate angular
or high-precision arithmetic work in each cube, claim industrial
feasibility, use an unsigned extrapolation, or alter any certified
archive endpoint.
