# Convergent same-support modezero secant/Hölder with all endpoint tails

Fixed real canonical mixed K5 2244343341, physical ordinary xy/xu,
half yu. This supplies a complete conditional-lower/upper architecture
in the limit, with explicit ideal-tail budget. It does not compute
the endpoint or extrapolate the present 16-strata surrogate.

Use the exact balanced positive modezero representation
128sqrt(pi) times the integral of
 K_xy Fn_x Fn_y j
 against two retained site measures μ_(9/8) and one spare μ_(5/4).
Here K_xy=(pi/4)e^(−h_xy); by the exact Busemann transfers,
0<Fn_x,Fn_y≤1 and 0<j≤1. This is the normalized physical mode0
variable contribution, not the analytic base or higher modes.

In signed Fermi coordinates, c=cos(theta), v=sin(theta),
sinh(s)=c tan(psi), dA_H=c^(−2) ds dtheta,
 P0 P3=c²/4, P5=c/[2(cosh(s)−v)].
Consequently the measure
 μ_d=(2/pi)(P0 P3)^d P5 dA_H
has exact density
 c^(2d−2)/(pi 4^d) · (1+v/cosh(s)) dtheta dpsi.
Indeed use ∂s/∂psi=c sec²(psi)/cosh(s) and rationalize the
denominator by cosh(s)+v, observing
 cosh²(s)−v² = c² sec²(psi).
No probability normalization occurs. Signed theta reflection
cancels the odd posterior on any symmetric angular window.
In particular, retained d=9/8 gives nonnegative cosine exponent
1/4, spare d=5/4 gives 1/2; total masses M_d satisfy M_d≤pi/4^d.
The line or corner endpoints are measure zero.

Let T_d(delta) be the μ_d mass outside the signed window
 |theta|,|psi|≤pi/2−delta, 0<delta≤1.
By the union bound and odd posterior cancellation on both
full symmetric strips, with p=2d−2,
 T_d(delta) ≤ (2/4^d) [delta + delta^(p+1)/(p+1)].
Indeed the psi strip has width 2delta times theta length at
most pi; the theta strip integrates two copies of sin(theta_defect)^p
bounded by theta_defect^p, with psi length at most pi.
These bounds include the simultaneous ideal corner without
assuming angular separation. All three-site omitted mass
for physical modezero is therefore bounded by
 32pi^(3/2) [2 T_(9/8)(delta) M_(9/8) M_(5/4)
                   + T_(5/4)(delta) M_(9/8)^2].
This is O(delta) with explicit constants and only standard
positive chart measures. The actual producer's existing tighter
special terminal caps can still be used on their matched masks.

Inside the window no ideal metric degeneration remains.
Exact collision need not be cut away: h is Lipschitz at contact,
j has bounded derivative on its complete real interval, and all
ratios A/B are positive there. On any spare cell use directed
separate A and B moments with the positive secant lower and
Hölder upper (same-support lower note). The exact log-ratio gradient
is ≤45/8 even through contacts. Both signed angular coordinate
speeds in the hypberbolic metric are ≤(sin(delta))^(−2) in the
window: theta speed follows |∂theta s|≤|tan theta|, psi speed
from sec²(psi)/cosh(s). Thus in rectangles of side h,
diameter≤2 h(sin(delta))^(−2). The exact gap in each spare cell
relative to true mass is O((h/sin²(delta))²), with explicit
(e^ell−1)²/36 as before when ell=(45/8)diameter. Exact geometry
partition refinement meets all contact cells using only Lipschitz,
without any false uniform higher derivative.

For retained integration, both I(x,y) and its exact local
moment Hölder bounds vary with at most
3 d(x,x') +(5/2) d(y,y') in their logarithms; this follows by
K_xy + physical Busemann transfers + finite log j slope.
Combine conditional interval values at one anchor per retained
cell with these outward factors and exact or certified positive
retained cell masses. This realizes a uniform O(h/sin²(delta))
relative retained enclosure (constant drops out of full measure
ratio); square-root and elliptic moment errors must also converge
with independent directed arithmetic. Active frozen interpolation
or fixed pen4 may not be substituted as if they did.
Taking h≤delta³, interval moment errors summably to zero, and
delta down to zero gives complete two-sided modezero convergence
with explicit rate O(delta) for this conservative architecture.
The lower simply omits the true positive exterior; attach the above
tail budget once to the compact upper. Higher homogeneous modes
or the physical base require their separately validated ledgers.

This gives a singular-endpoint convergence result without assuming
any global compact Hessian bound. It is not a practical claim that
a six-dimensional uniform sample count reaches the full tolerance
efficiently; grade the collar or retain the sharper existing
boundary budgets and concentrate adaptive secants in high-mass
strict compact cells. No GitHub or fixed endpoint change here.
