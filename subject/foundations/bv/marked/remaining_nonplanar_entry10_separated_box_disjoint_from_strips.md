# Retain the positive separated middle box outside the lower-v focal strip

The earlier rectangular box for entry 10 overlaps the now-enclosed lower-v separated strip exactly in its part with retained small radius \(s=|v|<1/8\): the u box has both focal distances larger than \(1/8\) and \(|u|>1\), so the lower-v adaptive cap is exactly \(1/8\) there. The other three focal strips do not intersect this former separated box. To retain a disjoint subset, **replace** the whole old box by its intersection with \(s\ge1/8\), and do not add the previous tiny prototype (already contained in the original box).

The u prolate rectangle is unchanged. The v chart is the union of:
* \(\xi_v\in[5/4,3/2]\), \(\eta_v\in[-1,-3/4]\);
* \(\xi_v\in[9/8,5/4]\), \(\eta_v\in[1/4-\xi_v,-3/4]\), using \(\eta_v=1/4-\xi_v+y(\xi_v-1)\), \(y\in[0,1]\), with Jacobian \(\xi_v-1\).

Run the original separated-moment engine with that one local triangular replacement; after exact azimuth contraction, all moments are rational in the two shape parameters, including the extra linear Jacobian. Their interval shape factors and Cauchy analytic bounds use the transformed \(c=(\xi_v+\eta_v)/2\) explicitly: with deviations \(\Delta \xi,\Delta y\),
\[
 |\Delta c|\le\tfrac12(|y_0|\Delta\xi+|\xi_0-1|\Delta y+\Delta\xi\Delta y)
\]
by exact cancellation of the two \(\xi_v\)-terms. Original separation ratio \(c/a\le3/11\) still holds. Bound the Green tail by the original full rectangle's absolute budget; restricting the domain cannot increase it. The \(10,20\) run gives prefix \([4.03999996435888,4.04000024673081]10^{-6}\), tail at most \(7.333287\cdot10^{-7}\), so the complete retained subset is in
\[
[3.3066713,\,4.7733289]\,10^{-6}.
\]
There are no K/E evaluations. It is disjoint from the completed exterior, annulus, four joint-focus boxes, all four separated strips, and the signed negative regular prototype. This restricted subset may be used in the aggregate only once; the former full separated-box result is not added. Replay script arguments `10 20`, cold about 32 seconds with parallel work active.


The independent higher-order `16 64` run tightens this restricted box to [4.02506044,4.05493977]×10⁻⁶. The earlier wider enclosure remains valid and is used in the conservative aggregate. [Replay](remaining_nonplanar_entry10_separated_box_disjoint_from_strips.py).
