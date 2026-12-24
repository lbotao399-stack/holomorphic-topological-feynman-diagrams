# Positive second coefficient of the normalized lower physical gauge slope

Use the same physical normalization and shared exterior coefficient
box as AXIS_SLOPE_PURE_FIRST_JETS_COMPARISON.md. Let \(t=1/r\),
\(y=1/g\), \(u=y^2\); \(F(t,h,y)\) is the centered source-zero
polynomial in \(h=y+\xi/r\). Write the pure polynomial as
\(R(h)+tP_1(h)+t^2P_2(h)+O(t^3)\). If \(z\) is the chosen simple
positive limit root of \(R\), define \(y(t)=z+a t+b t^2+O(t^3)\)
along its moving physical axis; write \(\mathcal S(t)\) for the
one-sided normalized physical gauge slope there.

The cube moments give, exactly to the order indicated,
\[
 F(t,h,y)=R+t\big(P_1+uR''/12\big)
       +t^2\big(P_2+uP_1''/12+u^2R^{(4)}/288\big)+O(t^3).
\]
Indeed the centered second moment is \(t/6\), the fourth is
\(t^2/12-t^3/60\), and the next even moment starts at order three.
On the diagonal define
\(B_1(q)=P_1(q)+q^2R''(q)/12\) and
\(B_2(q)=P_2(q)+q^2P_1''(q)/12+q^4R^{(4)}(q)/288\).
Then
\[
 a=-B_1(z)/R'(z),\qquad
 b=-[B_2(z)+a B_1'(z)+a^2R''(z)/2]/R'(z).
\]
All remaining derivatives below are evaluated at \(z\). Put
\(K=F_u/(t F_h)\) on the implicit root, analytically extended to
\(t=0\). Its constant and linear coefficients on the moving
axis are
\[
 k_0=R''/(12R'),\quad
 k_1=\frac{P_1''/12+z^2R^{(4)}/144+aR'''/12
       -k_0[P_1'+z^2R'''/12+aR'']}{R'}.
\]
This includes the motion in \(h\); the axis motion in \(u\) does
not contribute at order one to \(K\), because \(K(0,u)\) is
constant on the root. Thus \(k_1\) equals the partial \(t\)
derivative of the root-conditioned response at fixed \(u=z^2\).

Now \(\mathcal S=y^2+2t y^3 K\), so
\[
 [t^2]\mathcal S = a^2+2zb+6z^2a k_0+2z^3 k_1.
\]
The previous exact cancellation removes the covariance from
\([t]\mathcal S=-2zP_1(z)/R'(z)\), but it does not remove all
cube terms from this second coefficient.

For the lower axis, the established exact saturation theorem gives
\(0.01104961<-a<0.01370274\) and
\(0.03251816<b<0.10453913\). The lower response replay gives
\(6.26<k_0<8.33\), \(|k_1|<105\) and root bracket
\(0.003885<z<0.003962\). All bounds use the same shared perturbation
box. Combining them by exact rational interval arithmetic gives
\[
 0.00035<[t^2]\mathcal S_{\rm lo}<0.00103.
\]
The negative contribution \(6z^2a k_0\) and both signs of \(k_1\)
are allowed in the certificate. This is a positive coefficient in
the physical normalized slope at its own second entry; it is not
a curvature claim at all finite counts. No second-coefficient
sign is asserted for the upper axis.

Dependencies: SECOND_ENTRY_ONSET_SATURATION.md with
second_entry_onset_portable.py; LOWER_RECIPROCAL_GAUGE_RESPONSE.md
with lower_reciprocal_gauge_response.py. The standalone interval
composition is lower_axis_slope_second_jet_bounds.py.
