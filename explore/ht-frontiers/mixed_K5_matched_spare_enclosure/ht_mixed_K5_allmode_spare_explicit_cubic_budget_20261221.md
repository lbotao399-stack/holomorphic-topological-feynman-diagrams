# Same explicit cubic-log finite budget for the full physical moving tail

Corrected real canonical 2244343341 with ordinary xy/xu and
half yu. Let \(I_u(h)\) now use the full positive angular
kernel, excluding the nonmoving analytic term. The explicit
statement of the refined pure-mode-zero budget extends to it:
\[
 \left|I_u(h)-8\pi\sqrt\pi B h+
             \frac4{135\sqrt\pi}h^3\log^2(1/h)\right|
 \le 2^{55} h^3(1+\log(1/h)),\qquad 0<h\le2^{-16}.
\]
No assumptions on the sign or value of the subleading
coefficient are needed. The true coefficient B uncertainty
must still be added separately. This is an intentionally
conservative finite analytical estimate, not an archive
endpoint or numerical integration of the actual old complement.

Let \(r=R_u,\ s=\min(R_x,R_y),v=\max(R_x,R_y)\).
Use \(0\le J-J_0\le\min(1,2r^2/v^2)\) by the exact
physical positive-mode sum, \(J\le1\), and height ratios.
The physical *actual* foreign-u shell in the refined
finite budget is bounded by \(2^{49}r^2(1+\log(1/r))\)
and those positive estimates only used \(J_0\le1\),
so they apply unchanged to the increment (or to full J).

In the main spare arc original positive angular profile after
extracted damping has coefficient ≤\(2^{31}\) times
\(r^3/(r^2+t^2)^2\) and retained s/v, with both retained
orders, the physical normalization and conditional angular
bounds \(512,256\) all included; this is the raw prefactor
in the refined finite proof. On \(s\le16r\), use full
t mass <2 and
\[
 \int_0^1\!\int_0^{\min(v,16r)}
      \frac{s}{v}\min(1,2r^2/v^2)\,ds\,dv
       \le65r^2
\]
by splitting at \(v=16r\) (use 1 below and the inverse square
above). This gives increment ≤\(2^{39}r^2\).
In the outer wing with \(s>16r,\ |t|>s/4\) the refined raw
angular prefactor is ≤\(2^{38}(r/s)^3\) times s/v.
Multiply \(2r^2/v^2\) and integrate:
\(\int_{16r}^1\int_s^1 2r^5/(s^2v^3)\,dv\,ds\le r^2\).
Thus this charge is ≤\(2^{38}r^2\).

On the inner main chart, the actual nonangular ratio to
the matched leading geometry is uniformly bounded by 64:
use \(M\le e^2<8\), \(E\le1+5/8\) and the distance
modulus-only factor ≤\(1+20/16\); include \(1/J_0(0)<2\)
if normalizing angular difference to baseline.
With \(J-J_0\le2r^2/v^2\), even the generous bound
\(2^8 r^2/v^2\) suffices for the increment relative to
matched leading density. The latter, integrated over
its retained angles and exact Lorentz law, is bounded by
\(32 s/v\) per dr ds dv, using \(8\pi\sqrt\pi<64\),
two height factors ≤1/2, and two orders.
Its radial integral after the additional factor is at most
\(2^{12}r^2\log(1/r)\) by integrating s first.
Hence all increment pieces together are <\(2^{50}r^2(1+\log(1/r))\)
per dr. Add this to the already explicit mode-zero
subtracted shell bound \(2^{51}r^2(1+\log(1/r))\).
The refined displayed \(2^{55}\) post-radial factor
still bounds that sum and the known radial lower-log integration
terms, giving the asserted cutoff guarantee.
