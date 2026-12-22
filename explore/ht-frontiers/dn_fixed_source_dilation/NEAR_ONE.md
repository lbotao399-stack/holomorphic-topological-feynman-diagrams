# Fixed-source Gaussian dilation as r decreases to 1

Keep the actual unrenormalized amplitude \(\mathcal A=(96\sqrt\pi/5)xF_H\) at the fixed signed Gaussian source \(a=-1\), and \(F(w)=w^2\mathcal A(w)\). Put \(f(x)=F(e^x)\), \(h=(\log r)/2\), and center the comparison at \(x=\log w+h\). The exact crossover equation \(F(rw)=F(w)\) becomes \(D_h(x)=0\), where
\[
D_h(x)=\frac{f(x+h)-f(x-h)}{2h}=\frac12\int_{-1}^1f'(x+ht)\,dt .
\]
The identity holds even through equality by absolute continuity; the strict monotonicity argument below can also be applied directly to the difference.

**Local classification away from equality.** At an analytic stationary point \(x_0\), suppose \(f'(x_0+u)=a u^m+b u^{m+1}+O(u^{m+2})\), \(a\ne0\), \(m\ge1\). On a fixed sufficiently small collar of \(x_0\), for all sufficiently small \(h>0\): if \(m\) is even there is no crossover because \(f'\) has the same strict sign except at the single point; if \(m\) is odd there is exactly one simple crossover. For the odd case, \(f''\) has sign \(a\) away from \(x_0\) in the collar, therefore \(D_h'\) has that strict sign by the integral equation; the signs at the two fixed endpoints are opposite by uniform convergence to \(f'\). For exact positioning insert \(x=x_0+hv\) and divide by \(h^m\). The resulting analytic function at \(h=0\) is \(a(1/2)\int_{-1}^1(v+t)^m dt\), with value 0 and v-derivative a at v=0. Its h derivative at (0,0) is \(b/(m+2)\). Thus
\[
x=x_0-\frac{b}{a(m+2)}h^2+O(h^3),\qquad
w=\exp\!\left(x_0-h-\frac{b}{a(m+2)}h^2+O(h^3)\right).
\]
This includes degenerate odd stationary orders; simplicity is a property of the crossover for each small positive h, not of the limiting stationary point.

On a compact analytic interval whose endpoints are nonstationary, the small-h crossover count is exactly the number of odd-order stationary points in the interval. Finiteness follows by analyticity/nonconstancy; away from the zero collars uniform convergence controls the sign. No small-h crossover has its centered x in a fixed smaller equality collar: F is strictly decreasing through equality from its known F′ logarithmic divergence, so f(x+h)<f(x-h) there.

There is at least one odd-order stationary limit on each side away from equality and the endpoints. On the left, F′>0 near zero by \(c_L>0\) and the differentiable endpoint, and F′<0 in the equality collar. On the right F′<0 near equality and F approaches \(c_R\) from below with \(c_1<0\); taking a sufficiently large base point and a larger value closer to the limit, the mean value theorem gives a positive derivative somewhere. Each compact interval joining opposite derivative signs contains an odd stationary order by analyticity. These one-left/one-right guarantees cause actual small-h crossover branches. This does not prove an exact number on the half-line. In particular, ruling out sequences escaping to infinity as h→0 would need an eventual sign of \(F'\) or a dilation error uniform relative to \(h\). The known \(w^3\mathcal A'\to-2c_R\) only gives \(wF'\to0\), not its sign; the expansion at fixed dilation \(r>1\) cannot be differentiated or used when its leading \(r-1\) factor vanishes. 

The [direct far derivative proof](FAR_DERIVATIVE.md) supplies precisely the missing uniform exclusion and upgrades this to a global small-dilation correspondence.
