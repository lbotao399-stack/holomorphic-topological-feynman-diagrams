# Time-independent moving-source tilted moment bound

Let x have normalized arcsine density
1/(pi sqrt(x(1-x))) on (0,1), and v uniform independent on
(0,1). Set Y=xv and w=1-Y. For xi>=45 and 0<=Q<1, use the
probability tilt exp(xi Y)(1-Qx)^(-3/2).

First remove the second factor for an upper bound on E[w].
Under exp(xi Y), conditional Y at fixed x has density
proportional to exp(xi Y) on [0,x]. Increasing x extends the
upper support and stochastically increases that conditional
law. Hence E[w|x] is nonincreasing in x, whereas
(1-Qx)^(-3/2) is nondecreasing. Their covariance is nonpositive
by the two-copy covariance identity, so the additional positive
tilt cannot increase E[w].

The unweighted product Y has exact density
(1/pi) integral_Y^1 dx/[x^(3/2)*sqrt(1-x)]
=(2/pi)*sqrt((1-Y)/Y). Thus under the exponential tilt alone
w has density proportional to w^(1/2)(1-w)^(-1/2) exp(-xi w).
After s=xi*w, the denominator is >=Gamma(3/2) minus
the tail integral of s^(1/2) exp(-s) from xi to infinity.
That tail is <=(xi+1)exp(-xi)<=46*(3/8)^45, since xi>=45,
sqrt(s)<=s in the tail, and e^-1<3/8 from
e>1+1+1/2+1/6=8/3.

For the scaled first moment numerator, on w<=1/2, use the
convex secant (1-w)^(-1/2) <= 1+2(sqrt(2)-1)w <= 1+5w/6.
This part is bounded by Gamma(5/2)+(5/(6xi))*Gamma(7/2).
On w>=1/2, bound the numerator tail by
sqrt(2)*xi^(5/2)*exp(-xi/2), decreasing for xi>=45,
hence <=10*45^2*(3/8)^22. Both rational tail bounds
are <3/4000 <Gamma(3/2)/1000, using Gamma(3/2)>3/4.

Combining and using the exact Gamma ratios yields
xi E[w] < [(3/2)+(5/6)*(15/4)/45+1/1000]/(999/1000)<8/5.
The (3/8)^45 and (3/8)^22 constants are bounds for e^-1,
not assumptions on physical time. The exact checker asserts
these rational comparisons before evaluating any source sign.
This proves only the angular loss bound, not source positivity.
