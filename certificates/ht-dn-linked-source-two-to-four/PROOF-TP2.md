# Frozen endpoint-to-infinity TP2 certificate (not run)

Seek strict DG(p)<0 for all p>=9 and λ∈[1,2] with one finite
endpoint computation and an analytic propagation, no finite p sweep.
Once separately approved: check SHA256SUMS and run at most once
with 512MiB, timeout 20+1s, fresh exact log:
 (ulimit -v 524288; TIMEFORMAT='elapsed=%R'; time timeout -k 1s 20s python3 -I check.py)
First unresolved box stops.

Set g0(y)=E[yT exp(-yT)] for T~BetaPrime(3/2,1/2) (subscript 0
here labels scalar kernel, not the native j=0 mode). For r=log y,
g0(exp r) is the convolution in r of e^(v-exp v) with the reflected
log-T density, proportional to e^(3u/2)/(1+exp u)^2. Both positive
functions are log-concave on the real line, so the convolution is
log-concave by the Prékopa theorem (finite positive convolution).
Consequently for p>p0 the ratio g0(pX)/g0(p0 X) is nonincreasing
in X>0, by concavity increments in log coordinates.

For rho=(1-X)^2 g, one integration by parts gives
 DG(p)=-int_0^1 g0(pX) W(X)dX, where
 W=rho+X rho'=(1-X)V, V=(1-3X)g+X(1-X)g'.
If V is positive below one zero X* and negative above, then
 int g0(pX)W(X)dX
 >= [g0(pX*)/g0(p0 X*)] int g0(p0 X)W(X)dX.
This follows separately on the two sign intervals. Strict DG(p0)<0
therefore propagates to strict DG<0 at every p>=p0; so J<0 as
well. A J-only endpoint at p0 is not sufficient here.

The checker recovers exact g by dividing the authenticated native
rho polynomial by (1-X)^2, with verified zero terminal coefficients,
then forms V and V' and converts exactly to degree 27 Bernstein
coefficients. On 64 closed λ cells the weight is enclosed at endpoints.
At X=0,1 strict opposite signs are checked, and each directed leaf
in X demands V>0 or V<0 or V'<0. All roots would hence be simple
downward; existence follows from the endpoint signs, uniqueness
from orientation. Omitted full modal V,V' errors are applied after
taking convex Bernstein/de Casteljau enclosures (constant signed
pointwise tail added to each coefficient interval amounts to a
constant scalar shift; its de Casteljau interval correctly encloses
the same error throughout every leaf).

Tail proof: native ambient degree N=2j+3 Bernstein coefficients
for rho are positive, bounded by N+1 from the integral c_M<=1.
Dividing by (1-X)^2 raises each bounded coefficient by at most
N(N-1)/2; degree d=N-2 for g. Thus with M=(N+1)N(N-1)/2,
g,g',g'' have absolute bounds M,d M,2d(d-1)M. The exact formula
V'=−3g+(2−5X)g'+X(1−X)g'' gives sup(|V|,|V'|)
≤(3+3d+d(d-1)/2)M <=(N+1)^5. Tail starts j=13 with mode envelope
2^26*30^5/26!, and successive ratio <=4/(27*28)*(32/30)^5<1/100.
The direct p=9 DG uses the already audited degree-120 erfc tail
and 384-bit arithmetic, independently of J at p=9. No publication.
