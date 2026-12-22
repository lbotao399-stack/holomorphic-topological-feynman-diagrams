# Crossing side and relative half-monodromy of the wall fiber

In the open z-edge chart on the explicit angular path, fix real z0 in (0,1). Use the earlier xi=x-kappa r, r=y, b/a=-kappa+i eta with kappa>0, and c=b/z0. The normalized star is
```
D=(1+c r)(xi-xi_*),       xi_* = -(i eta r+kappa c r²)/(1+c r).
```
Take a small fixed r>0 and real parameters; write c=c_R+i c_I, with 1+c_R r>0. The exact imaginary part is
```
Im xi_* = -r [eta(1+c_R r)+kappa c_I r]/|1+c r|².
```
Here c_I<0 near the ordinary wall of the explicit path, because b is in the lower half-plane. At eta=0 the puncture is above the real xi interval. Its real crossing is specified by eta=-kappa c_I r/(1+c_R r)>0, with the factors evaluated at that real parameter. On crossing,
```
xi_* = -kappa c_R r²/(1+c_R r),
x_* = xi_*+kappa r = kappa r/(1+c_R r)>0.
```
Thus the crossing is in the inward open fiber for sufficiently small r, not at its x=0 endpoint. The angular path phase theta(t)=(pi/2+phi)t has eta=-(B/A) sin(theta(t)) and eta'(t_c)>0. Although c and kappa vary on that path, the derivative of the bracket in the imaginary formula at small r is eta'(t_c)+O(r)>0, uniformly near t_c. The implicit function theorem then gives a unique nearby fiber crossing at t>t_c, of offset O(r), and the puncture moves from upper to lower half-plane as t increases. This is a local small-r crossing statement, not a global classification of all fibers.

At the real crossing compare two small detours at fixed r from xi=xi_*-rho to xi=xi_*+rho, rho>0, with the same incoming branch. The upper semicircle is oriented clockwise (argument decrement pi), and the lower semicircle counterclockwise (argument increment pi). Equivalently choose initial argument pi for both, then final arguments 0 and 2pi respectively. For the factor D^(-11/2), the constant nonzero multiplier 1+c r has the same branch in both comparisons, so the corresponding endpoint multipliers from the moving factor are
```
upper detour: exp(+11 pi i/2)=-i,
lower detour: exp(-11 pi i/2)=+i.
```
Their ratio is -1, the exact meridian holonomy of the half-power. This calculation is for the same incoming and outgoing geometric points, with identical radii. Reversing orientation interchanges the two half-turn phases but leaves their relative sign unchanged. The opposite star and the other smooth factors have no local winding in a sufficiently small detour chart, since they are nonvanishing there.

Thus these two bypasses cannot agree as transports of a nonzero off-divisor germ on the downstream interval if both start on the same incoming sheet and nothing else changes the branch. The conclusion is an obstruction to a zero branch jump at this one fiber, not a computed difference of the two-dimensional integrals. A global relative chain can include compensating pieces, a signed numerator can make a particular integrated pairing vanish, and the r->0 corner requires its own regulator matching. No assertion is made that either bypass is a physical Gaussian contour or that its contact correction is nonzero.
