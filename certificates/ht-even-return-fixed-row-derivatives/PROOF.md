# Fixed-row upper-crossing derivatives

Keep one shared exterior/source vector throughout. All bounds use the same direct36 shared monomial error tolerance 10^-9 and therefore the existing physical 20-coordinate max-radius 10^-1089. Let y=1/g, z=z_H be the perturbed limiting upper entry, and Xi(n,y)=n[h(1/n,y)-y] the actual upper raw source (positive where used). For a crossing against fixed a write y(s)=y_as, g(s)=1/y(s), U(s)=Xi(a,y(s)). Set A=h_t(0,z) and F=h_tt(0,z)/2. Continuous counts are auxiliary implicit-root interpolations; only integer counts identify diagrams.

## High fixed row

Take real s>a>=160 in the previously certified ratio-free chart. Its endpoint-sign, positive-branch, and transverse-root arguments are scalar inequalities in 1/a and 1/s with no arithmetic integrality premise. Set S=(Xi(s,y)-Xi(a,y))/(s-a). At the root S=0, the existing secant bound is 5/6 < -S_y < 5/3. Differentiation at fixed y gives
  S_s=(s-a)^(-2) int_a^s (R-a) Xi_RR(R,y) dR.
The same signed-strip curvature proof gives 41/(50 R^3)<Xi_RR<29/R^3 throughout the intervening real counts, and the integral with Xi_RR replaced by 2/R^3 is 1/(a s^2). Thus by implicit differentiation,
  123/(500 a s^2) < y'(s) < 87/(5 a s^2).
Since a <= -Xi_y(a,y) < 7a/6,
  123/(500 s^2) < -U'(s) < 203/(10 s^2).
In particular g and U decrease; y approaches z by the previous bound z-y <29/(2as), so U approaches Xi(a,z). The existing compact chart bounds give Xi_RR=(2F+O(1/a))/R^3, S_y=-1+O(a^-2), and -Xi_y(a,y)=a(1+O(1/a)), uniformly in s>a. Substitution above proves dU/d(1/s)=F+O(1/a) without an upper count-ratio restriction. Strict derivative bounds follow directly from the integral, not by differentiating inequalities at integer counts.

## First six fixed rows

For a=1,2,3 and real s>=400, the fixed-mixed-count proof gives y(s)<z-1/(4s); with -D_y<7s/6 for D=Xi(s,y)-Xi(a,y), this gives -g'(s)>3/(250s^2). Here D_y<0 follows from Xi_y(s,y)<=-s and the early slope in (-2a,0).

For a=4,5,6 the accompanying exact affine replay strengthens Xi(a,z)>A+1/20 to Xi(a,z)>A+2/25. It is the existing correlated divided-residual test with both appearances of its candidate offset changed to 2/25, keeping the perturbed limiting-root relation and the exact same affine inputs. The full finite-s existence and transversality again extend to the auxiliary real s>=400: only the low count is fixed as an integer, while the high-chart endpoints and slopes are uniform scalar inequalities. At y*=z-1/(25s) the bounded offset derivative |a1'|<11/2 and curvature h_tt<29 give
  Xi(s,y*) < A+1/25+(29/2+11/50)/s < A+2/25 < Xi(a,y*).
Consequently y(s)<y*. At y*, differentiation at fixed y gives
  partial_s Xi(s,y*) = z-y* - int_0^(1/s) v h_tt(v,y*) dv
                       > 1/(25s)-29/(2s^2) >= 3/(800s).
The tilted-chart bound partial_y partial_s Xi<0 on the intervening chart makes this derivative strictly larger at y(s). Since 0<-D_y<7s/6 there, y'(s)>9/(2800s^2). Now z^2<15 and y(s)<z imply -g'(s)>3/(14000s^2). Since the fixed early branch has Xi_y(a,y)<0, U'(s)<0 as well. Integrating gives g(s)-g(s+1)>3/[14000s(s+1)] for a=4,5,6; the first three retain their stronger bound. No derivative or mixed lower-cutoff claim is made for s<400. These are raw coordinates of crossings, not signed amplitude values or separately perturbed comparisons.

## Provenance and replay

Replay locally with:
    python3 -B check.py 1/1000000000 | cmp check.log -
Mathematical dependencies are the signed high-count curvature and ratio-free chart (crossing_separation), first-three separated and fixed-count drift, and the first-six order certificate with its early endpoint and tilted slope bounds. Public baseline pins: high-count separation 48f814dfd11c47401e56006f31d0c5fc4a0899c6, first-three mixed separation ba8185ac143f1f232d12a69e0f0367296fe0f12f, first-six transversality/order 15919167442e6ebe074949e9b1aca49c270deb8a. The present auxiliary derivative arguments do not need fresh integration.
