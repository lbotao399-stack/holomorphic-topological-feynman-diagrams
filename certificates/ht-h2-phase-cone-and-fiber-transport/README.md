# Phase-cone obstruction, safe prefix, and a local bypass question

This summarizes the independent-width signed split-integrand result. It does not identify an original Gaussian contour. Supporting exact proof notes are pinned by SHA-256:
```
33dbd65c8d20a36bd791fdfd574a119a4bd50d227aa8ef44b371554b16a947d8  independent-width safe path
baf3718ffea02d98c1fe1afc4b46894d8862aed1f2353ad20b75e25f58ae786f  common-phase cone topology
2202381304871bf945ff5ab53189e21e451d32915371545eb0c438aa41567552  Gaussian transport test specification
```

For finite nonzero a,b, the three polynomial coefficients a,b,ab lie in some strict common half-plane if and only if their principal phases alpha,beta satisfy
```
|alpha|<pi, |beta|<pi, |alpha-beta|<pi.
```
Necessity is intrinsic: the ratios ab/a=b and ab/b=a cannot be negative real, and after placing all three in one arc of width less than pi the unique principal differences relative to ab are -alpha,-beta. Their diameter with zero included is less than pi. Conversely the diameter of these three lifts equals the largest of |alpha|, |beta| and |alpha-beta|, so the inequalities construct the required arc. This is a product of positive moduli and an open convex phase hexagon; a modulus or winding excursion within it gives no alternate phase lift.

For the target a=iA, b=-i(A+E)/(1+iA), put B=|b|, phi=pi-atan(1/A), and use the explicit path from positive widths
```
a(t)=A exp(i pi t/2), b(t)=B exp(-i phi t).
```
Every compact prefix with t<t_c=pi/(pi/2+phi) has a uniform common-sector lower bound by the positive monomial sum. Combined with the actual signed support orders, this gives ordinary holomorphic continuation of the reduced split integral on the fixed real cube along that prefix. The target lies strictly outside the phase cone (alpha-beta>pi). Any finite nonzero path from positive widths therefore first hits the boundary of the cone, whether or not it later uses this same angular path.

At an open edge of the phase hexagon exactly one pair is antipodal. The corresponding real linear U-normal forms at the cube axes, up to a positive axis-coordinate factor, are:
```
x-axis: ab y+a z   (collapse when b<0 is real),
y-axis: ab x+b z   (collapse when a<0 is real),
z-axis: a x+b y    (collapse when a/b<0 is real).
```
They have real rank one on their collapse wall and rank two for the other two axes there. In the hexagon corners all three coefficients are collinear and every normal rank is one, never zero because a,b are nonzero. Exactly two coefficient pairs are antipodal and produce an inward cancellation direction; the other pair is parallel with the same orientation and has no inward cancellation despite its rank-one real map. The V statements follow by simultaneous split complement. At an ordinary wall the third coefficient is noncollinear, hence all three positive monomials do not yet sum to zero; just outside all closed semicircles the origin is interior to their direction triangle and a real interior zero ray exists. These algebraic facts do not equate axis collapse to a physical pinch.

## A minimal two-complex-variable bypass problem

At the ordinary wall actually hit by the displayed path, a and b are opposite rays and the affected edge is the z-axis. Choose a compact subinterval of the open z edge, set its coordinate to z0 in (0,1), and consider the two transverse complex variables x,y near the inward quadrant. The opposite star V is nonzero at that edge wall: V=ab+(a+b)(1-z0), where ab is not collinear with a,b at the path threshold. It stays nonzero on a small transverse chart. This isolates a one-star problem with the actual analytic signed source factor.

Locally write b/a=-kappa+i eta for real wall-transverse eta, kappa>0, and let c=b/z0. After dividing U by a z0 and putting xi=x-kappa y, r=y, the divisor is exactly
```
(1+c r) xi + i eta r + kappa c r² = 0,
xi_*(r,eta)=-(i eta r+kappa c r²)/(1+c r).
```
Work in a small product chart with 1+c r nonzero. The inward axis face x=0 is xi=-kappa r and y=0 is r=0; keep the chosen outer truncation faces and the same continued branch of the nonvanishing factors. For fixed r>0 this reduces to the motion of one puncture in the complex xi fiber. The unresolved two-dimensional question is to transport the initial real quadrant as a relative chain in the complement of this moving graph, with its fixed face boundary data and the sign line carried by U^(-11/2), through one specified lateral eta path. Determine exactly the induced fiber bypasses, how they fit as r approaches the corner, and whether the two lateral transports differ by a nontrivial tube or relative class. A single fiber meridian changes the sign of the half power, so ordinary untwisted winding data alone cannot answer that question. Any piece cut off near r=0 must be matched with the correct contact regulator, not dropped by a pointwise prescription.

Solving this minimal bypass problem would still concern the independent-width split germ. It would not establish equality to the original Gaussian signed observable, its face or infinity boundary conditions, or its regulated finite-part prescription.

See the [exact phase-cone proof](PHASE_CONE.md), [safe prefix](SAFE_PREFIX.md), and [isolated fiber crossing and half-power phases](FIBER_HALF_MONODROMY.md). The latter computes a relative branch sign in one fiber, not an integrated jump.
