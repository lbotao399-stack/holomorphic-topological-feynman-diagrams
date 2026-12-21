# Positive two-sided rational compression of the physical mode-zero half edge

Scope: the fixed real canonical mixed K5 mode-zero integral. Keep both
ordinary projected edges F_xy and F_yu exact; replace only G_xu.
This avoids the two ordinary ideal-pair defects which generate C*/K
in simultaneous degree truncation. It is not a new whole-period
numerical enclosure or an exact period evaluation.

For fixed projected p,q put R=sqrt(1-|p|²), R'=sqrt(1-|q|²),
A=(1+p·q)/2, B=RR'/2, and S=A+B cos(theta), where theta is the
independent S^3 relative angle, density (2/pi)sin²(theta) on [0,pi].
Write X=1-S, z=sqrt(X), r=(1-z)/(1+z). The exact half edge is
G=(1/2) E(1/z). Values at X=0 are taken as nonnegative extended
limits; the integrated real graph is finite.

Define the shifted ordinary kernel V(lambda)=(1/2) E(1-lambda S)^(-1).
It is elementary. With d=1-lambda A and e=lambda B, direct
integration of the S^3 law yields
V(lambda)=1/(d+sqrt(d²-e²)).
In particular V(1)=F and V(0)=1/2. Use the sum-of-nonnegative form
d²-e²=[1-lambda(A+B)][1-lambda(A-B)].

For an integer m>=1 define
G_U=(1/m) sum_{j=0}^{m-1} V(cos²(pi j/m)),
G_L=(1/m) sum_{j=0}^{m-1} V(cos²(pi(j+1/2)/m)).
These are nonnegative sums with elementary kernels and algebraic nodes.
At the unprojected X the corresponding rational expressions before
the factor 1/2 are z^(-1)(1+r^m)/(1-r^m) and
z^(-1)(1-r^m)/(1+r^m), respectively. Indeed
[1-(1-X)cos²(theta/2)]^-1 is the Poisson Fourier series
z^-1[1+2 sum_{n>=1} r^n cos(n theta)].
Unshifted and half-shifted aliasing of this absolutely convergent
series yield precisely the stated upper and lower functions.
The positive lower and upper functions are tanh(m atanh z)/z
and coth(m atanh z)/z. At z=1 both are exactly one.

Consequently G_L<=G<=G_U. The one-dimensional angular approximation
does not assume any shared unprojected angle between the three edges.
When a projected block satisfies
1-A-B=(|p-q|²+(R-R')²)/4 >= delta²>0,
the certified pointwise relative gap is
(G_U-G_L)/G <= 4 r_delta^m/(1-r_delta^(2m)),
r_delta=(1-delta)/(1+delta).
For delta=1/4,m=16 the bound is < 113/100000 = .00113;
for delta=1/2,m=8 it is <61/100000 = .00061. These bounds
hold on arbitrary measurable separated blocks after multiplying both
exact F kernels and all positive site masses and integrating. They
cost just m shifted kernels per direction; pair symmetry halves
distinct evaluations (with endpoint multiplicities retained).
They are finite-K bounds and cannot be inferred from C*/K.

There is also a global fallback. For z>0,
z^-1[(1+r^m)/(1-r^m)-(1-r^m)/(1+r^m)]
=2/[z sinh(2m atanh z)] <= 1/(m z²).
After averaging, G_U-G_L<=F_xu/m, so the absolute integrated width is
at most 1/m times the same normalized positive all-ordinary triangle.
The latter is finite for the actual site densities: allocate density
powers a=1/5 of x and b=3/5 of y to xy, 1-b of y and c=1/2 of u
to yu, and the complementary x,u powers to xu. The three kernels are
Hilbert-Schmidt relative to the base disk Haar measure. To see this,
the lifted anchor weights in each squared kernel have individual
density exponents <5/2 and shared sums <3, using anchor site
exponents x=(3/2,1/2,1), y=(3/2,1,1), u=(1/2,2,1).
The local rim area argument: on comparable site annuli of radius s,
F²<=4/[R²+R'²+(t-t')²]²; integrate relative t first and obtain
a constant times (R²+R'²)^(-3/2). The remaining R³R'³ dR dR'
and one t interval give O(s⁶), before the site density powers.
On separated annuli, F²<=C/s⁴ and the r annuli sum
geometrically by the individual power condition. Distinct-anchor
pairs have positive distance; away from anchors kernels are base HS.
Trace Hölder bounds the absolute all-ordinary integral by the
three weighted HS norms. This proves finite global domination,
but no useful numerical value of that all-ordinary norm product
is asserted here.

The exact one-sided construction therefore resolves half-edge
angular ellipticity to any separated-block tolerance without
a signed subtraction or a high-degree polynomial. A useful
whole-period bound needs either a directed evaluation of the
all-ordinary budget where projected chord gap is small, or
joint integration of the exact sums with a validated outer rule.
