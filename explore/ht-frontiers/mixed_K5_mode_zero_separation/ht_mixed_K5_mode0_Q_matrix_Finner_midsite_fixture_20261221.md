# Correct physical compact rank-eight Q trace compared with direct Finner

Canonical fixed real mixed K5 2244343341, physical mode zero
with correct pair labels F_xy F_xu G_yu. This is one actual
positive compact subintegral, not an additional disjoint
credit to an existing whole-period bound. No archive masks
or global endpoints are changed.

## Actual compact fixture and directed site moments

Choose planar Cartesian boxes
  x in [-1/2,1/2]^2;
  y in [-11/16,-1/4] × [-1/2,1/2];
  u in [1/4,11/16] × [-1/2,1/2].
They lie inside the open unit disk. The wide retained x box
sees y and u on opposite sides, avoiding a single-node test.
The genuinely physical density in Cartesian measure at site i is
  R² rho = 2^(-1-(p+q)/2) R²
           (1+x)^(-p/2)(1-x)^(-q/2)(1-y)^(-1),
with powers (3,1),(3,2),(1,4) in the same order and common
physical factor 64/pi^(3/2). Here x,y in the density expression
denote the two coordinates of a single site, not site labels.

Each macro site box is partitioned into n² equal rectangles.
For its site moment through degree four, integrate over m²
dyadic micros using the exact monomial integral multiplied
by interval positive density, intersected with a directed
midpoint Taylor estimate. For x^a y^b R^k, write g=R^(k+2)rho.
With T=1-x²-y²,
  (log g)_x = -p/(2(1+x))+q/(2(1-x))-(k+2)x/T,
  (log g)_y = 1/(1-y)-(k+2)y/T.
Their respective second derivatives are
  p/(2(1+x)^2)+q/(2(1-x)^2)-(k+2)(1/T+2x²/T²),
  1/(1-y)^2-(k+2)(1/T+2y²/T²).
These give both pure second derivatives of x^a y^b g by
the product rule; the midpoint mean error is bounded by
absolute Hessian maxima times each axis-width squared /24.
Using the product rule rather than dividing by x or y keeps
signed moments valid across zero. Dyadic micros align with
coordinate sign lines. The reported numbers use directed
binary64 arithmetic with positive relative padding and no
unchecked square root or division. Dyadic coordinate inputs
and their micro midpoints and areas are exact.

## Pair upper/lower and strong comparator

Use the analytic rank-eight certificate
ht_mixed_K5_mode0_pair_corner_Q_matrix_20261221.md with directed
physical a,c pair boxes. Ordinary xy and xu are exact shifted
V(1). Physical half yu uses the 69 positive rational-node
Stieltjes lower/upper q=7/4, k=-40..28; its exact low/high
infinite tails are retained in the upper. The logarithmic step
used positive atanh series and an outward geometric remainder;
scalar alias bound is fixed rational. For every pair cell,
build the positive bilinear corner upper and affine tangent
lower when directed nonnegative on its rectangle (otherwise
positive corner constant). Integrate their three-factor products
by the exact eight-feature triangle trace using the computed
signed site moment intervals. All signed intermediates remain
directed, never treated as positive independent variables.

The Finner comparison is not a weak product of pair suprema.
It uses positive pair-square DIRECT bilinear corner secants to
bound the pair L² norms, and takes the minimum with the
alternative upper obtained by squaring the ordinary pair upper
polynomial and integrating that square on the same site moment
data. The printed Finner-only already picks the stronger pair
certificate in every site pair. The matched rank-eight upper
chooses the minimum of this Finner product and the independent
signed trace upper in each triple; both apply on identical
support. Its improvement isolates retained joint geometry
within this fixture, not all compact branches.

## Cold replay

Compile g++ -O3 -std=c++17 -fno-fast-math
ht_mixed_K5_mode0_Q_matrix_Finner_midsite_fixture_20261221.cpp,
then run with arguments 4 16 2 and 8 16 2 (the final argument
selects the exact asymmetric rectangles above).
Cold EXIT0; outward endpoint examples:
  n4,m16 lower .00687067759494865,
  rank-eight/Finner minimum upper .01017093784678075,
  Finner-only direct-square upper .01027176965279653,
  strict improved triple cells 4096/4096, 0.281s.
  n8,m16 lower .00778617875525028,
  rank-eight/Finner minimum upper .00860769969496064,
  Finner-only direct-square upper .00863515908125383,
  strict improved triple cells 262023/262144, 11.320s.
At n4 roughly 1% upper improvement; at n8 ~.32%.
Finner using only the squared pair envelopes (weaker) gives
respectively .010271992207173706 and .0086380673803089555.
The previous zeroth-order site moment enclosures did not
beat the stronger Finner comparator at either resolution:
preserving/certifying signed moments tightly is essential.
The actual compact lower is above .007786 at n8. Neither
that lower nor the upper difference is an addend to the
existing whole-period bound; this support has no recertified
disjoint archive complement here.
