# Collision-uniform half-resolvent error and selective rule

Companion to ht_mixed_K5_mode0_directed_rational_half_resolvent_20261221.md
(SHA 072ade2ef2c53e7665f85d943e11a5f563f322f57677483f66ca36e3721fc2f0).
Use the exact shifted ordinary kernels in that note. In all formulas
here G and G_U-G_L refer only to the projected half edge, and both
other physical mode-zero edges are unchanged.

Set B=R_x R_u/2 and δ²=1-A-B. With t=sin(theta/2) the independent
S^3 angular probability density is (16/pi)t² sqrt(1-t²) on [0,1].
The exact unprojected squared half chord is X=δ²+2Bt². In particular
the physical chart has 0<=X<=1. For m>=1 the relative directed width is
the expectation of h_m(X)=2/sinh(2m atanh(sqrt(X))) under the angular
probability tilted by X^(-1/2), because the exact resolvent introduces
that tilt. Interpret h_m(1)=0.

For fixed B>0 this width is nonincreasing in δ². Indeed, for 0<=d<e,
the ratio of the tilt at δ²=e to the tilt at δ²=d is proportional to
sqrt[(d+2Bt²)/(e+2Bt²)], nondecreasing in t. Reweighting by a
nondecreasing function decreases the expectation of a nonincreasing
function (expand the covariance by two independent copies).
The integrand h_m(d+2Bt²) is nonincreasing in t, and it only decreases
pointwise when d is increased to e. Unbounded endpoint versions
follow by monotone convergence of clipped h_m and then the integrable
bounds below.

At δ²=0 one has the exact G=8/[3pi sqrt(2B)]. Also, since
atanh(sqrt(X))>=sqrt(X), the absolute gap obeys
[
G_U-G_Lle rac{16}{pisqrt{2B}}
  int_0^inftyrac{t}{sinh(2msqrt{2B}t)},dt
=rac{pi}{m^2(2B)^{3/2}}.
]
The identity int_0^infty s/sinh(s) ds=pi²/4 follows by summing the
positive geometric series of exponentials over odd integers. Therefore
[
 rac{G_U-G_L}{G}le rac{3pi^2}{16 Bm^2}
 =rac{3pi^2}{8R_xR_um^2}.
]
The coefficient is sharp for a fixed nonzero B at a genuine projected
coincidence: under t=v/(2m sqrt(2B)) the integrand after multiplying
by m² is bounded by the same integrable v/sinh(v) and tends pointwise
to it, since atanh(w)/w→1 and the smooth angular weight tends to one.
The bound is for finite m; asymptotic sharpness is not needed for
directed evaluation.

On any positive integration block having R_xR_u>=p>0 and δ>=d>=0,
apply the minimum of this bound with 4r^m/(1-r^(2m)),
r=(1-d)/(1+d), treating the latter as infinite when d=0. This remains
a relative bound after integration against the unchanged physical
nonnegative factors. It remains valid for a disjoint collection of
blocks with different m, charging the sum of each relative width
times a directed physical upper on that block. For instance p>=1/4
permits m=39 for <1% or m=122 for <0.1%, even if the block contains the
diagonal. These statements check rationally with pi<22/7:
3(22/7)^2/(8(1/4)39²)<1/100 and the same with 122 is <1/1000.

This angular rule does not bound the outer cubature error and
does not deliver a new whole-period enclosure. If both d and p
are tiny, use existing physical rim charge, or the all-ordinary
fallback from the parent note, rather than assuming a uniform
small-cost degree applies all the way to the ideal anchors.
