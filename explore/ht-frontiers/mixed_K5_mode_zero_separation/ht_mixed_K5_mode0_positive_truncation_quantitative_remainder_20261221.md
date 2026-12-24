# Quantitative remainder for sharp global positive mode0 truncation

> **Physical edge assignment correction.** The pinned physical implementation uses the half edge on `y–u`, not `x–u`, with ordinary edges `x–y` and `x–u`. The old two-critical-pair constant below is not certified for that physical assignment. This file is preserved as provenance for its stated edge assignment; see [the correction and scope](PHYSICAL_EDGE_ASSIGNMENT_ERRATUM.md).


Companion to ht_mixed_K5_mode0_positive_truncation_sharp_global_coefficient_20261221.md
(SHA fce97b1d8452ceb0b475201092adc0f3ce689301965b4b73dd369711e6edb).
Same genuine fixed real mode0, not a deformed-tube or fixed finite upper.
With the exact coefficient C_* from that note,
[
 I-I_K=\frac{C_*}{K}
    +O\big(K^{-3/2}(1+\log K)^2\big).
]
In particular (2I_{2K}-I_K) cancels the actual leading
ideal-pair error, with signed error O(K^-3/2(log K)^2).
No numerical remainder constant is packaged and this
Richardson combination is not asserted to be a one-sided bound.

## Uniform critical third-site modulus

At a critical common anchor A let r be the greater of the
paired distances in the local tangent caps. Let L(p,q)
be the third-site interaction integral, with one ordinary
and one half edge and the actual third density. Its local
anchor exponent is 1/2, so third annular shape mass at scale
s is O(s^4). The same explicit R² cancellation as in the
leading-coefficient proof shows the entire third site within
radius Cr contributes O(r), uniformly over the paired sites.
The limiting third integral at the exact ideal endpoint
over this part is O(r) as well.

For s>=Cr on a fixed small common-anchor patch, pair Q at
the ideal is comparable to s², while moving either endpoint
within r changes Q by O(rs+r²). This follows directly from
the dot product: tangent components of the third site are
O(s), and the normal movement of the endpoint is O(r²).
The created B is O(rs). For C sufficiently large, |B/Q|
is uniformly small; the explicit full F formula and half
G= (2/pi)sqrt(2F) J0(B²F²) then have relative change O(r/s)
from their ideal values. Here J0 is continuously differentiable
and positive in that fixed small-modulus range. The exact
ideal product on a third shell is O(s^-3). Thus its mass
scales O(s) and the difference on one dyadic shell is O(r).
Sum the O(log(1/r)) shells. Third directions away from this
patch have uniformly positive separation and finite mass,
and give O(r) by the same formulas. Consequently
[
 |L(p,q)-M_A|\le C r(1+\log(1/r)).
]

For the second ordinary defect term in the physical telescoping
product, one of the attached factors is F_K instead of F.
On s<=Cr the difference is bounded by the same O(r) positive
charge. On s>=Cr,
(F-F_K\le e^{-c K s²} F) by the positive geometric
exponential defect; multiply by the ideal-scale third
mass O(s) and sum dyadically to obtain O(K^-1/2).
Other directions give exponential loss. Thus the same third
factor with F_K instead of F differs from M_A by
(O(r(1+\log(1/r))+K^{-1/2})), uniformly in the critical caps.

## Comparing critical lifted kernels with the exact model

Use the local tangent chart on S^5 with normal coordinate
sqrt(1-|z|²). Let r=max(|z|,|w|), d=|z-w|.
On each fixed small cap,
[
 |ξ(z)-ξ(w)|²=d²(1+O(r²)),\qquad
 S^K=\exp[-K d²/4+O(Kr²d²+Kd^4)]
]
in the estimated-difference sense: both exponentials are
bounded by e^-c Kd², and their difference is bounded by
(C(Kr²d²+Kd^4)e^{-c'Kd²}\le Cr² e^{-c''Kd²}).
This follows from the mean value theorem for exp and
the uniform Taylor remainder of log(1-u) on the small cap.
The prefactor inverse chord square changes by O(r²) relatively.
The Haar Jacobian is (\pi^{-3}(1+O(r²))), and after
factoring the exact ideal-anchor powers both site density
constants change by O(r) relatively (the other anchor
denominators are smooth and bounded away from zero).

At a critical pair the raw defect mass on a dyadic level of
the greater endpoint scale r is bounded by
(C r²\min(1,(K r²)^{-3/2})).
For comparable scales this is the five-dimensional radial
Gaussian chord bound from the global coefficient proof; for
separated scales sum the smaller site masses, using their
strict exponent integrability, and the Gaussian in the greater
scale. The relative model error just derived, also including
the third-site modulus, costs at most
(C[r(1+\log(1/r))+K^{-1/2}]) at this level.
For r<=K^-1/2 geometric summation gives
O(K^-3/2(1+log K)). For larger r, the raw mass is at most
(C K^{-3/2}/r), so the weighted sum gives
O(K^-3/2(1+log K)^2). The K^-1/2 term times the whole
critical mass O(1/K) is O(K^-3/2).
Replacing the tangent model cap by the full tangent space
costs O(K^-3/2): decay of the model integrand outside the
fixed cap follows by the same greater-radius dyadic estimate,
where Gaussian chord remains integrated but the two power
profiles carry total degree six. The full tangent model is
homogeneous under K^-1/2 and is exactly C_*/K.

Finally the earlier noncritical ordinary defects and full
half-edge defect are O(K^-3/2(1+log K)^2) by the already
proved dyadic rates. This proves the global quantitative
remainder. No unknown sign of a second coefficient is
assumed. The method suggests an acceleration but without a
new finite K certified error constant cannot alter the accepted
fixed numerical bracket.
