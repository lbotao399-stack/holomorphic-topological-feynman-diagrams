# Closed elementary coefficient of global mode0 positive truncation

> **Physical edge assignment correction.** The pinned physical implementation uses the half edge on `y–u`, not `x–u`, with ordinary edges `x–y` and `x–u`. The old two-critical-pair constant below is not certified for that physical assignment. This file is preserved as provenance for its stated edge assignment; see [the correction and scope](PHYSICAL_EDGE_ASSIGNMENT_ERRATUM.md).


Same actual fixed mixed K5 2244343341 and sharp global positive degree
error proved in ht_mixed_K5_mode0_positive_truncation_sharp_global_coefficient_20261221.md,
with quantitative remainder proved separately. This evaluates its one
remaining Beta sum, not the fixed period itself.

Let ell=log(1+sqrt(2)). Then
[
 S=\sum_{n\ge0}\frac{B(2n+1,1/2)}{(2n+1)(2n+3)}
 =-\frac38+\frac{\sqrt2}{8}\ell+\frac{5\pi^2}{64}
      +\frac5{16}\ell^2 .
]
The actual physical leading error coefficient is
(C_*=(2\sqrt\pi/3)(1+S)).

Use (B(2n+1,1/2)=2\int_0^1(1-u²)^{2n}du). The elementary
generating function for the rational denominator is
[
 \sum_{n\ge0}\frac{x^{2n}}{(2n+1)(2n+3)}
 =\tfrac12[x^{-2}+(x^{-1}-x^{-3})\operatorname{atanh}x].
]
Tonelli applies to the initial series. Put (L(u)=\operatorname{atanh}(1-u²)).
Substitution of the generating function gives S as the integral of
[
 (1-u²)^{-2}+[(1-u²)^{-1}-(1-u²)^{-3}]L(u)
]
from zero to one. The two terms cannot each be integrated to one
separately. On [0,b], b<1, integrate the second term by parts
using (r(u)=-u/[4(1-u²)^2]-3u/[8(1-u²)]) and
((1-u²)^{-1}-(1-u²)^{-3}=r'(u)+5/[8(1-u²)]).
The lower boundary rL is zero. Since (L'=-2/[u(2-u²)]),
the remaining rational term T=(1-u²)^-2-rL' has decomposition
[
 T=\frac18[(u+1)^{-2}+(u-1)^{-2}]
    +\frac{\sqrt2}{16}[(u+\sqrt2)^{-1}-(u-\sqrt2)^{-1}].
]
The divergent rational primitive cancels the boundary at b:
(r(b)L(b)=1/[8(b-1)]-5/16+o(1)).
The finite remainder of the rational integral plus boundary
is (-3/8+\sqrt2\ell/8).

For the last part set x=(1-u)/(1+u) and a=(1+sqrt(2))²:
[
 \int_{0}^{1}\frac{L(u)}{1-u²}du
 =\frac14\int_0^1
       \frac{\log(1+ax)+\log(1+x/a)-2\log(1-x)}{x}\,dx .
]
For real t, the logarithmic pair integral with a=e^t has
derivative (log(1+e^t)-\log(1+e^{-t})=t), and at t=0
equals pi²/6 by the alternating reciprocal-square sum.
The remaining log(1-x) integral contributes pi²/3.
Thus this last part is pi²/8+ell²/2. Multiplying by 5/8
and adding the rational remainder proves the formula.
No analytic continuation convention is needed.

Directed replay:
  python3 ht_mixed_K5_mode0_positive_truncation_closed_coefficient_replay_20261221.py
Exact fractions, integer-sqrt endpoints, positive 32-term
atanh series with geometric remainder at sqrt(2)-1. Uses
independently bounded rational pi. No floating-point evaluation.
