# Local lateral limit for the stipulated vertical slit

Fix one detuning sign, the exact local branches and test from the explicit vertical gluing construction, and a smooth Cartesian cutoff equal to one near the joint. Work with the local continued pairing at each nonzero u, not with an ordinary unregulated real-cube integral. Let tau=|u| and G(tau)=tau² times this pairing.

Choose one smooth nonnegative radial shell function phi supported in a compact subset of (0,infinity), normalized by integral phi(s) ds/s=1. Use continuous shells so that the partition carries no dyadic scale phase. Let S(r,eta) be the normalized pairing on that fixed unit shell at physical scale r and eta=u/r, including the fixed original cutoff at that scale. The contribution to G of scale R in the Y=X/tau coordinates is
```
R^(-2) S(tau R, sign(u)/R) dR/R.
```
For fixed M sufficiently large, the shells R>=M and the remaining compact smooth cutoff in Y partition G. The compact part extends with two derivatives to tau=0 using the uniformly separated exact normal charts and inward face clearance. Call its second derivative at zero D_M. This is a compact model derivative, independent of modifications to the original cutoff away from the joint point.

The annular part has second derivative
```
integral_{M}^infty S_rr(tau R, sign(u)/R) dR/R.
```
The existing exact graph estimates give S_rr(0,0)=0 and |S_rr(r,eta)|<=C(r+|eta|) near the parameter origin; the latter includes the transported slit crossing the U corner. Away from that parameter origin on the compact supported r interval, use the same fixed exact-normal chart continuation and continuity in eta. These estimates justify the twice differentiated integral at each tau>0.

Split it at R=tau^(-1/2). For R below that point, the term proportional to tau R has total O(sqrt(tau)) and the 1/R bound is integrable in dR/R. Compact convergence in R therefore gives the limit integral of S_rr(0,sign(u)/R) from M to infinity. Above the split put r=tau R. The term proportional to tau/r has total O(sqrt(tau)) on the small-r part and the r bound is integrable in dr/r. Compact convergence for r>0 gives the limit integral of S_rr(r,0) dr/r. It follows that
```
lim G''(tau) =
  D_M + integral_M^infty S_rr(0, sign(u)/R) dR/R
      + integral_0^infty S_rr(r,0) dr/r.
```
Using the already verified G(0)=G'(0)=0 for this exact vertical family shows that the original local pairing has a finite one-sided limit, equal to one half of the displayed expression. No asymptotic guess about the physical Gaussian is used. The compact model term and the first integral together form a local contact coefficient; changing the division at M shifts contributions between them and leaves their sum unchanged. The expression neither evaluates this coefficient nor shows that the two detuning signs give the same coefficient.

## Canonical zero-detuning term and regulator qualification

For the same shell convention, half the last integral is the canonical iterated radial finite part of integral r^(-3) S(r,0) dr, after performing angular continuation first. In fact integration by parts twice from radius delta gives
```
integral_delta^infty S_rr(r,0) dr/r
= 2 integral_delta^infty S(r,0) dr/r³
  - S_r(delta,0)/delta - S(delta,0)/delta².
```
The final two terms subtract the power divergences, and their constant term is zero because the radial quadratic angular coefficient vanishes. Changes in the original cutoff away from the joint alter only this smooth outer term by the corresponding ordinary continued contribution; the local contact term is unaffected.

This iterated radial finite part must not automatically be identified with the symmetric diagonal constant term. After angular continuation let S_2(lambda) be the r² coefficient in the symmetric |UV|^lambda shell density with r^(2lambda) factored out. Its value at zero is zero for the vertical constant test, but its derivative need not be zero. The diagonal continuation adds S_2'(0)/2 from the radial factor 1/(2lambda). Thus the displayed local lateral formula separates a canonical iterated zero-detuning finite part, a model contact coefficient, and the possible diagonal-regulator correction. It makes no identification with a physical contour, an arbitrary slit interpolation, or the horizontal principal prescription.
