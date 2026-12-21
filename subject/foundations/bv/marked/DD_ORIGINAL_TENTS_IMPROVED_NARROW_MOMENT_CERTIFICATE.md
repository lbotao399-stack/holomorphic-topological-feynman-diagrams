# Angular inverse-square identities extend both original narrow physical sign intervals

For the same fully uncut original DD named profiles, the exact sufficient narrow-width intervals improve substantially:
  E−2J>0 for every 0<L/A≤3/500;
  E+2J>0 for every 0<L/A≤3/4000.
The separate broad intervals remain L/A≥1/2 and L/A≥7/20, respectively. The current results do not fill these gaps.

## Exact positive angular identities

Let u be the absolute standardized endpoint ratio, w=d u the physical ratio, and q the magnitude of the standardized covariance. Fold the two physical signs before bounding. With D(u)=(1+u²)²−4q²u² and B_q,T_q the standardized folded bare and x²-weighted Wick densities, respectively (T already divided by l Var x), their elementary formulas are
  B_q(u)=4q sqrt(1−q²) u/[π D(u)],
  T_q(u)=16q(1−q²)^(3/2)u³(1+u²)/[π D(u)²].
For 0≤q<1 one has exactly
    ∫₀∞ B_q(u)/u du = q,
    ∫₀∞ T_q(u)/u du = q.
Indeed ∫du/D=π/[4√(1−q²)] follows by pairing u and 1/u in the integral and substituting v=u−1/u. Its derivative in q is 8q∫u²/D². Since the u² and u⁴ integrals against D^−2 coincide by inversion, the Wick identity follows. At q=0 both are zero. For direct physical w≤1 use the established pointwise ear cap |W|≤w, with no collapsed sign removed before integration. Thus the conditional inverse-square moments there have bare bound q/d=|1−2y|≤1 and Wick bound (l Var x) q/d≤1. In the physical reciprocal wedge w≥1, use magnitudes |W|≤2 and w^−2≤1. This gives ≤2 for either remaining conditional inverse-square moment since the standardized bare Gaussian mass is one and the standardized x² Gaussian moment is one (before folding). Accordingly each adverse type, either bare or Wick according to covariance, incurs cost at most 3. Only one is needed at each shape to bound the **positive** part of a named mixed contribution, with the opposite covariance choices for E−2J versus E+2J.

## Active bound and native mass

For active, pair h with 1/h before angular bounding, using weight (5/12)(1−h²)/(1+h)^4 dh on 0<h<1 and nonnegative bare folded response. Here standardized ratio equals the physical ratio, and q=(1−h)/(1+h) gives paired weight (5/24)q dq. Direct cost is bounded by q. For reciprocal cost use 2∫₁∞ B_q= (2/π)arcsin q, since B has equal reciprocal mass and its full folded integral is the Gaussian sign correlation (2/π)arcsin q. Hence active inverse-square moment is at most (5/24)∫₀¹q[q+(2/π)arcsin q]dq=35/288.

An exact directed 128×256 rectangle replay of the original positive native K mass using the 16-step conditional phase bound gives ∫K<1/20. For completeness, K majorant per shape cell uses ordinary positive corners in y(1−y)²√R/[D(1+s)], taking the minimum D across four corners (D is bilinear in l,y), and also uses the independent bound K≤(5/6)(1−y). The replay prints upper rational 97525629842735/1966080000000000. Thus the inverse-square moment of the positive part of either **named** signed pushforward is bounded by M=35/288+2·3/20. This is a folded pushforward statement, not a false unfurled absolute inverse-square bound near vanishing x.

## Actual taper error and sign

As in DD_ORIGINAL_TENTS_EXPLICIT_NARROW_INTERVALS.md, write v=L/A and p(s)=(1−2s)(1−s) on [0,1/2], zero beyond; 0≤1−p(s)≤3s. Use the exact positive part only, since a negative contribution becomes less adverse upon attenuation. With μ the named signed ratio measure, Fubini bounds the one-sided normalized loss
  (√π/4)m_±(−1/2)−K_±(L)/v ≤ (3/4) v ∫w^−2 dμ_+(w) ≤ (3/4) M v.
The separately certified leading constants exceed .0020655 for E−2J and .0002465 for E+2J. Exact rational comparisons yield positive slack at the displayed widths and hence for every smaller width. No extrapolation from the leading sign has been made.


[Directed moment and physical sign replay](DD_ORIGINAL_TENTS_IMPROVED_NARROW_MOMENT_CERTIFICATE_REPLAY.js).
