# Four-terminal global thin extension through t=9/25

Exact assembly with independent cold replay. New
common time band is the closed [7/20,9/25]. It joins the prior full
physical-strip result through 7/20 at
4e09bbac6c33e187d7a42880fb8d552ccbc76d54
(certificates/ht-four-terminal-global-to-seven-twentieths/README.md).
The coincident boundary b=1
remains excluded.

## Same-box finite and scaled covers

- Finite b in [26/25,6/5]: the exact twelve ordered closed leaves
  in density_cover.py and source_cover.py agree. All pins, slopes,
  heights, right primitive and both masses pass. True directed xL
  is used even when Q_density>1 below b=9/8. Low/mid angular chart
  [4/5,1] and high chart [3/5,1] are distinct. Actual F(18)>0 on
  the first ten cells through b=23/20 and F(12)>0 on the last two;
  both witnesses certify the closed seam. Both beta=.52 omission
  and floor budgets apply since finite source Q<=459/884.
  Original first phase18 pre-sign non-pass is archived verbatim. It
  stopped only on the obsolete beta=.51 input assertion and provides
  no phase sign evidence. The corrected one-line beta=.52 assertion
  is backed by the independently verified exact error guard; only
  the corrected PASS receipt is used here.
- Scaled delta=1-1/b: old first and adjacent closed cells certify
  0<delta<=7/400 through 3/8 (prior exact first pin
  2075294839792485fe5f370dca5af6f19e484313 and archived adjacent
  coverage). New density receipts cover [7/400,1/40] and [1/40,1/26]
  with exact directed upper Q_density from square completion under
  per-leaf c maxima 7137/6463,711/649. The single unified actual
  moving source panel z∈[25/26,393/400],
  Q_source∈[119/234,7137/13600] covers both fresh leaves with exact
  positive margin >4 and xi=7/(4delta). It is not using the finite
  fixed-source beta budget. The delta seams are closed and the final
  delta=1/26 is exactly finite b=26/25.

## Exact root count and strict first-event consequence

The inherited exact two-turn/signed Laplace proof at
e326245e52f32d3572334ba478e526bc3104806e and its scaled precedent
2075294839792485fe5f370dca5af6f19e484313 gives G''<0 on both phase
half-rays, G=e^(-xi)F, after the two opposite negative mass
comparisons under the same positive-pressure support localization.
Negative F(0) is pinned at 1dccdb035e4f880cab302945e2853e5a2245a747
and eventual separated negative right tail at
d6904950635a75ce40f195b038f2db35d93fe335. A finite positive witness
then forces two positive crossings. Global strict concavity makes
them simple and rules out every other real root.

The new upper time seam 9/25 is included in the exclusion. The
earliest finite real discriminant T_* is attained by the compact
problem at d6904950635a75ce40f195b038f2db35d93fe335 (time cap 41/50).
Since the exact union excludes the attained event at or before 9/25,
it gives strict T_*>9/25, not merely a weak bound. The existing
independent actual upper fold T_*<.8153 remains unchanged,
2b123aae3b8222da25f0b8df1320835f7e4f2446. This does not determine the
first event location, multiplicity or nonreal phase behavior.

Receipt-only audits in this directory: density_cover.py, source_cover.py,
audit_scaled.py, prior_scaled_adjacent_coverage.py prior_scaled_adjacent.log.
Independent cold replay of all nine fresh density and source stages exited zero and exactly reproduced the numeric receipts (ignoring wrapper EXIT lines). The source checkers take the SHA-pinned phase12, phase18, or scaled raw JSON artifacts from the earlier certificates; the omission guards take the SHA-pinned U polynomial. No fitted parameters or interpolated leaf signs are used.
