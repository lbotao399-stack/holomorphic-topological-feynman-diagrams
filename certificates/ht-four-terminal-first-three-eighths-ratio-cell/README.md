# Exact two-root census to three-eighths on the first near-one ratio strip

For 1<b≤200/199 and 0<t≤3/8 the actual corrected four-terminal source has exactly two simple positive real roots and no other real roots. This certificate adds only the scaled cell 0<δ=1−1/b≤1/200, 1/3≤t≤3/8, to the [previous full ratio census through one third](../ht-four-terminal-complete-third-time-exclusion/README.md). The endpoint δ=0 is used only to close rational coefficient guards, not as a physical parameter. There is no change to the global finite-event bound.

The old inequality Q≤1 is not reused above one-third time. In the exact scaled pushforward the replacement is

    1−δλ ≤ Q=(1−δλ)(1+cδλ) ≤ 1+δλ/5,  c≤6/5.

This requires sign-dependent reciprocal-square-root rounding for each signed angular numerator. The exact density worker verifies both actual height/slope guards and strict two-sided signed mass domination, using the regularized right primitive through λ=0. The separate positive source witness is the physical moving phase ξ=7/(4δ), with ξ≥350, and is verified on three exact pin panels. Together with the negative origin and separated right tail, two strict opposite-side mass dominations prove two simple positive roots and no others by the existing exact signed Laplace argument.

Replay with `bash runner.sh FRESH-LOG && python3 coverage.py FRESH-LOG`. The independent cold run passed both mathematical stages and the exact coverage audit in 25 seconds. This certificate gives the single physical near-one cell, not a continuation in the rest of the ratio strip.