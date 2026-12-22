# Complete four-terminal two-root theorem through one-third time

Across the entire physical ratio strip 1<b≤6/5, for every 0<t≤1/3, the original corrected ordered four-terminal source has exactly two simple positive real roots and no other real root. In particular no finite real discriminant occurs by t=1/3. Combining with the [previous attainment and the verified upper fold witness](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/d6904950635a75ce40f195b038f2db35d93fe335) gives the strict global bound

    1/3 < T_* < 41/50.

This does not identify which ratio or phase attains T_*, or assert an ordinary first fold. The collided ratio b=1 is not part of the physical strip.

## Completion of the near-one ray

The [full early theorem](../ht-four-terminal-complete-quarter-time-exclusion/README.md) covers every ratio through t=1/4. The [finite-middle and high ratio certificates](../ht-four-terminal-positive-through-third-finite-middle/README.md) cover b≥26/25 through t=1/3, and [the nonpositive-phase theorem](../ht-four-terminal-complete-nonpositive-through-third/README.md) treats all ξ≤0 through one third. This closes only the remaining positive-phase near-one strip 1<b≤26/25 and 1/4≤t≤1/3. Put δ=1−1/b>0. The actual source has a positive witness at ξ=7/(4δ); in particular the witness moves with the physical parameter and is not a collision-limit value. The exact source guard uses the tilted angular mean ξ E[1−xv]<8/5, with Gamma comparison and directed positive omitted-tail bounds. Five exact q panels cover the actual source range; the arithmetic inequalities and the signed source witness are both replayed.

The angular coordinate λ=(1−x)/δ uses the physical normalized fixed-exterior density. The known density fences and signed left control are inherited. Each accepted cell recomputes the entire possible positive weighted mass P and strictly dominates it by a negative right mass R, integrated up to the true endpoint λ=0 using the regularized bracket over sqrt(λ). At ξ≥0 increasing Laplace weight in x thus retains the sign, giving G''(ξ)<0 for G=e^(-ξ)F. The actual negative origin, positive witness and separated negative right tail imply exactly two simple positive roots. The prior independent negative-ray sign excludes zero and negative roots.

Run `bash runner.sh FRESH-LOG && python3 coverage.py FRESH-LOG` to reproduce the directed certificate. The independent cold replay passed both stages in 46 seconds, with exact rational coverage of twelve density leaves and five moving-source panels. Resource guards are in the optional CPU7 wrapper. All printed decimals diagnose exact strict rational arithmetic, not sampled fits.
