# A narrower exact physical upper-fold witness at b=6/5

At the actual fixed ratio b=6/5 there is an ordinary transverse negative-phase fold in the open physical rectangle

    163/200 < t < 8153/10000,
    -143/20 < ξ < -69/10.

Together with the [full physical third-time exclusion](../ht-four-terminal-complete-third-time-exclusion/README.md), this gives the current strict **global earliest finite real discriminant bound**

    1/3 < T_* < 8153/10000.

This improves the earlier upper 41/50. The reported fold is an upper witness, not an identification of the global first event. Its identity with a previously named connected component is not needed, and the asymptotic finite-part coefficient zero is a distinct event.

## Exact local stationary-minimum argument

The six new exact directed checks use the original corrected source at b=6/5 with positive arithmetic normalization fixed throughout. On the closed rectangle the left phase derivative is negative, the right phase derivative positive, the phase curvature strictly positive, and the physical pin derivative F_k strictly positive. Since k=t/(1+t) increases strictly, these give an analytic unique stationary phase in the open phase interval for every time in the rail, with strictly increasing minimum height. An earlier test at phase −7 is strictly negative so the earlier minimum is negative. At the upper time the entire closed phase section is positive, so the minimum there is positive. The intermediate stationary zero therefore exists, is unique on this rail, and is an ordinary transverse double root in phase. The negative phase interval excludes the phase-origin event, and the finite rectangle excludes asymptotic escape.

The exact binomial and exponential tail budgets plus roundoff are bounded independently for F, its first two phase derivatives, and F_k. The fresh full worker deducted the corresponding certified errors (<2.417×10^−18 on all four fields) before every strict rational Bernstein check. Every condition, not just a numerical sample, passes. See the included receipt and exact worker.

Replay with `bash runner.sh FRESH-LOG` (or run the same `verify.py` worker directly without the optional CPU affinity). The independent cold replay passed all six exact predicates and terminal exit in 18 seconds. No data or approximation from a scout is a proof premise.