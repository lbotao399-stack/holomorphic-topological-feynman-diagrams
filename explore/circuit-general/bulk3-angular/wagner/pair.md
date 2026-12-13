# Two nonplanar double stars with an exact current reflection

The original [graph indices](../../fiveloop/enum_d3.json) 253 and 261 are the first two V8_2 cases here outside the [180 angular graphs](../more_bare.md). Both use the two unmarked centers 4 and 5. The transformed graph has eleven edges and six vertices. The original labels and orientation matter even though the two scalar integration graphs agree.

In the unit source frame of [the angular calculation](../README.md#current-and-orientation-conventions), the bare value is the sum of the five entries of each row multiplied respectively by $1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$.

| Graph | Rational | Cubic | Quintic | Cubic squared | Septic |
|---|---:|---:|---:|---:|---:|
| [253](253.json) | $-350862936678547/2607301509120000$ | $31721702887811/27159390720000$ | $39487130237/37721376000$ | $271/1212750$ | $-4933/2112$ |
| [261](261.json) | $-8261257078657/39504568320000$ | $913114093337/502951680000$ | $201822767/124185600$ | $313/2425500$ | $-102173/28160$ |

On each graph multiply the entire row by the fifth power of the determinant of the first three supported sources to recover the result in an arbitrary balanced frame. Both rows are negative in the unit frame. The [independent calculations](../../../../notes/reviews/2026-12-13-double-star.md) give rigorous sign intervals and evaluate both sums again by real Euler integrals. The scalar terms at level eight number 11,332 and 3,446 respectively. The [rational identities](README.md) reduce these to 775,882 and 57,794 convergent terms, including 323 and three final contact contributions in the endpoint reductions.

In addition to recovering each of the two first-current moments on slots 4 and 6, reflection determines a relation at every order. Let $v$ be 9 on 253 and 10 on 261. The permutation exchanging 1 with 2 and 4 with 5 preserves the signed measure, as the [orientation check](../../../../notes/reviews/2026-12-13-double-star.md#a-source-preserving-reflection) shows. It exchanges the incoming currents on slots 4 and 6, whose sum is $-p_v$ for the source $p_v$. Thus any ordered product of an odd number of entries of the current on slot 4 shifted by $p_v/2$ integrates to zero against every reflection-invariant insertion. In particular with no extra insertions the first current on either slot equals the full bare value times $-p_v/2$. No cancellation of individual unmatched tensor entries is assumed.

For reproduction from this directory the two different choices of integrated vertices are specified by the placement argument. See [the second evaluation](../../../../notes/reviews/2026-12-13-double-star.md#replay) for the review pass.

~~~sh
python -B scalar.py /tmp/two-star 253 261
python -B calculate.py /tmp/two-star/253.scalar.json --placement 1 | cmp - 253.json
python -B calculate.py /tmp/two-star/261.scalar.json | cmp - 261.json
~~~
