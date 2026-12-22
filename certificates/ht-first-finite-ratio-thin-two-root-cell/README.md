# First finite-ratio thin-time two-root cell

Exact cell: 26/25 <= b <= 209/200 and 1/3 <= t <= 1/3+1/3000.
The corrected physical source has two simple positive real roots and no
other real roots, via the inherited theorem described below. No other
finite ratios or new global earliest-discriminant lower bound are claimed.

## Exact density and source

Finite chart L=1+c(1-x), c=(b+1)t/(b-t). Here c<=1 since t<=13/38
and hence Q=xL<=1. The old sign-dependent square-root rounding remains
valid. The exact density proves both two-turn pins, signed slopes and
negative heights at x=.933,.991, and strict opposite-side mass dominations
with one common central positive mass bound. That upper bound lies in
(39385,39386)/10^10. The left and right margins exceed 11267840/10^10
and 80974/10^10; the right primitive sign and the regularization through
the true right endpoint x=1 are separately checked.

For F(18), z in [200/209,25/26], k in [1/4,1001/4001] ensure Q<1/2
and preserve the exact source omission/floor budget 50*Err<1e-6.
Cached common-denominator integer shifted moments reconstruct the same
positive coefficient floors as the original exact source expansion.
Three exact Fraction checks compare representative shifted moments.
The fixed phase polynomial has bidegree (125,125) and 8373 nonzero
integer coefficients with a positive combined scale.
The SHA-pinned sign checker contracts a k Taylor polynomial of degree
three around k=1/4 into exact one-axis Bernstein bounds in z.
The absolute-coefficient fourth-order remainder is <192/10^6.
The retained lower value after subtracting that remainder exceeds
1453274, hence beats the preserved exact threshold 1e-6 and proves
the actual physical F(18)>0. The physical sign is unchanged by the
positive normalization used to compile the polynomial.

## Inherited phase proof

Commit 1dccdb035e4f880cab302945e2853e5a2245a747 gives negative F(0)
well past the current time cell. Commit
d6904950635a75ce40f195b038f2db35d93fe335 gives the separated negative
right tail on this physical parameter box. The two-turn/Laplace proof
pinned by e326245e52f32d3572334ba478e526bc3104806e uses exactly the
reconstructed pins, slopes and heights of the signed angular chart:
only the central band can have positive weight; two distinct negative
mass dominations imply global strict concavity of G=exp(-xi)F.
The negative origin, positive witness and negative far-right tail give
two positive crossings. The sign of the secant to the interior
positive witness makes each crossing simple; strict concavity excludes
a third real root. No separate direct origin derivative is needed.

## Replay

Run python -u density.py, python -u build_phase.py
NEW.json (new file only), and python -u phase_taylor.py NEW.json.
Python, SymPy and NumPy are used in the first two stages; the third
uses only the standard library. The checker requires the exact pinned
JSON SHA, which a fresh builder should reproduce. Keep stages separate
and resource bounded. The builder reproducibly generates the complete uncompressed integer polynomial; its pinned SHA-256 is `641b1a32b77f2b9779ba59f94c914f49e13aa329f712cfdc89d74818aa2e46e9`. The generated artifact need not be stored in Git. Independent exact density, builder byte comparison, and one-axis sign replays passed. Receipt-only audits:
python density_receipt.py density.log; python sign_receipt.py phase_sign.log.
