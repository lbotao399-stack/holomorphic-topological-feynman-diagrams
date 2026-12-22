# Finite ratio strip through t=7/20: exact assembly

Scope: all 26/25<=b<=6/5 and 17/50<=t<=7/20. Exact density and
actual positive-source witnesses use twelve identical closed ratio
leaves with no gaps. This proves two simple positive real phase roots
and no others on the finite strip using the inherited phase proof;
there is no scaled (b<26/25) extension or global earliest-event bound
through 7/20 from this package.

All finite density leaves directly certify both two-turn pins, both
signed slopes and negative height fences, primitive right sign, and
positive central pressure strictly dominated by two opposite negative
masses. On b<14/13 the density square-root factor need not be <=1,
and is not clipped: the certified actual L endpoint bounds are used.
The high chart stays at b>=11/10 where c<=1 is valid; the high angular
Bernstein chart [3/5,1] is distinct from low/middle [4/5,1].

Actual source phase 18 is positive on the first ten leaves through
23/20, actual phase 12 on the last two. At 23/20 both independently
positive source witnesses apply. Integer phase polynomials have
immutable SHA values 641b1a32b77f2b9779ba59f94c914f49e13aa329f712cfdc89d74818aa2e46e9
for phase18 and 0e66b3055e0f2e60e2f1fdcfcaf14edf43bce43ad24b4505395189693f7e55ce
for phase12. Their beta=.51 angular/exponential error budget was
rechecked exactly with the original immutable U coefficient norm:
Q_source<=119/234<.51 and 50 Err<1e-6. The sign proofs recompute
the rigorous fourth-order remainder and the directed one-axis lower
bounds at k<=7/27. The earlier phase18 run stopped on a bookkeeping
coverage assertion before any sign; its original failure is
preserved, and only the separately manifest-verified corrected
receipt is used here. The corrected change was the set comparison
to exactly the nine phase18 leaves, with final endpoint 23/20.

The lower time seam is closed and joins the existing independently
verified global result through 17/50. The inherited negative-origin
sign (1dccdb035e4f880cab302945e2853e5a2245a747) and separated negative
right-tail sign (d6904950635a75ce40f195b038f2db35d93fe335) hold on
this entire new finite box. The two-turn signed Laplace argument of
e326245e52f32d3572334ba478e526bc3104806e gives strict concavity of
G=e^(-xi)F using both measured opposite masses. Strict negative
origin, positive finite witness, and negative right tail then imply
exactly two simple positive crossings and no others. No direct
origin derivative guard is necessary.

Audit without running any new phase proof: from this directory
python density_cover.py and python source_cover.py first18.log
remaining18.log high12.log. Both audit the exact closed common
ratio partition; density_cover checks the printed time seam and
all guard signs. The seven independent full sign replays exited zero and gave byte-identical receipts.
