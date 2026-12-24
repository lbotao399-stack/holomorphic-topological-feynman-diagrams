# Complete quarter-time exclusion for the ordered four-terminal graph

For every physical ratio 1<b≤6/5 and 0<t≤1/4, the corrected actual ordered, separated four-terminal phase function has exactly two finite real zeros. Both are strictly positive and simple. Combining this with the separately [proved attainment and actual upper fold witness](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/d6904950635a75ce40f195b038f2db35d93fe335) gives

    1/4 < T_* < 41/50.

Here T_* is the first finite real discriminant in this physical family. The upper witness is at b=6/5. This enclosure neither identifies the earliest branch or ratio nor asserts the first event is an ordinary fold.

## Directed cover

The old [full early cover](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/7bea8840c6e5052248539fa71f80052f6f9a713e) handles 0<t≤2/25 for every ratio. For 2/25≤t≤1/4 the ordered ratio cover is:

| Ratio b | Certificate |
| --- | --- |
| (1,100/99] | [previously verified shoulder](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/2903967086bb7aaede4ce701ff9cb180f8ec01ae) |
| [100/99,40/39] | [B: 12 exact rational leaves](B/cold_replay.log) |
| [40/39,26/25] | [C: six exact rational leaves](C/coverage.log) |
| [26/25,43/40] | [D: ten exact rational leaves](D/coverage.log) |
| [43/40,11/10] | [previously verified interior](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/629a43d0aa649485484130c8273773f336aa2a57) |
| [11/10,59/50] | [F: four exact rational leaves](F/coverage.log) |
| [59/50,6/5] | [previously verified shoulder](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/2903967086bb7aaede4ce701ff9cb180f8ec01ae) |

Each tile uses the exact signed angular pushforward and its two-turn density theorem from the early proof. A positive physical finite-phase witness is first verified on each parameter tile. The negative actual origin is controlled by the [prior first origin-crossing theorem](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/1dccdb035e4f880cab302945e2853e5a2245a747); the separated right tail remains negative. The two weighted negative mass bounds strictly dominate all possibly positive angular weight in the respective one-sided pieces, controlling the transformed curvature on the two half-rays. This mechanism gives the strict-simplicity and no-other-real-root assertion of the inherited root lemma. The witnesses in adjacent tiles need not have the same phase value: the seam is verified in each exact closed rectangle and the assertion is a root count, not a globally fixed witness. C and B use delta=1−1/b coordinates on the scaled shoulder. D and F use b directly and use the regularized right mass all the way to its endpoint; D uses fixed source phase 18 and precision (10^{164}), F phase 12 and precision (10^{160}).

## Replay

From B: `python3 -u source.py && python3 -u density.py`. The twelve fixed rational leaves form the exact 3×4 product recorded in the log (deltas 1/100,3/200,1/50,1/40 and times 2/25,49/400,33/200,83/400,1/4).

From C, D and F: `bash runner.sh FRESH-LOG && python3 coverage.py FRESH-LOG` separately (fresh path each time). The resource wrapper pins CPU 7 on a compatible Linux host. On another host the two Python workers run serially without that affinity; use the command sequence, stage markers and final exit markers in runner.sh for the coverage checker. C's historical file names end in “unlaunched”, but the shipped replay has been run independently to EXIT 0. Fresh exact mathematical replays in all four included directories succeeded, with independently checked seams. Printed decimals only diagnose exact rational or signed Bernstein predicates. See the pinned earlier certificates for the root lemma and the interval portions not duplicated here.
