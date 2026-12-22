# Terminal finite minimum continued to t=.80, still strictly separated from left infinity
The cold angular continuation, nine seam contractions, and centered elliptic tail guard all passed. Connects uniquely to verified t=.60 terminal endpoint, hence is the same finite strict minimum from the low-band terminal arc. New interval t∈[.60,.80] has no local finite-fold degeneracy: H_z<0,J=H_zHξξ−HξzHξ<0 on all 8 boxes, so Hξξ>0 at fold. At t=.80 exact enclosing endpoints ξ∈(−6.8750786542,−6.8750786541), z∈(.8266907382,.8266907383). C<−1/1000 on every actual continuation box, hence the finite fold does not coincide with a negative-tail coefficient zero. No matching to the late joint-corner Watson fold or full-axis real-root count is claimed.

## Analysis and rigorous seams
Same two-face implicit graph argument from .60 packet: H decreases strictly in z with opposite ratio faces, then Hξ increases along its H=0 graph since J/H_z>0. The compensated R=Hξ−λH, with λ fixed independently per slab, has strict phase-side signs; hence unique connected analytic oriented finite minimum. At t≥.725 right phase boxes intentionally asymmetric: a failed exploratory symmetric R face is not a physical obstruction. Independent fixed-k contraction cubes radius 2^−40 at all nine temperature endpoints lie in both adjacent boxes, and t=.60 cube also within old terminal chart, ensuring exact branch match. Shifted exact moment arithmetic uses base q0 as high as .793, angular tail ratio below .9 with cutoff 255, and explicit enlarged kernel denominator majorants; coefficients memoized, no reduced precision compromise.

## Uniform tail separation
The signed original angular tail A=−(1−k)^2(1+z) W C/π is >1/2000 throughout the new box union (k≤4/9, z≥.7593958, W≥π, and C<−.001). Far right negative from actual U3(1)<0 on this finite t/z rectangle. This yields an additional real root to the right of the finite minimum, but without the earlier global D′ monotonicity does not suffice for a complete real count. C proof here uses exact elliptic series and centered derivatives, including m_q=(1−2m+q m²)/(2q(1−q)), to avoid large interval cancellation. No reliance on exterior tail line monotonic extension at these ratios.

## Four exact angular groups
Takes pinned scaled_u.json and integer group 0..3. All EXIT0. Global −J floor lower numerator over 2^96 is 585401600248411285759, strictly positive. Largest guard subdivision depth 8, the certified face corrections are in exact script. Initial unmemoized group executions were stopped to improve speed before reporting any result.
See [`terminal_minimum_060_080_slabs.py`](terminal_minimum_060_080_slabs.py).

## Exact seam replay
Takes pinned scaled_u.json. All 9 contractions EXIT0, max contraction norm ceiling×10^9 243194005, max residual ceiling×10^18 900. Last phase×10^10 [−68750786542,−68750786541], ratio×10^10 [8266907382,8266907383].
See [`terminal_minimum_060_080_seams.py`](terminal_minimum_060_080_seams.py).

## Centered exact tail-C margins
No external input. PASS C<−1/1000 for all eight boxes. Worst directed upper scales as −1073225×10^−9. Counts of accepted boxes 1,1,1,1,2,2,4,10 respectively. A stronger trial C<−.003 did not certify full highest box and is not claimed.
See [`terminal_minimum_060_080_tail_guard.py`](terminal_minimum_060_080_tail_guard.py).

Use the same angular polynomial as in [the previous continuation certificate](TERMINAL_MINIMUM_THROUGH_T_0_60.md). Replay `python terminal_minimum_060_080_slabs.py scaled_u.json GROUP` for GROUP 0–3, `python terminal_minimum_060_080_seams.py scaled_u.json`, and `python terminal_minimum_060_080_tail_guard.py`.
