# Exactly two positive simple roots on the next finite fixed-q strip

For q=162/215, t=q/(1+z−q), z=1/b∈[171/200,183/200] (that is, [.855,.915]), the corrected physical source has exactly two positive simple real phase roots, and no other real roots. This joins the completed origin transition atlas at z=.855. The proof is direct on the finite strip, and neither invokes nor extends the asymptotic small-ratio chart.

Use the positive source factor S=(1+z)^5, G=exp(−ξ)F_s, H_n=∂_s^n[S G(−s)]|_0 and R_n=∂_ξ^n[S exp(ξ)G″(ξ)]|_0. The actual normalized curvature density for these rows is μ=Sκ(1−u)^2rho(u)du/π. The exact physical fixed-q quartic makes C<0 throughout. The physical right corner of rho is negative, and its left endpoint sign is C, hence these are both negative. On the four closed pin cells
- [.855,.865], marker u=.87;
- [.865,.88], marker u=.89;
- [.88,.90], marker u=.912;
- [.90,.915], marker u=.93,
the exact same two-master elliptic expression gives strictly positive rho at the marker. The previously established exact bound of two zeros of rho′ therefore forces the genuine sign order −,+,−, with one strict sign boundary on each side of the certified marker. The normalized total variation is <548; use 10000.

The exact physical moment replay certifies H_n<0 for every 0≤n≤150, R_n<0 for each 0≤n≤340, and the strict dominance anchors
`H_150<−10000(.13)^148,quad R_340<−10000(.93)^340.`
For H_150, discard all negative support in the terminal interval beyond the positive marker; its weight is bounded by the first right-hand side in absolute value. The early negative interval still dominates all positive support, and further factors (1−u) preserve dominance. For R_340 discard all early negative support before the marker; the last negative interval still dominates all positive support, and further u powers preserve dominance. Thus all H_n are strictly negative and all R_n strictly negative, not merely the finite rows.

The reflected source has no real zeros for s≥0. The positive ray is strictly concave in the G gauge, starts negative, is strictly positive at ξ=6 (independent exact source witness with Taylor tail), and is eventually negative by physical properness. It has exactly two simple roots. The moment proof uses exact rational K/E reduction and a rigorous positive-series tail; no floating-point decision is used.

Both scripts are standalone, author exact EXIT0.
