# Exact q=4 pure one-fixed-edge scalar sum

This is the positive multinomial sum of seven position-space stars with each leaf's three positive powers summing to five and a single fixed unit edge. In dimension \(d=2q=8\), the normalization from [the exact radial identity](period_one_fixed_edge_single_valued.md) is \(-7/720\) times \(A_6[Y]\).

The [standalone exact code](period_q4_one_fixed_edge_pure_Holder.py) generates 204 convergent weight-fourteen MZV words by the two unit-disk Fourier reductions and shuffle and stuffle identities. Use `--emit` to print each word and its graph-sum coefficient. The exact rational Hölder enclosure is
\[
11.7610828511783908447003211281534083
<
\mathscr G_{4,7}
<
11.7610828511783908447003211281561447 .
\]
An independent cold replay reproduced the exact word digest and both endpoints. A separate positive position-space quadrature gave \(11.761082851177898\), an independent numerical check rather than part of the bound. These are exact coefficients in an ordinary MZV spanning set, not a minimized product decomposition. The separate single-valued theorem proves lower-weight-product membership independently.
