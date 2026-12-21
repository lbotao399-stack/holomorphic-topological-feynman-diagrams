# Exact q=4 pure one-fixed-edge scalar sum

This is the positive multinomial sum of seven position-space stars with each leaf's positive Schwinger powers summing to five and a single fixed unit edge. In the convention (d=2q=8), the normalization from [the exact radial identity](period_one_fixed_edge_single_valued.md) is (-7/720) times (A_6[Y]).

The [standalone exact code](period_q4_one_fixed_edge_pure_Holder.py) produces 204 convergent weight-fourteen MZV words by the upper/lower unit-disk Fourier reduction and the shuffle and stuffle identities. Passing `--emit` prints each word and its graph-sum coefficient. The arithmetic input is generated from the fixed-letter expression, not read from an MZV table. The exact rational Hölder-series enclosure yields
[
11.7610828511783908447003211281534083
<
mathscr G_{4,7}
<
11.7610828511783908447003211281561447 .
]
An independent cold replay reproduced the exact word digest and both endpoints. This is an exact coefficient list in an ordinary MZV spanning set, not a minimized product decomposition. The separate single-valued theorem proves lower-weight-product membership for the sum independently.
