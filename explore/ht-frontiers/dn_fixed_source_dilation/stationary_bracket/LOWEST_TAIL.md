# Author directed F-slope exclusion on [.83,.84]

Original fixed Gaussian \(a=-1\), physical normalization \(\mathcal A=(96\sqrt\pi/5)xF_H\), and \(Q=F'/w=2\mathcal A+w\mathcal A'\). One frozen checker [lowest.cjs](lowest.cjs), syntax then 35+1s/160 MiB heap, EXIT0 in 9.016s. Four predetermined width panels [332,333],…,[335,336], all divided by 400, yield strict negative Q, worst outward upper -0.034905045481880746. Joined with the previous exact .84 seam *after independent audit*, this narrows the left stationary bracket to (.052,.83); no root count. The proof-driven refinement is confined to integration cells: ANG=192, active log cells =42 per octave, passive =32 per octave, fixed in all boxes. The actual fusion B,C and angular width jets are identical to the prior .86 audit.

Small b<1/256: \(v=b/w<1/200\), \(B\le2\sqrt b\), \(|U|<1.515,\ |U'|<13\), \(C<1.503\), hence \(|CU+wU'|<14\), with original angular masses and derivative relative rational kernel ratio \(4/.83<5\). The actual loss is bounded by \(28/(.83\cdot6144)<.007\). For either b≥8192 or L≥8192, use \(b=wz\) in the already fixed-b derivative integral, so \(T=z+L\ge8192\); actual common damping rate is ≥\((1-.84)^2=.0256\). The coefficient \(C\le1.5+(1-w^2)z\le1.5+.32z\) remains bounded by the same coarse envelope in the prior proof. Since \((.0256-.005)8192>100\), peel \(e^{-100}\), retain \(e^{-T/200}\); exact Gamma-prefactor tail <10^-20. Existing additive .00701 safely covers both cutoffs. No GitHub.

Raw receipt:

```text
{
  W0: 0.83,
  W1: 0.8325,
  compact: [ -0.8918937847272231, -0.04191504553999902 ],
  Q: [ -0.8989037847853414, -0.034905045481880746 ],
  coord: [
    [ -0.8491219369328351, -0.19948554260100432 ],
    [ -0.04301850474423356, 0.1570216951607094 ],
    [ 0.0002466621242937297, 0.0005487967258430743 ]
  ],
  bins: 656
}
STRICT_Q_SIGN -
{
  W0: 0.8325,
  W1: 0.835,
  compact: [ -0.9186419253458687, -0.05526036075652928 ],
  Q: [ -0.925651925404522, -0.04825036069787604 ],
  coord: [
    [ -0.8663116620012622, -0.2092299343427888 ],
    [ -0.0526389207417755, 0.1532877586283047 ],
    [ 0.000308662727162448, 0.000681809627964871 ]
  ],
  bins: 656
}
STRICT_Q_SIGN -
{
  W0: 0.835,
  W1: 0.8375,
  compact: [ -0.9457706582547594, -0.06867187714260212 ],
  Q: [ -0.9527806583139552, -0.061661877083406307 ],
  coord: [
    [ -0.8833725872641346, -0.21887764832878387 ],
    [ -0.06278255625493136, 0.14936210691515275 ],
    [ 0.0003844907497842965, 0.000843658785552373 ]
  ],
  bins: 656
}
STRICT_Q_SIGN -
{
  W0: 0.8375,
  W1: 0.84,
  compact: [ -0.9733135278740014, -0.0821924040341601 ],
  Q: [ -0.980323527933748, -0.07518240397441343 ],
  coord: [
    [ -0.9003234340248105, -0.22846086710418784 ],
    [ -0.07346686801208943, 0.14522875830408086 ],
    [ 0.0004767798037031953, 0.0010396991251496127 ]
  ],
  bins: 656
}
STRICT_Q_SIGN -
WHOLE_NEGATIVE_COMPACT_BAND 332/400 336/400 -0.034905045481880746
WALL=9.016

```
