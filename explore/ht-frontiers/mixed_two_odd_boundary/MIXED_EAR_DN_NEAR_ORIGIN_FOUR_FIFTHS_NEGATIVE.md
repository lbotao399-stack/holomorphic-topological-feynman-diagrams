# Sharper near-origin observed zero bracket: \(4/5<w<1\)

For the actual compensated DN labels the positive-width zero-threshold kernel at \(w=4/5\) is strictly negative on the exact source collar \(489/1000\le a\le4891/10000\). Its finite smooth near-origin transfer at the one common exact tuner, combined with [the positive equality kernel and transfer](MIXED_EAR_DN_NEAR_ORIGIN_EQUALITY_POSITIVE.md), proves an observed zero **in \((4/5,1)\)** for all sufficiently near-origin smooth nonnegative derivative profiles. This strengthens [the half-ratio location](MIXED_EAR_DN_NEAR_ORIGIN_HALF_RATIO_NEGATIVE.md); it does not identify first/unique zeros or claim a sign throughout the interval.

Use the same direct positive-width finite-ratio shell calculation as the half-ratio proof, now with exact \(w=4/5\), \(\alpha=(1-w)^2/w=1/20\), \(\delta^2=1/25\). The finite angular integrals, source collar and complete signed \(A_5-M_5\) integrals are enclosed identically. The only change of quantitative method is the larger low-\(\lambda\) geometric parameter in the full covariance tail. It is handled with the **exact** geometric polynomial sum, not with a decreasing-ratio shortcut. For the first omitted \(n=N+1\), expand
\[
\binom{2(n+j)+4}{4}=\sum_{i=0}^4 d_i j^i,\qquad d_i\ge0.
\]
Then \(\sum_{j\ge0}\binom{2(n+j)+4}{4} y^j\), \(y=4/(2+\lambda+\alpha)^2<1\), is the corresponding positive linear combination of
\[
(1-y)^{-1},\quad y(1-y)^{-2},\quad y(1+y)(1-y)^{-3},\quad
y(1+4y+y^2)(1-y)^{-4},\quad
y(1+11y+11y^2+y^3)(1-y)^{-5}.
\]
Multiply this by the same complete bound \(3(2+\lambda+\alpha)^{-5} y^n E c^{2N}\), valid independently of the signs of higher auxiliary densities. Thus no tail terms are dropped. The observation value \(4/5\) and all direct phase and wick arguments use outward intervals around their exact rational values. Each checked shape/kernel \(p=0\) occurs at fixed positive observation ratio; no zero-width atom Taylor is used.

Run `node MIXED_EAR_DN_NEAR_ORIGIN_FOUR_FIFTHS_NEGATIVE_REPLAY.js` (standalone). It uses the same \(N=16\), 384 auxiliary bins, 512 angular bins, 2560 \(x\)-panels, and endpoint rounding guard as the half and equality replays. The finite upper is below \(-.01556079\); the remaining \(\lambda>16384\) positive-ear upper is \(40/16384=.00244140625\) (the ear bound \(E<20\) follows from \(2/w=5/2\) in the derivative integral, and both shape channels are at most \(\lambda^{-5}\) in absolute value). Including the final guard leaves normalized upper below \(-.01311928\) and is explicitly asserted below \(-.013\). The physical prefactor is \(5/(96\pi)\), exactly as at \(w=1/2\).

The transfer to actual finite smooth markers uses direct compact source and threshold continuity at this fixed positive width and at equality, with one exact common source chosen before varying \(w\). No new regulator or ratio extrapolation is used.

Independent cold replay reproduced the complete normalized upper −0.013119287163696522. The sign is for the full positive-width kernel and transfers to sufficiently concentrated smooth markers; it is not a sign claim at 0.9 or a count of observation zeros.
