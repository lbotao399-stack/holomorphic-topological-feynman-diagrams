# Contiguous directed fixed-source slope cover [.8625,.875]

In the same normalized actual Gaussian source a=-1, \(Q=2\mathcal A+w\mathcal A'=F'/w\). The four fixed rational width panels [276,277], [277,278], [278,279], [279,280], all divided by 320, each certify strict Q<0. The frozen executable [mid.cjs](mid.cjs) changes only the checked width panels and tail-rate condition from the previously audited fused derivative [PILOT_TAIL.md](PILOT_TAIL.md); there is no adaptive retry. The maximum directed upper is −.1488941305749695. This joins [.86,.8625] at its shared exact seam, without connecting to [.9,1).

The same discarded native b<1/256 estimate holds: v=b/w<1/200, \(B\le2\sqrt b\), \(|U|<1.515\), \(|U'|<13\), and \(C<1.503\) imply \(|CU+wU'|<14\) even for w≤.875. Therefore the omitted small passive interval is <(28/.86)/6144<.007. For b≥16384 or L≥16384, \(T=z+L\ge16384\) and uncombined damping rate after rescaling is ≥(1−.875)²=1/64. Since \((1/64-1/200)16384>100\), the exact prior radial majorant with dT damping e^-T/200 bounds both tails jointly by <10^-20. Total additive .00701 remains conservative. No statistical inference or wider stationary assertion.

One frozen execution: 30+1s wall cap and 160 MiB Node heap; EXIT0 in 7.307s. Original receipt:

```text
{
  W0: 0.8625,
  W1: 0.865625,
  compact: [ -1.3630823897551658, -0.15590413064251157 ],
  Q: [ -1.370092389822708, -0.1488941305749695 ],
  coord: [
    [ -1.1174041677561064, -0.28021789558397964 ],
    [ -0.2483238380354682, 0.11712885709769791 ],
    [ 0.0026456207872929067, 0.007184903092896386 ]
  ],
  bins: 388
}
STRICT_Q_SIGN -
{
  W0: 0.865625,
  W1: 0.86875,
  compact: [ -1.4042298897252419, -0.17422121990465328 ],
  Q: [ -1.411239889793607, -0.16721121983628828 ],
  coord: [
    [ -1.1358938477456921, -0.2906199272994141 ],
    [ -0.27160124862576024, 0.10756768057200261 ],
    [ 0.003265211515198689, 0.00883102195377485 ]
  ],
  bins: 388
}
STRICT_Q_SIGN -
{
  W0: 0.86875,
  W1: 0.871875,
  compact: [ -1.4460395716911207, -0.19293049402181867 ],
  Q: [ -1.453049571760322, -0.18592049395261745 ],
  coord: [
    [ -1.1539488922968202, -0.3008991693010274 ],
    [ -0.2960910010770694, 0.09718245434637329 ],
    [ 0.00400032667011347, 0.01078621594549876 ]
  ],
  bins: 388
}
STRICT_Q_SIGN -
{
  W0: 0.871875,
  W1: 0.875,
  compact: [ -1.4887589280432472, -0.21184151156167105 ],
  Q: [ -1.4957689281133029, -0.20483151149161546 ],
  coord: [
    [ -1.1718007951571772, -0.3108758664766439 ],
    [ -0.3218227277613786, 0.08594252541795147 ],
    [ 0.004864599982063304, 0.013091824390257087 ]
  ],
  bins: 388
}
STRICT_Q_SIGN -
WHOLE_NEGATIVE_COMPACT_BAND 276/320 280/320 -0.1488941305749695
WALL=7.307

```
