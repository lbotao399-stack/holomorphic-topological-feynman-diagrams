# Author actual fixed-source derivative band [.815,.82]

For normalized actual reflected Gaussian a=-1, \(Q=F'/w=2\mathcal A+w\mathcal A'\). One frozen complete band [652,653],…,[655,656] over 800, all strict negative (worst directed upper −.007749182235588024). Author-only seam .82; provisional stationary bracket (.052,.815) hinges on audit of this complete cover. No count or publication.

Same fixed-b derivative fusion as [original fused derivative and omission proof](PILOT_TAIL.md). Fixed refinements use ANG=320, active 72 and passive 56 log cells per octave, 1146 b cells, no retries. Small omission \(b<1/256\) gives v=b/w<1/200, B<2√b, \(|U|<1.515,\ |U'|<13,\ C<1.503\) from identical kernel mass/angle envelopes (max width derivative kernel ratio \(4/.815<5\)). Then \(|CU+w U'|<14\), omitted absolute magnitude \(<28/(.815\cdot6144)<.007\). For b or L≥8192 rescale after fixed-b derivative, \(z+L\ge8192\), active damping rate ≥\((1-.82)^2=.0324\), so \((.0324-.005)8192>100\). Peel \(e^{-100}\) and retain \(e^{-T/200}\), previous exact Gamma majorant gives <10^-20. Fused coefficient still fits previous polynomial envelope (\(1-w^2<.336\)). Thus same .00701 additive pad dominates both omissions.

Possible useful next sharpening (not used in this run): use exact positive native \(Q_j\) pin-score masses for the compact shape derivative and the known unpinned mixed summed bound multiplied by \(1/e<.368\) for \(w\partial_w B\) in the tail, rather than bounding \(w B'/B\) by 1/2 everywhere. Any such update must keep the common signed U multiplication directed.

Frozen source [.815–.82 checker](tail815.cjs). Original one-run receipt syntax+EXIT0, 35+1s/160 MiB heap, 21.955s:

```text
{
  W0: 0.815,
  W1: 0.81625,
  compact: [ -0.6725432050103592, -0.014759182289319288 ],
  Q: [ -0.6795532050640904, -0.007749182235588024 ],
  coord: [
    [ -0.6964516565302169, -0.16864327304912405 ],
    [ 0.02385223530993226, 0.15378284501594205 ],
    [ 0.00005622302669190175, 0.0001012389271088636 ]
  ],
  bins: 1146
}
STRICT_Q_SIGN -
{
  W0: 0.81625,
  W1: 0.8175,
  compact: [ -0.6839407608366102, -0.021294353471836832 ],
  Q: [ -0.6909507608905694, -0.014284353417877616 ],
  coord: [
    [ -0.7049401840073671, -0.1737236997068891 ],
    [ 0.020935495634838965, 0.15231531251444158 ],
    [ 0.00006393447733388942, 0.00011402677920176935 ]
  ],
  bins: 1146
}
STRICT_Q_SIGN -
{
  W0: 0.8175,
  W1: 0.81875,
  compact: [ -0.6955402105546538, -0.027866470655372847 ],
  Q: [ -0.7025502106088449, -0.02085647060118164 ],
  coord: [
    [ -0.7135182632293509, -0.178809111754914 ],
    [ 0.0179054441178177, 0.1508142349902353 ],
    [ 0.00007261562462643492, 0.00012839904154793752 ]
  ],
  bins: 1146
}
STRICT_Q_SIGN -
{
  W0: 0.81875,
  W1: 0.82,
  compact: [ -0.7073327728724307, -0.034442111500980886 ],
  Q: [ -0.7143427729268578, -0.02743211144655383 ],
  coord: [
    [ -0.7221811970174549, -0.18387540231940636 ],
    [ 0.014766055043093234, 0.14928875169641195 ],
    [ 0.0000823762976016125, 0.00014453192635088393 ]
  ],
  bins: 1146
}
STRICT_Q_SIGN -
WHOLE_NEGATIVE_COMPACT_BAND 652/800 656/800 -0.007749182235588024
WALL=21.955

```
