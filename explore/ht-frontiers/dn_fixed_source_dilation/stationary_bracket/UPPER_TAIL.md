# Complete exact-directed derivative bridge [.875,.9]

Original uncompensated-width comparison is not used: same fixed physical Gaussian a=-1 and actual normalized amplitude \(\mathcal A=(96\sqrt\pi/5)xF_H\). The direct \(Q=F'/w=2\mathcal A+w\mathcal A'\) upper is negative on all eight predetermined boxes [280,281],…,[287,288], all divided by 320; weakest upper −.2242477466500216. This joins the exact seams of [[PILOT_TAIL.md](PILOT_TAIL.md)] for [.86,.8625], [[middle fused band](MID_TAIL.md)] for [.8625,.875], and [[SHOULDER_09.md](SHOULDER_09.md)] for [.9,1). Combined with the independently analytic [.0,.052] positive endcap, every left stationary point lies in \((.052,.86)\); no count inside this bracket.

The frozen checker is [upper.cjs](upper.cjs). The exact original fixed-b fused arithmetic is unchanged from the isolated pilot; the compact width panels and radial cutoffs change, no adaptive retry. To verify the omissions anew: for \(0<b<1/256\) and \(w\in[.875,.9]\), \(v=b/w<1/200\), \(B_w(b)\le2\sqrt b\), \(|U|<1.515,\ |U'|<13\), \(C=1+wB'/B+(1/w-w)b<1.503\). The first follows from the exact positive zero-mode pin sqrt cap and the higher count mass ≤2b²; the ear bounds follow from the exact rational L moments \(1/4,v/3,v/12,v^2/6\), angular mass envelopes and derivative kernel ratio proved in the frozen .86 pilot. Thus \(|CU+wU'|<14\) since \(1.503(1.515)+.9(13)<14\), and the small-b absolute integral is \(<(28/.875)/6144<.007\). 

At cutoff \(b,L=32768\) rescale \(b=wz\) only after differentiating at fixed b. Either discarded axis gives \(T=z+L\ge32768\). Both radial dampings then carry rate at least \((1-.9)^2=1/100\) in z,L; \(B\le1\), \(C\le1.5+.31z\), and the same angular/kernel derivative factors give absolute polynomial-times-kernel envelope at most \(100(1+z)(1+L)(K_D+K_P)\). The larger exact polynomial envelope from the previously saved derivative map is valid. Peel \(e^{-100}\) since \((1/100-1/200)32768>100\), keeping \(e^{-T/200}\); the explicit rational Gamma tail is <10^-20. Therefore .00701 additive outward error is conservative. Bounds concern whole boxes, not centers.

Single authorized run after syntax, 35+1s wall/160 MiB Node heap, EXIT0, wall 9.789s. Raw receipt:

```text
{
  W0: 0.875,
  W1: 0.878125,
  compact: [ -1.5320577718988875, -0.23125774672094315 ],
  Q: [ -1.5390677719698092, -0.2242477466500216 ],
  coord: [
    [ -1.189072295781238, -0.32078814416673596 ],
    [ -0.34885661196304707, 0.07373669150342937 ],
    [ 0.005871141617113315, 0.01579370017063732 ]
  ],
  bins: 406
}
STRICT_Q_SIGN -
{
  W0: 0.878125,
  W1: 0.88125,
  compact: [ -1.5760941717427188, -0.25108588217372513 ],
  Q: [ -1.5831041718145211, -0.24407588210192283 ],
  coord: [
    [ -1.2058908598002585, -0.3305430599285234 ],
    [ -0.37723512693741823, 0.06052739358549317 ],
    [ 0.007031820900664049, 0.018929778263597014 ]
  ],
  bins: 406
}
STRICT_Q_SIGN -
{
  W0: 0.88125,
  W1: 0.884375,
  compact: [ -1.621000656863675, -0.2712701005852824 ],
  Q: [ -1.6280106569363755, -0.264260100512582 ],
  coord: [
    [ -1.2223619934510037, -0.3400026932119377 ],
    [ -0.40699494273933895, 0.04618618814993598 ],
    [ 0.008356285367034309, 0.02254639843635993 ]
  ],
  bins: 406
}
STRICT_Q_SIGN -
{
  W0: 0.884375,
  W1: 0.8875,
  compact: [ -1.6666214283757397, -0.2919702561961686 ],
  Q: [ -1.6736314284493525, -0.2849602561225558 ],
  coord: [
    [ -1.238260833271785, -0.3493531873393239 ],
    [ -0.4382114609725069, 0.030697755476906247 ],
    [ 0.009850872043414487, 0.02668516949138702 ]
  ],
  bins: 406
}
STRICT_Q_SIGN -
{
  W0: 0.8875,
  W1: 0.890625,
  compact: [ -1.7131557048750554, -0.31306216415610005 ],
  Q: [ -1.720165704949599, -0.30605216408155655 ],
  coord: [
    [ -1.2537704091932216, -0.35837826211055207 ],
    [ -0.4709024128492181, 0.013931944081788928 ],
    [ 0.011517123477309082, 0.03138414756273185 ]
  ],
  bins: 406
}
STRICT_Q_SIGN -
{
  W0: 0.890625,
  W1: 0.89375,
  compact: [ -1.7606480701793783, -0.33474546423688667 ],
  Q: [ -1.7676580702548716, -0.3277354641613933 ],
  coord: [
    [ -1.2688888799042033, -0.3672453098946512 ],
    [ -0.5051094805866793, -0.004175927941329396 ],
    [ 0.013350296757147002, 0.036675767153452235 ]
  ],
  bins: 406
}
STRICT_Q_SIGN -
{
  W0: 0.89375,
  W1: 0.896875,
  compact: [ -1.8089790228051073, -0.35711649889207314 ],
  Q: [ -1.8159890228815674, -0.3501064988156132 ],
  coord: [
    [ -1.2834275241454038, -0.3760414766881431 ],
    [ -0.5408887565698376, -0.02365967052458943 ],
    [ 0.015337264491495604, 0.04258464173929149 ]
  ],
  bins: 406
}
STRICT_Q_SIGN -
{
  W0: 0.896875,
  W1: 0.9,
  compact: [ -1.8582884815805156, -0.3800482513130247 ],
  Q: [ -1.8652984816579619, -0.37303825123557854 ],
  coord: [
    [ -1.297484665643024, -0.3845563946890105 ],
    [ -0.5782584668735024, -0.04461647691014353 ],
    [ 0.01745465765365046, 0.04912461356849713 ]
  ],
  bins: 406
}
STRICT_Q_SIGN -
WHOLE_NEGATIVE_COMPACT_BAND 280/320 288/320 -0.2242477466500216
WALL=9.789

```
