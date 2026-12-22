# Fixed Gaussian F stationary exclusion on [.9,1)

Keep a=-1 and actual \(\mathcal A=(96\sqrt\pi/5)xF_H\), with \(F=w^2\mathcal A\). Published exact same-width whole-cell derivative is \(\mathcal A'<-.65\) on [.9,.992]. Independently replayed one outward point upper \(\mathcal A(.9)<.145\), giving \(F'/w=2\mathcal A+w\mathcal A'<2(.145)-.9(.65)=-.295\) on [.9,.992]. On [.992,1), published \(\mathcal A'<-.03\) and \(\mathcal A<0\) (unique physical root below .988) give \(F'<0\). Hence there are exactly zero stationary points on [.9,1), no numerical census assertion on (0,.9).

Only new execution: take the published branch certificate `certificates/ht-dn-minus-one-unique-root/observation0988.js` and replace `const w=.988, ag` → `const w=.9, ag`, and final sign gate `if(!(H<-.0115))throw Error('strict signed upper not certified');` → `if(!(H<.25))throw Error('F slope prerequisite A(.9)<1/4 not certified');`. The received upper is <.145, stronger than the gate. The v=0 D upper is unchanged (the Gaussian argument vanishes at L=0). The existing plus-primitive .17 bound from erfc(.012 sqrt(8192)) only strengthens at w=.9; plus mean remains in [0,1], and the signed minus-primitive tail is favorable by the prior reflected-angle proof valid w≥.9. Beyond b=50000 either use the prior ear cap or check independently \(B\le2b^{-3/2}\), \(|U|\le100b\) for b≥1 by \(\int d\theta/\sqrt d=\pi\) and the active kernel masses \(1/4,v/3\). The entire possible actual missing magnitude then ≤(200/(w\alpha)) exp(-50000 α) with \(\alpha=1/90\), strictly below 10^-200; the already retained original positive allowance alone is larger. Everything else in the actual signed integration, native positive shapes, cell endpoint mass, and directed padding is unchanged.

Original log from one 20+1s Node execution, 160 MiB heap, EXIT0:


```text
{
  w: 0.9,
  a: -1,
  hi: 0.14490564306164738,
  compact: 0.12466137369153472,
  T: 0.02024326937008476
}
WALL=5.605

```
