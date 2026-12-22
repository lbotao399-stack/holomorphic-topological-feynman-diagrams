# Exactly one stationary point on the left width branch

For the actual fixed reflected Gaussian source \(a=-1\), let \(F(w)=w^2\mathcal A(w)\) in the [fixed-source amplitude normalization](../README.md). There is **exactly one** stationary point in \(0<w<1\), a simple strict maximum of \(F\), lying in \((.737,.7955)\). In fact \(F\) increases strictly up to this point and decreases strictly afterward on the left branch. The theorem neither counts right-branch stationary points nor concerns extrema of \(\mathcal A\) alone.

## Exhaustive sign and curvature joins

1. On \((0,.052]\), the [analytic endcap](ENDCAP_052.md) gives \(F'/w^2>.0579\). On the exact consecutive closed intervals \([.052,.2]\), \([.2,.55]\), and \([.55,.6925]\), the directed lower bounds for \(F'/w\) exceed \(.04690\), \(.19961\), and \(.10846\), respectively.
2. On the connected interval \([.6925,.8125]\), the [central negative curvature and endpoint check](CENTRAL_SIMPLE_MAXIMUM.md) joins both strictly negative curvature wings. The two interior endpoint signs prove a unique simple stationary point in \((.7325,.8025)\); the first and last central-panel bounds narrow it to \((.737,.7955)\).
3. For \([.8125,.815]\), the strict upper bound for \(F'/w\) is \(-.06847\), using the actual differentiated pin score at fixed native radial coordinate. The [remaining negative bands](TAIL_815.md) continue through [the .82 seam](TAIL_82.md), [the .83 seam](LOWEST_TAIL.md), [the .84 seam](LOWER_TAIL.md), [the .86 seam](PILOT_TAIL.md), [the .8625 seam](MID_TAIL.md), and [the .875 seam](UPPER_TAIL.md). The [analytic shoulder](SHOULDER_09.md) closes \([.9,1)\).

The checks integrate rectangular enclosures preserving the physical signed derivative and pin correlation, not sampled points. At the low bridge the omitted passive head \(b<1/16384\) has absolute contribution below \(.000123\); higher positive bridges use the same differentiated phase bracket with their coarser cutoffs. The large-radial omission in each driver uses the common analytic exponentially damped moment majorant and its own width range. The reused second jet is set out in the [central proof](CENTRAL_SIMPLE_MAXIMUM.md).

## Replay the five new joining packets

```sh
node check_left_positive_0052_02.cjs
node check_left_positive_02_055.cjs
node check_left_positive_055_06925.cjs
node check_left_curvature_wings.cjs
node check_left_negative_08125_0815.cjs
```

The remaining components use the already published analytic and checker files in the numbered proof above.
