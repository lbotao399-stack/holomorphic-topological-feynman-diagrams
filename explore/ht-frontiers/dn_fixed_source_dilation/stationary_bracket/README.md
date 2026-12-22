# A certified bracket for all left stationary widths

For the same physical fixed Gaussian \(a=-1\), with \(F(w)=w^2\mathcal A(w)\) in the original amplitude normalization, **every stationary point on \(0<w<1\) lies in \((0.052,0.83)\)**. This does not count stationary points within the bracket. The result concerns the stationary limits of the [small-dilation comparison](../NEAR_ONE.md), not the signed equality finite part \(J\).

- A [joint radial moment proof](ENDCAP_052.md) gives \(F'(w)/w^2>0.0579\) for \(0<w\le0.052\). Its rational cross-product comparison was independently replayed.
- The fixed native-\(b\) derivative fusion covers \([0.83,0.9]\) by five adjoining closed bands. Differentiate the active score and both native kernels together before the signed interval product. Independent cold runs cover all 25 panels; the weakest upper bound on \(F'(w)/w\) is below \(-0.03028\). The separate omitted domains are checked in the [lowest](LOWEST_TAIL.md), [lower](LOWER_TAIL.md), [pilot](PILOT_TAIL.md), [middle](MID_TAIL.md), and [upper](UPPER_TAIL.md) notes. Exact native shape moments are combined with outward numerical interval bounds, not point sampling.
- The [directed 0.9 shoulder](SHOULDER_09.md) and previously verified physical derivative sign join the interval up to \(w=1\). The adapted point replay was independently checked.

For independent reruns, use Node.js on `endcap.cjs`, `lowest.cjs`, `lower.cjs`, `pilot.cjs`, `mid.cjs`, `upper.cjs`, and `point09.cjs`; the band checkers use fixed rational partitions and stop at a nonnegative upper bound. The [derivative map](FUSION_MAP.md) describes the geometric and native moment inputs; it is not a claim about unrun interior cells.

### Tighter stationary bracket

The connected strictly negative shoulder now begins at **\(w=0.815\)**. Independent cold replays of [\([.82,.83]\)](TAIL_82.md) and [\([.815,.82]\)](TAIL_815.md) passed all eight fixed width panels. The two weakest upper bounds on \(F'(w)/w\) are respectively \(-.0042720524\ldots\) and \(-.0077491822\ldots\), with explicit small-width and two-scale tail allowances. Thus every left stationary point is in **\((.052,.815)\)**; the count is still not known.
