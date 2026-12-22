# Sharper constructive exterior threshold for all-real no-root sign
For the physical amplitude in [the exterior proof](EXTERIOR_NO_REAL_ROOTS.md), let
q_*=(30−2√15)/35,quad b_*=(2q_*−1)^−1=35/(25−4√15)≈3.681.
There is a common t_*<1 such that for every finite b≥b_* and t_*<t<1, the physical four-terminal amplitude has strictly negative sign at every real phase; hence no real roots. This improves the earlier sufficient b≥20. The threshold is maximal in q for the earlier **pointwise U0 coefficient gate** at k=1/2 (equivalently smallest b certified by this combination of pointwise positive-axis gate and Jensen negative-axis proof). It is not asserted as an optimal true physical no-root boundary or a numerical t_*.

## Positive phase and uniform perturbation scope
At limiting k=1/2, q_0=(1+z)/2≤q_* iff b≥b_*. The exact pinned U0 factor has quadratic 35(q_0 x)^2−60(q_0 x)+24, nonnegative up to its first positive zero q_*, so for 0<x<1 it is strictly positive even when q_0=q_*. The other two nonzero jet coefficients retain their negative sign because q_0<159/250<6/7; U3=0. Thus H<0 on compact nonnegative phase at k=1/2, uniformly across z∈[0,2q_*−1] by compactness. If q_0>q_*, that quadratic is negative for some x just below 1 (its second zero is greater than one), so this coefficientwise gate genuinely fails beyond q_*. This does not imply a sign change of the integral there.

The previous uniform far-right expansion and negative k-perturbation estimates require only compact z<1 and q bounded away from 1, plus the exact pinned identities that hold for all these parameters. On the enlarged box q≤159/250 the same error bounds, uniformly with possibly changed constants, apply: far-right negative coefficients 8(1−k)^2(1−z)^3√(1−q)/√π and (1−z)^4(1+z)/[8√π(1−q_0)^(3/2)] have positive compact minima. The negative-axis exact paired constant cancellation remains global in z and gives O((1−2k)/S) perturbation for S≥1, with compact O(1−2k) for S≤1. Thus the new limiting negative-phase margin below extends by the same uniform argument, not by keeping the old numerical neighborhood in t.

## Sharper limiting negative-phase margin
Use the exactly integrated negative-phase formula from the previous exterior proof:
S(−H)/(F/π)=∫W0 [L(q_0 x)(1−e^−Y)+c e^−Y Y(R−Y)]dx,
where Y=Sx, w=1−q_0x, c=w², R=5−1/w, L(u)=(15u²−24u+8)/4. On q_0≤q̂=159/250, R≥205/91>9/4. The pointwise negative correction satisfies the improved bound
c e^−Y Y(R−Y)≥−(1−e^−Y)/24.
Indeed for Y≤9/4 it is already nonnegative. For 9/4≤Y≤9/2, complete the square (c(Y−R)=w²(Y−5)+w≤1/[4(5−Y)]). Thus it suffices that e^Y−1≥6Y/(5−Y). The five rational intervals with endpoints 9/4,11/4,13/4,15/4,17/4,9/2 verify this exactly by a finite exponential Taylor lower bound at each left face and the rational upper at each right face. For Y≥9/2, the concave-or-increasing quadratic in w is increasing on [0,1], so c(Y−R)≤Y−4. Set s=Y−9/2≥0. Since e^(9/2)>81,
e^Y−1−24Y(Y−4) > 26−39s+(33/2)s²>0,
the last discriminant strictly negative. This proves the 1/24 bound for every Y.

Under the prior W_S=W0(1−e^−Sx) probability, its mean h satisfies h≤5/8+(3 q_0/8)D whenever x(1−x)/(1−q_0 x)≤D. Choose D=39/100; the discriminant (1+D q̂)^2−4D=−1497599/625000000<0 proves that bound uniformly. Jensen with decreasing convex L yields
E L(q_0 x)≥L(q̂[5/8+(3 q̂/8)D])=84130336291387/2000000000000000>1/24,
with exact margin 2391008874161/6000000000000000. Therefore −H(−S;k=1/2)≥const/(1+S) using W_S mass as before, uniformly over the enlarged box. Transfer and combine with positive phases as above. No inference of an actual physical threshold from the coefficient gate is made.

## Exact rational replay

Run `python check_exterior_enlarged_ratio.py`. The independent [pinned polynomial check](check_exterior_no_real_roots.py) is unchanged.
