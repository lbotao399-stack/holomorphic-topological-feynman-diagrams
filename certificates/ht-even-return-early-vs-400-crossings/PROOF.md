# Mixed crossing bridge down to count 400

For every pair 1≤r≤39 and s≥400, the two fixed-exterior physical upper branches cross exactly once and transversely on their common domain in g∈(.2,.5). The new range is 400≤s<1600; s≥1600 was already proved separately. No claim is made for the remaining intermediate r≥40, s<400 or r between 40 and 399 against unbounded s at a uniform finite cutoff.

Use the accepted scalar affine model H(t,h,y), t=1/r, h=w+y, w=xi/r, y=1/g. The earlier low/high proof certifies the entire early strip y∈[2,3.9] for r=1,..,39, with one strictly positive upper branch and −2r<partial_y xi_r<0 from the reflected scale-score bound. The accepted count-400 global implicit chart gives h(t,y)>z_H−2/25, base z_H>3.63151, and |partial_y h|≤85/3045<.03; hence partial_y xi_s<−.97s on its physical branch over y∈[2,5]. This is strictly more negative than any early slope for s≥400. The previously accepted all-count phase selects the unique upper and high-axis entry in this y range.

The two exact new endpoint gates both pass on their unsplit ranges:
1. H(t,3.9,3.9)<0 for every t∈[0,1/400]. Exact affine Bernstein gives max upper control <−93.11365. Thus the high-count axis entry lies below y=3.9 (but above y=2 since h(t,2)>3.55), strictly inside the early certified positive strip. At that entry xi_s=0<xi_r.
2. G_r(512/r,2)<0 for every r=1,...,39. Thus their early upper raw sources at y=2 are all strictly below 512, while xi_s(2)>400(3.63151−2/25−2)>620. The worst of the 39 exact signed upper endpoints is below −374770166.

For each pair the raw difference xi_s−xi_r is strictly decreasing over their positive common y interval, begins positive at y=2, and is negative by the high entry. Hence it has one simple root. No second crossing can occur elsewhere in g∈(.2,.5), since the high branch is absent above that reciprocal entry.

Replay: PYTHONDONTWRITEBYTECODE=1 python3 check.py | cmp witness.log -
Portable standard library, same exact affine JSON as the count-400 certificate. No raw arrays, quadrature, moment build, or network.
