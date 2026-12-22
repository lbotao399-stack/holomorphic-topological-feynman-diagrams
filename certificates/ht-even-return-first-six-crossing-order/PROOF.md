# Explicit common high-count onset for the complete first-six order

For every integer common high count s≥400, the upper-branch mixed crossings with low counts r=1,…,6 exist uniquely and transversely in the common physical domain in g∈(.2,.5), and
  g_(1,s)>g_(2,s)>g_(3,s)>g_(4,s)>g_(5,s)>g_(6,s),
  U_(1,s)>U_(2,s)>U_(3,s)>U_(4,s)>U_(5,s)>U_(6,s).
Here U is the actual common raw source, not the amplitude or normalized source divided by count. These statements hold under the same shared direct36 ±10^-9 coefficient errors and therefore the already proved physical 20-coordinate max-radius 10^-1089. No lower cutoff or quantitative gap for the entire six-member chain is claimed.

## Exact physical endpoints and reciprocal strip for counts 4–6

The first-three robust finite-s result already applies to r=1,2,3. For r=4,5,6, the new direct36 scalar endpoint checks prove P_r(.01)>0, G_r(.01,y)>0 on y∈[2,3.9], G_r(512/r,2)<0, and xi_r(z_H)<15. In the last test the raw polynomial at 15 is uniformly negative over the certified z_H bracket. The divider .01 is above the low pure sign change, so the upper branch's raw reciprocal-gauge derivative is in (−2r,0) by the reflected scale-score proof. For s≥400 the verified high chart has high entry below 3.9 and high raw source at y=2 above 512, and y derivative at most −s. These give a unique simple mixed crossing for each of counts 4–6, with both roots positive in the common domain.

The separate signed divided-residual test uses the perturbed A7 root equation and correlated A=−E/D to prove xi_r(z_H)>A+1/20 for r=4,5,6; the constant term cancels and the signed residual adds D/20 as its linear-in-t contribution. At y=z_H the high source is at most A+29/(2s)<A+1/20, by the proved high-count curvature estimate. Thus the mixed crossing is at y<z_H. The high chart has h_t>0, so its raw source exceeds s·delta where delta=z_H−y. The early source, with the derivative bounds above and limiting raw <15, is below 15+12 delta. Hence every such crossing has delta<15/(s−12)≤15/388. The first-three bounds continue to use their already validated smaller reciprocal strip.

## Joint tilted contrasts, actual order

For comparisons (a,b)=(3,4),(4,5),(5,6) use v=xi−4(z_H−z_lo)−b delta, z_lo=3.63151. Thus the count-b h argument has no delta dependence. For each count's F_r=z_H^7 H(1/r,h,y), substitute the **perturbed** limiting-root relation for the original A7, retaining the same direct36 affine errors on both polynomials. In eight rational z cells per comparison, Bernstein bounds in (v,z_H,delta), with delta∈[0,15/388], certify strict opposite signs at the target count-b bracket faces and the following strict positive contrasts on the whole target box:
  F_3−(59/20)F_4,   F_4−(107/50)F_5,   F_5−(177/100)F_6.
Exact minimum controls are in witness.log. At the count-b upper root the subtracted term is zero, so the count-a upper root is strictly larger at that same physical y. This comparison applies at the actual mixed crossing of count b with high s. The unique high-minus-low difference for count a is decreasing in y and already negative there, so its zero is at smaller y, higher gauge, and higher common raw source on the same decreasing upper high branch. Together with the first-three strip proof on the already sufficient interval 15/394, this joins all five neighboring comparisons at s≥400.

Portable exact replays, all on the same pinned affine JSON:
    PYTHONDONTWRITEBYTECODE=1 python3 endpoints.py 1/1000000000 | cmp endpoints.log -
    PYTHONDONTWRITEBYTECODE=1 python3 side.py 1/1000000000 | cmp side.log -
    PYTHONDONTWRITEBYTECODE=1 python3 check.py 1/1000000000 | cmp witness.log -
The last is the bounded trivariate scalar comparison. No raw lattice, moment build, quadrature, publication or new physical integration.
