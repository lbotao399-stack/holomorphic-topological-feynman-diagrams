# Simultaneous separated-source result for the first three counts

For any fixed r in {1,2,3} and integer s≥400, there is one transverse upper-source crossing on the branches’ common physical domain in g∈(.2,.5), and its common raw value U_(r,s) satisfies U_(r,s)>A+1/2, where A is the perturbed limiting first-gauge raw source constant. Thus U_(r,s) exceeds the common raw source at **every** high/high crossing a,b≥160 by >5/16, without an assumption on relative sizes of a,b,s. Its gauge exceeds any such high/high gauge with ab≥58s as in the fixed-count-one comparison. This does not establish an order among the three mixed crossings. All statements use the same shared direct36 ±10^-9 tolerance, hence the proved physical 20-coordinate ball of radius 10^-1089.

## Correlated exact residual at A+1/2

Use t=1/r and z=z_H. In z^7 H(t,z+a t,z), substitute the perturbed limiting identity
  A7 = −Err7_0 − sum_(k<7)(A_k+Errk_0) z^(k−7).
The constant term cancels exactly. The linear term in t is E+D a, where E=z^7 H_t(0,z,z) and D=z^7 H_h(0,z,z)<0. Put A=−E/D and a=A+1/2. The linear coefficient is then exactly D/2, negative. The checker evaluates z^7 H/t as this signed coefficient plus the remaining t-polynomial, retaining the full named primitive affine dependence in A via an interval-safe reciprocal. This is not an independent interval replacement for A. All 32 z cells pass, with exact positive minima above 4.155×10^10, 3.699×10^9, 8.379×10^8 for r=1,2,3 respectively. The upper physical raw zero at y=z therefore exceeds A+1/2 for all three counts.

## Robust endpoints and separation

The pure divider P_r(.01)>0 and G_r(.01,y)>0 throughout 2≤y≤3.9 pass directly for each of the three perturbed early counts. The early upper root has reciprocal-gauge slope in (−2r,0) by the reflected scale-score lemma. At y=2 the early raw roots are below 512 by a strict sign check. For s≥400, the high source is above 512 at y=2, its high axis entry is below 3.9 by the robust direct Bernstein check, and its raw slope is ≤−s. Thus the difference of high minus early is strictly decreasing, with the two opposing physical endpoint signs and no second crossing.

At y*=z−1/(4s) inside the signed high-count curvature strip, the high raw source is at most A+1/4+(127/8)/s<A+1/2. The early root there exceeds its value at y=z, hence exceeds A+1/2. The unique crossing therefore has y<y* and U_(r,s)>A+1/2. The previously proved robust high/high estimates are U_(a,b)<A+15(1/a+1/b)≤A+3/16 and z−y_(a,b)<29/(2ab). Their comparison gives the claimed raw separation and gauge product rule. Fixed high/high pairs cannot have such gauge order for all s→∞ without a product condition, because their gauges stay above the limiting gauge while the fixed-small-count mixed gauges converge to it.

Replay: PYTHONDONTWRITEBYTECODE=1 python3 check.py 1/1000000000 | cmp witness.log -
Portable standard-library scalar certificate, no raw grid, moment build, or quadrature.
