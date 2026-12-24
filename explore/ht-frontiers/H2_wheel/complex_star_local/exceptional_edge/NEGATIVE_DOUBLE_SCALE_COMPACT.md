# First nonzero compact source in the negative-imaginary double scale

Fix a=i, T=−iε, b=−(1+ε)(1+i)/2. As in the exact corrected edge identities, s0=(1+ε)^−1, y0=εs0, X=x+z, t=(z−x)/X, v=(y−y0)/X. Set X=εR. Then the first-scale Cartesian coordinates (A,B,C)=(x,y,z)/ε are (R(1−t)/2,s0+Rv,R(1+t)/2). The physical boundary is v≥−s0/R (with the upper y boundary irrelevant on compact R,v sets), |t|≤1, and the positive measure is ε³ R²/2 dR dt dv.

## Exact branch geometry for compact positive R

With Qε=−(1+ε)(t+i)v/2+i(1−t²)/4 the exact normalized stars read

U/(ε²R)=−(t+i)/2+R Qε,      V/(εR)=t/2+i((1+ε)v−1/2)+εR Qε.

In the interior of the angular wedge their bright and dark zeros are respectively (t=0,v=s0/2−s0/R) and (t=0,v=s0/2). The determinants in the (t,v) variables are (1+ε)R²/8 and (1+ε)(1−εR/2)^2/2. Their opposite normalized companion values are respectively −i(1/R−ε/2) and −i/2. Both poles sit strictly above the y-face; the bright pole's vertical gap there is exactly s0/2. Thus on R0≤R≤R1 with fixed R0>0 and bounded v, the two pole neighborhoods are disjoint and each companion is uniformly away from its principal cut. Away from these poles each cut moves transversely with v (the limiting imaginary slopes are −R/2 and 1). The possible coordinate-axis corners at the y-face are not needed for the compact witness below; it uses interior support. In particular no uniform assertion from the fixed-detuning X≪ε renormalization enters this chart.

## Exact leading source, using the physical Euler connection

Insert (x,y,z)=ε(A,B,C) in the actual compact source. The first-scale limiting stars are U0=ab0 AB+iAC+b0 BC and V0=−i−(1+i)A/2+iB+(1−i)C/2, b0=−(1+i)/2. Every source row first contributes at exponent

E=i+j+k+2p+q+min(r+s,9/2)−27/2

after scaling both inverse stars and the measure. This uses the physical normalized Euler angular moment, *not* the rational ch representation stripped of its angular common divisor. For the relevant singular rows, its leading coefficient is (1+i)^(r−s)Γ(6−r)Γ(6−s)Γ(r+s−9/2)/Γ(15/2) and physical phase exp(−9iπ/4) from T^(9/2). The first relative correction is the linear coefficient of the same exact Gauss expression in T, evaluated at T=−iε.

The 60 nominal E=2 terms (all r+s=7) cancel identically in (A,B,C). The actual E=3 coefficient is a 33-monomial Gaussian-rational polynomial P3. The exact replay includes all 614 new rows (554 with r+s=6 and 60 with r+s=7), and the first-order source derivatives of all 60 canceled rows, including both star variations and the angular-series coefficient. No regular angular branch competes through order ε³. At (A,B,C)=(1,1,2), P3=184/15015+216i/5005, U0=(−1+i)/2 and V0=(1−3i)/2; this is a regular interior point away from both cuts. A smooth nonnegative compact test supported near it consequently has a nonzero signed leading compact contribution of order ε³, evaluated on the branch with positive ε normalizations and the explicit common angular phase. For smooth compact tests supported away from physical bright-axis corners at positive R bounded above and below, standard moving-normal-chart continuity gives the same distributional leading coefficient with O(ε⁴) error. The shift s0→1 in writing the limiting coordinates cannot introduce an order-three derivative of the canceled order-two polynomial, since that polynomial vanishes identically.

## Radial obstruction and independent normalization cross-check

After substituting (A,B,C)=(R(1−t)/2,1+Rv,R(1+t)/2), the polynomial P3 starts in R-degree six; the exact lowest term divided by R^6 is

(−19/90090−i/12870)(t+1)(t+i)^4 (t−(133+156i)/205).

Thus the scaled compact theory does not extend by absolute integration to R=0: on a suitable regular conic patch avoiding both cuts, the two limiting stars each vanish linearly in R, the measure contributes R², and this degree-six source gives radial size R^−3. This is a new double-scale obstruction, rather than an assumption that the earlier fixed-detuning bound is uniform. At the t=1,v=0 anchor its R^6 coefficient multiplied by exp(−9iπ/4) is −16i√2/15015. Independently, the exact fixed-detuning stripped sixth coefficient there is 16(−1+i)ε^11(ε+i)/15015; dividing by the true angular divisor √T(1+T)^(7/2) and setting X=εR produces the very same leading R^6 source coefficient. This provides a direct normalization cross-check between the Euler and rational angular calculations, and does not amount to a matched integral over R→0.

Replay with `python check_negative_double_scale.py source_cache.pkl` using the validated compact Rows cache. The companion script verifies the exact cancellations, complete order-three reconstruction, regular anchor and radial degrees. No full-cube extension, no R→∞ matching, and no ε-uniform renormalized integral are claimed.