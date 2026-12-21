# Nonzero actual logarithmic edge coefficient for positive algebraic detunings and a fixed real interval

Let ε>0 be a real fixed parameter. Set a=i, T=−iε, b=−(1+ε)(1+i)/2, y0=ε/(1+ε), s0=1/(1+ε). Use X=x+z, t=(z−x)/X, v=(y−y0)/X. The exact leading normalized stars at X=0 are

U/X → −ε(t+i)/2,     V/X → t/2+i((1+ε)v−1/2).

The dark angular pole is at t=0, v=s0/2, with determinant (1+ε)/2, and lies in the interior of the t strip. The bright star has imaginary part −ε/2 throughout that bounded angular chart. On the anchor ray x=0, y=y0, z=X (t=1,v=0), the stars are exactly X times their leading values −ε(1+i)/2 and (1−i)/2, respectively. Both are nonzero and off their principal cuts for every ε>0. Consequently the logarithmic radial coefficient at the anchor is the reduced eighth source jet N8 times U1^−11/2 V1^−11/2/2 and the reciprocal of the nonzero common angular divisor stated below. A nonzero value there implies a nonzero smooth coefficient on an adjacent interior regular conic patch.

## Exact source polynomials and elementary sign

Write the stripped jet N8=P+QΦ, with Φ=√T atan(1/√T)=∫₀¹T/(T+r²)dr, the branch from positive real T. The physical angular common divisor is √T(1+T)^(7/2). This divisor is nonzero at every fixed example and must be restored for physical detuning rates. The exact Gaussian-polynomial extraction gives

P=ε^10(ε+i)P5(ε)/90090,    Q=ε^10(ε+i)^5 Q1(ε)/30030.

The coefficient arrays in descending power order are:

* P5: (1155−64575i, 235308−3160i, 21494+308886i, −164612+33288i, −20461−22523i, −3552−1856i).
* Q1: (−385+21525i, 489+2465i).

The polynomial Im[−P5·conj((ε+i)^4Q1)] has degree 9, and all 10 coefficients are strictly negative (constant −7848096 and leading −463473850). This proves Q≠0 for ε>0; it does **not** by itself compare the two imaginary signs, since Im Φ(−iε)<0. For every **positive algebraic** ε, exp(2iΦ/√T)=(1+i/√T)/(1−i/√T) is algebraic and not one, so Hermite–Lindemann proves Φ transcendental and the rational-Gaussian source cannot cancel. For a real interval proof independent of transcendence, on [49/100,51/100] every Bernstein coefficient of the degree-10 polynomial −25 Re[P5·conj((ε+i)^4Q1)]−54|(ε+i)^4Q1|² is positive. Hence Re(−P/Q)>18/25. The real integrand ε²/(ε²+r^4) increases with ε and decreases in r; its exact 200-bin left sum at ε=51/100 is below 18/25, so Re Φ<18/25 on this whole interval. Thus the actual logarithmic anchor is nonzero on the compact real interval and on all algebraic positive ε, without any claim for every positive transcendental ε.

The source extraction restricts to x=0,y=y0 and uses b y0=−ε(1+i)/2, b(1−y0)=−(1+i)/2, U1=b y0, V1=(1−i)/2. A row's X^8 coefficient is obtained by extracting X^(8−k−p−q) from (1−X)^n, then applying the exact angular recurrence coefficientwise in 19 angular bins. The replay reconstructs both full polynomial functions from the validated compact rows and asserts all 10 strict integer signs. It uses the same angular recurrence and phase conventions as the already verified fixed ε=1/2 result. No integration or source rebuilding occurs in this replay.

## Consequence and limits

The common-X bounded overlap finite part may be defined at every fixed ε>0. The nonzero scheme effect at a regular patch is certified for the algebraic cases and the stated real interval. The bounded-chart and growing-v estimates from ε=1/2 extend with the same exponents uniformly on each compact ε interval bounded away from both zero and infinity: y0 stays inside the physical interval, both normalized pole geometry gaps are uniform, and near the regular growing tail the estimates |U/X| of order one and |V/X| of order |v| have compact-interval constants. The exact row minima are shape independent here. No constants uniform as ε→0 or ε→∞, no assertion of a unique full-cube finite part, and no detuning-limit comparison are made.

Replay with `python check_all_positive_detunings.py source_cache.pkl` using the existing validated compact source cache. It runs the small symbolic edge extraction; the independently cold source builder is a separate prerequisite.