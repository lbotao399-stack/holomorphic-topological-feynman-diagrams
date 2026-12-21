# Exact edge polynomials for every fixed detuning and nonvanishing for algebraic detuning

Let ε>0 be a real fixed parameter. Set a=i, T=−iε, b=−(1+ε)(1+i)/2, y0=ε/(1+ε), s0=1/(1+ε). Use X=x+z, t=(z−x)/X, v=(y−y0)/X. The exact leading normalized stars at X=0 are

U/X → −ε(t+i)/2,     V/X → t/2+i((1+ε)v−1/2).

The dark angular pole is at t=0, v=s0/2, with determinant (1+ε)/2, and lies in the interior of the t strip. The bright star has imaginary part −ε/2 throughout that bounded angular chart. On the anchor ray x=0, y=y0, z=X (t=1,v=0), the stars are exactly X times their leading values −ε(1+i)/2 and (1−i)/2, respectively. Both are nonzero and off their principal cuts for every ε>0. Consequently the logarithmic radial coefficient at the anchor is the eighth source jet N8 times the nonzero prefactor U1^−11/2 V1^−11/2/2. A nonzero value there implies a nonzero smooth coefficient on an adjacent interior regular conic patch.

## Exact source polynomials and elementary sign

Write N8=P+QΦ for the reduced angular numerator. The original angular primitive is Φ=∫₀¹ T/(T+s²) ds=√T atan(1/√T) on its continued branch, and the physical angular value includes division by the common nonzero √T[(1+a)(1+b)]^(7/2). In particular Im Φ(−iε)<0. The exact Gaussian-polynomial extraction gives

P=ε^10(ε+i)P5(ε)/90090,    Q=ε^10(ε+i)^5 Q1(ε)/30030.

The coefficient arrays in descending power order are:

* P5: (1155−64575i, 235308−3160i, 21494+308886i, −164612+33288i, −20461−22523i, −3552−1856i).
* Q1: (−385+21525i, 489+2465i).

The polynomial Im[−P5·conj((ε+i)^4Q1)] has all ten coefficients strictly negative. This certifies Q1(ε)≠0 for positive ε and locates −P/Q in the lower half-plane. It **does not** separate −P/Q from the actual Φ there. An earlier claim of that separation used the complementary primitive; it is withdrawn. For positive algebraic ε, if N8 vanished, Φ would be algebraic because P,Q are algebraic and Q≠0. But exp(2i Φ/√T)=(1+i/√T)/(1−i/√T) is algebraic and not one, contradicting Hermite–Lindemann. Therefore the physical logarithmic anchor is nonzero at every positive algebraic ε. No all-real, every-detuning nonvanishing proof is claimed by this sign test.

The source extraction restricts to x=0,y=y0 and uses b y0=−ε(1+i)/2, b(1−y0)=−(1+i)/2, U1=b y0, V1=(1−i)/2. A row's X^8 coefficient is obtained by extracting X^(8−k−p−q) from (1−X)^n, then applying the exact angular recurrence coefficientwise in 19 angular bins. The replay reconstructs both full polynomial functions from the validated compact rows and asserts all 10 strict integer signs for the ratio polynomial, not for the physical coefficient. It uses the same angular recurrence and phase conventions as the already verified fixed ε=1/2 result. No integration or source rebuilding occurs in this replay.

## Consequence and limits

For each fixed ε>0 the common-X radial prescription on these charts is defined as before. For the positive algebraic detunings just certified, a smooth positive homogeneous radial rescaling supported on a regular patch can change its finite value through the logarithmic coefficient. The bounded-chart and growing-v estimates from ε=1/2 extend with the same exponents uniformly on each compact ε interval bounded away from both zero and infinity: y0 stays inside the physical interval, both normalized pole geometry gaps are uniform, and near the regular growing tail the estimates |U/X| of order one and |V/X| of order |v| have compact-interval constants. The exact row minima are shape independent here. No constants uniform as ε→0 or ε→∞, no assertion of a unique full-cube finite part, and no detuning-limit comparison are made.

Replay with `python check_all_positive_detunings.py source_cache.pkl` against the validated compact Rows pickle. It runs the small symbolic edge extraction; the independently cold source builder is a separate prerequisite.