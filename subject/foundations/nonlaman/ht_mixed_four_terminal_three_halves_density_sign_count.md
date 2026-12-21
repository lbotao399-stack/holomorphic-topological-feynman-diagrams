# No secondary pushed-density sign change at b/a=3/2, at any finite pin

Fix b/a=3/2, and let t=b/c∈(0,1) be the normalized finite separated pin. Despite the exact positive-derivative counterexample at this ratio, the actual pushed phase density ρ has at most one sign change for **every** such t. It has exactly one if the normalized finite-part constant C=ρ(0) is positive, and none if C≤0. This theorem does not classify the sign of C throughout t. Combined with the existing endpoint transform identity for G=e^(−ξ)Hhat, it says G has precisely one simple real inflection when C>0 and none when C≤0, not a corresponding statement for the unreweighted H.

Use the earlier Z and strip off the common positive normalization from ρ, so
ρ(u)=∫_u^1 A(x,t) dx/Y+B(u,t)/Y,  Y²=x(1−x)L.
All signs below use this consistently stripped normalization. A 32-panel tensor Bernstein test proves Z≥0 for t≥1/8 and all x in [0,1]. The polynomial is not identically zero in x at any such separated t (S0 and the other sheets at x=0 give Z(0,t)>0 for t<1), so ρ strictly decreases, except possibly isolated horizontal points. This gives the at-most-one conclusion on that pin range.

For 0<t≤1/8, the possible positive derivative is confined to x∈(43/100,61/100). Indeed S1,S2≥0 for b≥3/2 and S3>0 in the open square as before, so Z<0 can arise only from S0<0. At b=3/2, S0/b²=3(225x⁴−800x³+1012x²−528x+96)/8. Its exact Sturm count is two roots on [0,1], both in (43/100,61/100), and its endpoint values are positive. Thus outside that strip ρ is decreasing. It is enough to prove ρ remains negative throughout the whole possible increasing strip.

At u=2/5 the replay gives
A(x,t)/√L ≤ A(x,0)+1/20 on x∈[2/5,1],
B(2/5,t)/Y ≤ −229/100.
The first follows by squaring against the positive A(x,0)+1/20 and certifying the rational numerator nonnegative on 24×4 exact subrectangles. The second follows by the negative sign of B and the square bound, both univariate Bernstein signs in t. Denominator signs are fixed since x≥2/5, L>0 and the original rational t denominator factors never vanish on 0≤t≤1/8. At t=0, A(x,0)=3/(4x)+(25/128)x. Its integrated upper bound uses
∫_(2/5)^1 dx/[x√(x(1−x))]=2√(3/2)<49/20,
∫_(2/5)^1 dx/√(x(1−x))<9/5,
∫_(2/5)^1 x dx/√(x(1−x))<139/100.
For the middle inequality write π−2arcsin√(2/5), use π<22/7 and arcsin√(2/5)>17/25 (the alternating sine upper bound already proves it). The last inequality follows from half the previous bound plus √(6/25)<49/100. Thus
ρ(2/5) < (3/2)(49/40)+(25/128)(139/100)+9/100−229/100 < −91/1000.

On the possible increase region, S0≥−1 by a separate 16-panel certificate, so Z≥−1 since the other sheets are nonnegative. The denominator magnitude in the derivative, including Y, is at least 48(39/100)^3(7/5)^2(2/5), using x∈[.43,.61] and t≤1/8; hence ρ'≤9/20 there. The entire possible increase is at most (9/20)(.61−.43)=.081, less than the strict negative margin .091 at u=.4. On [.4,.43] the profile has decreasing density already. Thus ρ stays negative from .4 to the right endpoint, even where its derivative becomes positive. On the remainder to the left it decreases strictly, giving one sign change if C>0 and none otherwise. At the right endpoint it diverges negatively for each finite t, and endpoint regularization for (1−u)^2ρ is the same tested distribution identity as before.

Each interval bound above is a finite exact rational check, not a numerical sign surface. For example, the attained b=3/2,c=15,x=1/2 derivative counterexample occurs inside the rigorously negative region. It therefore changes the shape of the density but never adds a sign change or extra G inflection at this ratio, independently of the sign of C for that pin.

