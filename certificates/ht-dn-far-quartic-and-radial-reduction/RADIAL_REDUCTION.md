# Elementary radial Laplace reduction of the Gaussian far-source quartic

Use the exact leading physical Lambda(a) from MIXED_EAR_DN_GAUSSIAN_REFLECTED_FAR_COEFFICIENT_SLOPE.md. Write the zero-Poisson covariance polynomial measure as dnu(X) on [0,1] and the corresponding active mass as c_A, so S(z)=c_A−integral E exp(−zXT) dnu(X). The active zero-mode mass is 1 in the normalized histogram; the following formulas keep c_A visible to audit normalization. The pin variable T=r² has r-density (4/pi) r²/(1+r²)² on [0,infinity). This is precisely the two exact halves used in the baseline pin-deficit checker.

## Integrate the pin variable and the whole z radius

For k>0 the exact transforms are
M0(k)=integral_0^infty exp(−kz) S(z) dz = c_A/k−integral (sqrt(k)+sqrt(X))^(-2) dnu(X),
M1(k)=integral_0^infty z exp(−kz) S(z) dz = c_A/k²−integral [sqrt(k)(sqrt(k)+sqrt(X))³]^(-1) dnu(X).
To verify the first exact pin integral at X>0, set C=sqrt(k/X) and use
integral_0^infty r²/[(r²+A²)(r²+C²)] dr = pi/[2(A+C)].
Differentiating in A and then setting A=1 gives pi/[4(1+C)²] for the denominator with the first factor squared. Multiplying by 4/(pi X) gives (sqrt(k)+sqrt(X))^(-2). At X=0 this equals 1/k exactly. The M1 formula follows by differentiating under the positive k-local integrable domination; it is also continuous at X=0. When dnu has the exact polynomial histogram density (the zero-mode covariance here), substitute X=v². Both remaining integrands in v are rational functions with sole possible pole v=−sqrt(k), outside [0,1]. Polynomial division and endpoint evaluation express them using only rational functions of sqrt(k) and log(1+1/sqrt(k)); no separate pin or z quadrature remains.

With y=zu in the previous leading formula, write c=theta/(1−theta), d=theta(1−theta), F=1+a(1/2−theta). Then
`Lambda(a)=integral dtheta/sqrt(d) integral_0^infty du [ F^4 M0(1+u(1+c))/(1+u)^5 + 2a F³ theta/(1+u)^4 integral_0^1 M1(1+u(1+c r²)) dr ]`.
This is the fixed signed source, not the reflected-input observable and not a claim about special-function necessity. The original absolute majorant justifies Tonelli for each sign component. The upper/lower integrals of each source derivative follow by differentiating polynomial factors only.

## A nontrivial reflected source interval for the limiting coefficient only

For |a+1|<=.075, write b=−a∈[.925,1.075], delta=.5−theta, p=|delta| and F=1−b delta. A direct second source derivative in the original radial presentation has angle multipliers 12 delta² F² and 12 theta delta F(1−2b delta), respectively, before the positive kernels. Use S(z)<=1 (the normalized active zero-mode mass), exp(−y)≤1, and the exact y kernel masses 1/4 and z/3. The z integrals of exp(−z) and z exp(−z) both equal 1. Therefore
|Lambda''(a)| <= 3 pi (1/8+3b²/128) + 2 pi (1/pi+3b/8+b²/(3pi)).
Indeed under normalized angular arcsine measure, E delta²=1/8, E delta⁴=3/128, E p=1/pi, E p³=1/(6pi), and E[theta f(p)]=E f(p)/2 for every even function of delta. For the second term bound |F(1−2b delta)| <= (1+bp)(1+2bp). With b<=43/40 and pi<22/7 the displayed bound is strictly <7. This uses native normalizations and has no numerical quadrature.

Combining with the directed scalar guards Lambda(−1)<−.177 and .544<Lambda'(−1)<.687 gives on the entire |a+1|<=.075 interval:
Lambda'(a)>.544−7(.075)=.019; Lambda(a)<−.177+.687(.075)+(7/2)(.075)²<−.105.
These are statements about the limiting coefficient and its signed source derivative. Uniform far-width convergence on this compact source interval gives eventual finite-width negativity with no specified common onset, not all-width source stability. No new numerical scalar evaluation is needed beyond the cited two-guard packet.