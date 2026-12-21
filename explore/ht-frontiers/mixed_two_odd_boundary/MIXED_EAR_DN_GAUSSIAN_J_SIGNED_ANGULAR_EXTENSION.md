# Signed angular derivative extends the negative compact J bin to b=1/400

Use the same actual fixed reflected a=−1 Gaussian, compensated DN labels, and exact equality finite-part integrand j as in MIXED_EAR_DN_GAUSSIAN_J_EXPLICIT_SMALL_BIN.md. For every 0<b≤1/400,
\[
j(b)<-\mathcal B_1(b)/60 .
\]
In particular the extra compact interval [1/1600,1/400] contributes at most −7/(230400000) to J, in the same normalized units. No total J or finite observation derivative sign follows.

At fixed passive b and λ after rescaling L=bλ/w in the derivative ear, let Q=L/(L+d), d=θ(1−θ), and μ±=1−θ±wθ. The fair minus phase exp(−4wL)=exp(−4bλ) does not differentiate. At w=1 the logarithmic derivative of the actual angular Gaussian (L+d)^−1/2 exp(−Q μ±²) is
\[
Q[\tfrac12+(1-Q)\mu_\pm^2\mp2\mu_\pm\theta]
=Q[\tfrac32-2\theta-Q\mu_\pm^2].
\]
The last equality uses μ+=1 and μ−=1−2θ separately, and is the exact source of the sign gain. Since F=1/2+θ, the positive part obeys F⁴(3/2−2θ)_+≤1/2: on 0≤θ≤3/4 differentiate x⁴(5/2−2x) at x=1/2+θ, whose interior maximum occurs at x=1. The two phases are ≤1 and the fair average has total mass one. Drop only the negative angular contributions to bound
\[
\dot Dflat\le\tfrac12\int_0^\infty(1+\lambda)^{-5}
\int_0^1\frac{L\,d\theta}{(L+d)^{3/2}}\,d\lambda
\le 2B(3/2,7/2)\sqrt b <\tfrac14\sqrt b.
\]
The angular identity and dominated differentiation are those in the preceding small-bin note. This is a one-sided derivative bound, not a pointwise sign for the entire ear.

Combine the earlier Dflat>1/5 (b≤1/100), |Pflat|<4b, |dot Pflat|<26b, so U>0 and
\[
\dot U-U/2<-1/10+\sqrt b/4+28b\le-7/400<-1/60
\]
on the claimed interval. Use the rigorous 0≤∂w B_1≤B_1/2 and the absence of a counterterm for b<1. The compact subinterval has B_1≥√b/40, yielding the displayed exact upper from the antiderivative of √b. No sampling or user-facing generalization was used.