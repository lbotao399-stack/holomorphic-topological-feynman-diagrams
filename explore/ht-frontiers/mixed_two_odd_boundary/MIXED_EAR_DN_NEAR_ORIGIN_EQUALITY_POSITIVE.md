# Positive actual equality value in the tuned near-origin marker cone

For the actual compensated equal-chord DN labels, the complete zero-threshold **positive-width equality integral** satisfies \(xF_{p=0}(1)>0\) uniformly over the physical source bracket \(489/1000\le a\le4891/10000\), which contains the exact shell-zero limiting tuner \(a_0\). The physical conclusion for smooth profiles is that every sufficiently near-origin nonzero smooth nonnegative even derivative, at its one fixed exact tuner, has strictly **positive equality value**. Its already-certified negative small-ratio value therefore crosses zero at some \(0<w<1\), strictly **below equality**. No number or multiplicity of observation zeros is asserted. The proof below evaluates a positive-ratio Gaussian shell kernel, not a zero-ratio Taylor expansion of a singular atom.

## Complete decomposition with positive overall normalization

Start from [the exact zero-shell equality Laplace ear](MIXED_EAR_DN_ZERO_SHELL_EQUALITY_LAPLACE_EAR.md). Put \(E(t)=\sqrt\pi\,[tA_D(t)-4A_P(t)]\) for its explicitly defined paired ear, and write \(r=4Q\) or \(4(1-Q)\) fairly for the active rate, \(v=4V\) or \(4(1-V)\) fairly for the mixed rate, \(u=1/z\). The exact normalized physical value is \(5/(96\pi)\) times
\[
I=\int_0^\infty E(t)t^3\big[A_5(t)-M_5(t)\big]dt,\qquad
A_5=E_A(t+r)^{-5},\quad M_5=E_M[(t+v+u)^{-5}-10u(t+v+u)^{-6}].
\]
The \(24\) from the \(b^4\) Laplace integration cancels the corresponding ear Schwinger denominator; the remaining \(\sqrt\pi\) combines with the normalization of \(E\) as displayed. No sign of \(M_5\) is assumed. The exact ear \(E(t)\) strictly increases, and the directed computation checks \(E(1)<0<E(3/2)\) uniformly in the source bracket. Both properties are used only to separate contributions, not to infer any observed-ratio root count.

### Active term

The fair active transform has \(A_1(t)=q(1+q^2/5)\), \(q=(t+2-\sqrt{t(t+4)})/2\). Four exact derivatives give \(A_5=q^5(q^4+6q^2+1)/(1-q^2)^7\). With \(t=x^2\), the regular positive active weight is
\[
t^3 A_5(t)\,dt= \frac{2[(x^2+2)^2+4]}{(x^2+4)^{7/2}}\,dx .
\]
This weight decreases on \(x\ge0\) (differentiate its rational function of \(x^2\)); it removes the integrable low-\(t\) singularity exactly. Lower bound its full signed integral by endpoint boxes on \(0\le x\le64\) using monotonic weight and monotonic ear, and discard only the positive active tail at \(x>64\). The directed lower is above .32153.

### Mixed term where the ear is negative, without a shape-sign assumption

For \(s=t+v\), the minimum over \(u\ge0\) of \((s-9u)/(s+u)^6\) is \(-[729/2048]s^{-5}\), attained at \(u=s/3\). Thus \(-M_5(t)\le(729/2048)E_M(t+v)^{-5}\). Negative ear occurs only for \(t<3/2\), with \(|E(t)|\le -E(0)\). For \(T=3/2\),
\[
\int_0^T\frac{t^3\,dt}{(t+v)^5}=\frac1{4v}\left(\frac{T}{T+v}\right)^4,\qquad
E\!\left[\frac1v\left(\frac{T}{T+v}\right)^4\right]
\le E(1/v)-\frac12\left[1-\left(\frac{T}{T+2}\right)^4\right].
\]
The latter follows by subtracting the four-term reciprocal geometric identity and applying Jensen to \(E(T+v)^{-j}\), whose fair rates have mean 2. Use the exact inverse-ray upper \(E1/v\le55241274313/78721843200\) from [the native equality drift proof](MIXED_EAR_DN_REMOTE_EQUALITY_CUSP_LINEAR_DRIFT.md), the half-factor appropriate to a **fair inverse ray** (not twice this value). The resulting total adverse bound is below .02243.

### Mixed term where the ear is positive, with full correlated tail

Positive ear occurs only for \(t>1\). Put \(\lambda=t+2,\ y=4/\lambda^2\); the fair mixed binomial expansion gives
\[
M_5(t)=\lambda^{-5}\sum_{n\ge0}\binom{2n+4}{4} y^n
\int_0^1 D_n(X)L_{2n+5}(\sqrt{X/\lambda})\,dX .
\]
Indeed the coefficient before the exact auxiliary pin average is \(s^{-(2n+5)}-2(2n+5)u\,s^{-(2n+6)}\), whose average is \(\lambda^{-(2n+5)}L_{2n+5}\). The positivity and decreasing nature of \(L_m\), and positive **finite** Bernstein densities \(D_n\), are as in [the exact middle-ratio continuum proof](MIXED_EAR_DN_REMOTE_LIMIT_MIDDLE_CONTINUUM.md). Retain \(n\le16\) and use 384 exact positive auxiliary bins. On each \(t\)-panel take the upper of the decreasing powers in \(\lambda\) and the upper of the increasing \(L_m(\sqrt{X/\lambda})\) expectation at opposite endpoints. This upper controls the signed native quantity because the discarded part has absolute bound below.

Specifically, for \(c=1-2V\) and \(m=2n+5\), the physical integrand coefficient is bounded in modulus by \(3\lambda^{-5}y^n|c|^{2n}\binom{2n+4}{4}\): the dimensionless factor is \(a_*^m|1-2m(1-a_*)|\le3\), \(a_*=\lambda/(\lambda+u)\). Keeping the binomial coefficient as written in the series, the tail is bounded by
\[
3\lambda^{-5}y^{17}\binom{38}{4} E[c^{32}]\left[1-y\frac{40\cdot39}{36\cdot35}\right]^{-1}.
\]
Here the first discarded binomial is \(\binom{2(17)+4}{4}=\binom{38}{4}\), and the ratio of successive coefficients starts at \(40\cdot39/(36\cdot35)\) and decreases. The \(t>1\) condition gives a strictly positive denominator. This controls signs without assuming \(D_n\) nonnegative for \(n>16\).

Integrate the upper positive-ear contribution on \(1\le x\le64\), with \(t=x^2\), \(t^3dt=2x^7dx\); the exact panel measure and monotonic bounds are used, not samples. The upper is below .26928. Finally \(M_5(t)\le t^{-5}\) pointwise from its original mixed integrand, and \(E^+(t)<20\) by the derivative angular integral; the entire \(t>4096\) positive-ear mixed tail is therefore at most \(20/4096\).

## Directed replay and transfer to actual finite smooth markers

Run `node MIXED_EAR_DN_NEAR_ORIGIN_EQUALITY_POSITIVE_REPLAY.js` (no external imports). It computes the 17 exact \(D_n\) Bernstein signs and masses, uses 512 angular bins per branch, 2304 finite \(x\) panels, and all tail corrections above. The normalized lower after both signed mixed sectors, the far tail, and a \(10^{-6}\) roundoff allowance exceeds .02495, and the guard requires \(I>.02\).

The angular evaluation uses \(m=q_m^2/(1+q_m^2)\) and its reciprocal branch to remove \(dm/\sqrt d\); the primitive integrates only its positive paired half. In the primitive \(s\) integral the factor \(d^{-1/2}\) cancels against the arctangent scaling, so its endpoint at \(q_m=0\) is bounded using \(\arctan(+\infty)=\pi/2\). Arctangent uses reciprocal/addition reduction and an alternating series with rounded-error enclosure; the same series and Machin formula bound \(\pi/4\). All angular terms are interval boxes. The positive rational kernel \(L_m\) evaluation and exact masses follow the certified middle-ratio method; there are fewer than 1000 elementary positive Horner or product operations per scalar, with \(2\cdot10^{-11}\) upper allowance. The final panel sums have bounded total variation and the stated \(10^{-6}\) global guard covers floating rounding and scalar endpoints with room to spare.

For actual transfer, \(p\mapsto xF_p(1)\) is continuous uniformly on the indicated compact source interval for \(p\) near zero: the plus derivative mean 1 remains separated from all shell thresholds, giving an exponential \(L\)-envelope; the minus derivative/primitive retain \(e^{-4L}\), and the plus primitive is identically absent. The native \(b\)-shape bounds and \(d^{-1/2}\) Gaussian density bound are integrable with those factors. This is a direct positive-width Fubini/continuity proof under shell mixing, not a singular small-width Taylor claim. The common source tuner of sufficiently confined normalized smooth profiles lies within \([489/1000,4891/10000]\) by the exact shell-zero quartic and uniform small-support convergence; both limiting endpoint signs are strict. Therefore the physical smooth profile itself has positive equality value. Its negative small-ratio patch and continuity through equality from [the near-origin sign theorem](MIXED_EAR_DN_NEAR_ORIGIN_ACTUAL_QUADRATIC_NEGATIVE.md) then locate at least one observed zero **below** equality. The near-origin support condition sufficient to transfer this equality sign is qualitative and may be tighter than the separate explicit negative-Q threshold.

Independent cold replay reproduced the normalized lower bound 0.024957529750070487 using the same exact positive covariance controls and the directed full signed integral.
