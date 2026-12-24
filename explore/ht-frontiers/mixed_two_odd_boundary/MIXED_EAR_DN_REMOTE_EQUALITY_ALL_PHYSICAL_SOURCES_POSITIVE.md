# Remote-marker equality value stays positive throughout the physical source interval

For the original compensated equal-chord DN labels, every sufficiently remote nonnegative even derivative profile has positive actual equality value at **every** source \(-2<a<2\), with uniform remote-limit margin. Here the source need not be tuned; the original source convention is \(F=1+a(m-1/2)\). The closure \(a=\pm2\) is used for uniform estimates on the continuous polynomial, not as an additional required physical choice. In particular this remote class has no equality-source zero, unlike [the sufficiently near-origin class](MIXED_EAR_DN_NEAR_ORIGIN_EQUALITY_SOURCE_ZERO.md). This conclusion is at observation equality only; all-ratio positivity still uses its own exact tuning and proof.

In the remote shell equality coarea calculation with \(L=z_0/p^2\), retain a fixed source \(a\) rather than setting \(a=2\). Its dimensionless limit is
\[
\mathcal E(a)=\frac5{48\pi}D(a)\int_0^\infty S_1(b)\left(\frac1b-\rho(a)\right)db,
\quad
D(a)=\int_0^1 F^4\sqrt{m(1-m)}\,dm>0,\quad
\rho(a)=\frac{2a\int_0^1 F^3(2m-1)\sqrt{m(1-m)}\,dm}{D(a)}.
\]
This follows from the derivative threshold mass \(2g\) and the primitive paired mass \(2(2m-1)g\) at equality; the primitive physical multiplier is \(2a\) and its radial power removes the \(1/b\) factor. At \(a=2\) it reproduces prefactor \(35/1024\) and \(\rho=4/3\) from [the certified positive equality-value calculation](MIXED_EAR_DN_REMOTE_EQUALITY_VALUE_POSITIVE.md).

Set \(t=2m-1\); the normalized angular weight is semicircular, with \(Et^2=1/4,\ Et^4=1/8\). Therefore
\[
D(a)=(\pi/8)(1+3a^2/8+a^4/128),\qquad
\rho(a)=\frac{3a^2/4+a^4/32}{1+3a^2/8+a^4/128}\le4/3 \quad(|a|\le2).
\]
The difference after clearing the denominator is \((4-a^2)(a^2+16)/48\ge0\). No orientation ambiguity is introduced since the equality coefficients are even in the source.

The exact Frullani and Laplace reduction in the equality-value proof gives \(\int S_1(b)(1/b-4/3)\,db>1/20\). Separately
\[
\int_0^\infty S_1(b)db
=\frac65-E_M(1/s-2u/s^2)\ge\frac65-E_M(1/v)>0
\]
using the exact fair inverse upper \(E1/v\le55241274313/78721843200\) of the physical drift proof. Thus replacing \(4/3\) by any smaller \(\rho(a)\) improves the signed complete integral despite not assuming pointwise \(S_1\ge0\). Uniformly on the full physical source closure,
\[
\mathcal E(a)>\frac5{48\pi}\frac\pi8\frac1{20}=\frac1{1536}.
\]

For actual finite remote profiles, the threshold coarea convergence is uniform on the compact source closure because all source insertions are finite bounded polynomials. Its scaled shell integrals are uniformly absolutely bounded by the exact Gaussian and shape estimates. Integrating against nonnegative \(H(p)\,dp\), with \(M_2=\int H(p)p^{-2}dp\), therefore gives \(xF_H(1)/M_2=\mathcal E(a)+o(1)\) uniformly in all such profiles as their lower support edge tends to infinity, and uniformly in \(|a|\le2\). One sufficiently remote support edge ensures strict actual equality positivity for every eligible source simultaneously. No source retuning or positivity of a signed intermediate kernel is used.


## Strict ordering of the remote equality value with source magnitude

The same data give a strict monotonicity result: for every sufficiently remote finite profile the physical equality value decreases strictly as \(|a|\) rises through the physical range. Let \(g_1=\int S_1(b)/b\,db\) and \(g_2=\int S_1(b)db>0\). The exact equality series through six gives upper \(G_6<.12622\) for \(G=g_1-(4/3)g_2\), using the *upper* field/log interval from the same rational replay. In the discarded mixed fair series the negative log and inverse-square pieces may be dropped for an upper bound, and the remaining positive reciprocal coefficient is at most 2. Thus
\[
G\le G_6+2\left(E(1-c^2)^{-1}-\sum_{n=0}^6 E c^{2n}\right)<.319.
\]
The same native rational moments bound the parenthesis by .09590. Meanwhile \(g_2\ge6/5-55241274313/78721843200>.498\); hence \(G<(2/3)g_2\) and \(g_1<2g_2\). This argument uses both sides of the exact retained interval and controls the complete discarded tail on the needed side.

Writing \(x=a^2\), the remote limit is
\[
\mathcal E(a)=\frac5{384}\big[(1+3x/8+x^2/128)g_1-(3x/4+x^2/32)g_2\big].
\]
Its \(x\)-derivative is strictly negative on \(0\le x\le4\): replace \(g_1\) by the strict upper \(2g_2\) in its positive derivative coefficient, leaving \(-xg_2/32\) and the strict margin already present at \(x=0\). As an even degree-four physical source polynomial, its finite-profile coarea convergence is coefficientwise, and hence uniform with the \(x\)-derivative on the compact source magnitude interval. The strict margin therefore transfers to actual sufficiently remote finite profiles of the support cone. This monotonicity is only a **source** variation at fixed observation equality; it says nothing about global monotonicity in observation ratio.

Run `node MIXED_EAR_DN_REMOTE_EQUALITY_INVERSE_MOMENT_JENSEN_REPLAY.js` for the exact equality and inverse-moment bounds used in the strict ordering.
