# Certified physical positive sign from ratio three onward

For the two actual competing DN boundary labels, same finite tanh profile, original exterior and compensated hol source as the earlier exact cusp work, take \(99/100\le B/x\le101/100\). The actual oriented folded density is **strictly positive for every \(w=|x_1/x|\ge3\)**, including at \(w=3\). This holds throughout the prior exact pointwise source bracket \(1/2<a=-\gamma<17/25\), and thus at its unique exact cusp tuner. Since the same exact tuner has [certified negative density](MIXED_EAR_DN_TUNED_FINITE_RATIO_INTERVAL.md) for \(0<w\le2^{-18}\), the physical sign reversal occurs between these two finite windows. The proof does not specify the number or location of zeros in the intervening interval. For a common integrated old0 tuner on a positive compact band wholly in the same marker-scale window, the same positive conclusion holds for \(|x_1|\ge3\max x\), and applies with that band's separately certified small-ratio negative sign.

## Common finite transfer, with retained shape moments

Use \(\Delta=B/x\), \(\epsilon=1/w\), \(t=\lambda\epsilon^2\), \(R=r/\kappa\), \(\sigma=\sqrt{\theta(1-\theta)/(\lambda R)}\), and the exact finite ray factor of [MIXED_EAR_DN_TUNED_LARGE_RATIO_SIGN_REVERSAL](MIXED_EAR_DN_TUNED_LARGE_RATIO_SIGN_REVERSAL.md). Uniform \(\theta\), unit Gamma shape \(1/2\) in \(\lambda\), and Beta \((1/2,5)\) in \(R\) are independent. With \(b=\lambda(1-R)\), \(h=2\epsilon b\), the exact scaled physical density is
\[
w^2 xF_{\rm DN}=\frac8{189}\mathbb E[e^{-\lambda\epsilon^2}\mathcal A\,\widetilde Q],
\quad
\mathcal A=\mathbb E_E\cosh(h c_E^0)-\mathbb E_P[\Phi(b/z)\cosh(h c)] .
\]
The factors after \(\eta\)-folding are the physical ear factor \(\widetilde Q\) and the shape difference; \(|c_E^0|,|c|\le1\). Write \(\mathcal A_0=\mathbb E_P[1-\Phi(b/z)]\). The exact marginal law in [MIXED_EAR_DN_MIXED_PIN_EXACT_NATIVE_SCALE_LAW](MIXED_EAR_DN_MIXED_PIN_EXACT_NATIVE_SCALE_LAW.md) gives
\[
\mathcal A_0=\mathbb E_{X,Z_1}(1-e^{-b X Z_1})\in[0,1],
\quad f_X(u)=\tfrac{12}{5}(1-u)^2(1+u),\quad Z_1\sim {\rm BetaPrime}(3/2,1/2),
\]
with \(X,Z_1\) independent in this exact marginal representation only.

Let \(\mu_{E,j},\mu_{P,j}\) denote the even moments of degree \(2j\) of the normalized covariance coefficients. The active variable is \(1-2Q\) for \(Q\sim\mathrm{Beta}(3/2,7/2)\). The mixed variable is \(1-2V\), with the exact normalized \(V\) moments given by the native four-Beta formula at \(s=0\). The companion adverse replay checks by exact rational arithmetic \(\mu_{E,j}>\mu_{P,j}\) for \(j=1,\ldots,8\), in particular \(\mu_{E,1}=3/10,\ \mu_{P,1}=17/100,\ \mu_{P,8}<1/200\). These are sufficient; no unproved stochastic dominance of shape kernels is used. As \(-1/2\le\Phi\le1\), one-sided bounds for the shape difference are
\[
\mathcal A\ge\mathcal A_0-d_-(h),\quad d_-(h)=\tfrac1{200}\sum_{j\ge9}\frac{h^{2j}}{(2j)!},
\qquad
\mathcal A\le\mathcal A_0+d_+(h),\quad d_+(h)=\sum_{j\ge1}(\mu_{E,j}+\tfrac12\mu_{P,j})\frac{h^{2j}}{(2j)!}.
\]
For the upper bound past degree sixteen, use \(\mu_{E,j}+\tfrac12\mu_{P,j}\le77/200\). The correlations between the native \(z\) and \(V\) are not replaced by independence.

## Directed positive core

Split the exact ear factor into its nonnegative derivative part plus the positive part of the **net** paired primitive minus that primitive's negative part. Set \(m=1-\theta\), \(s=1/\sigma\). For either Gaussian ear sign, the approximate-identity bin lower bound on the scaled derivative marker is
\[
w\overline H/\Delta \ \ge\ \frac{s}{\sqrt\pi}\sum_{j=1}^4 h_j
\exp[-s^2(\theta+\epsilon(m+\Delta j/2))^2],
\quad h_j=2[\tanh(j/2)-\tanh((j-1)/2)].
\]
This is the actual finite derivative marker integrated on the indicated four \(|u|\) bins, with the tails simply dropped. The signed normalized primitive for each ray has sign-corrected lower
\[
\tau\,\overline h_d/\Delta\ge 
\frac{2\theta s}{\sqrt\pi}e^{-\theta^2s^2}
-\frac{2\epsilon s}{\sqrt\pi}(m+\Delta\log2).
\]
Indeed logistic smoothing writes it as a normal error function averaged over the shifted logistic argument; the first term is a lower error-function bound and the second is a uniform error-function Lipschitz allowance. If this lower bound is positive, both ray primitives have the favorable sign, and the positive part of the net normalized primitive has lower \(\lambda F_\gamma^3(1-\epsilon)\) times that lower bound by \(2a\ge1\) and the cosh average. If the displayed lower is nonpositive, use zero as a lower for the positive part. The negative **net** primitive is accounted for separately, not silently dropped.

The core standalone replay integrates these positive lower bounds against \(\mathcal A_0 e^{-\lambda\epsilon^2}\). In the shape marginal, set \(Z_1=(y/(1-y))^2\), with transformed positive density \(4y^2/[\pi(y^2+(1-y)^2)^2]\). Rectangles in \(X,y\) and exact polynomial \(X\)-masses give a monotone lower table for \(\mathcal A_0\) in \(b\). In the outer core, use the exact compact variables \(\sqrt\lambda,\sqrt R,\theta\) and weighted \(64^3\) rectangles on \([1/8,2]\times[1/16,3/4]\times[1/8,7/8]\). This is only a positive subdomain, so omitted positive contributions cannot reverse the lower bound. Use \(\epsilon\le1/3,\ \Delta\in[.99,1.01],\ a\in[.5,.68]\), and bound the finite \(e^{-\lambda\epsilon^2}\) on each box by directed exponential, not by an asymptotic replacement. The exact lower is greater than \((53/1000)\Delta\) before \(8/189\); its displayed directed output is approximately \(0.05345085\Delta\).

## Exact adverse controls

With \(x_e=2\lambda R\epsilon\), the net scaled primitive factor is
\[
a\lambda F_\gamma^3[(1-\epsilon)e^{x_e}\overline h_{+}
 -(1+\epsilon)e^{-x_e}\overline h_{-}].
\]
Its negative part can occur only on \(\theta<\epsilon/(1+\epsilon)\); there \(\overline h_+\ge\overline h_-\ge0\). The difference of the adverse and favorable exponential multipliers has positive part bounded by
\[
[(1+\epsilon)e^{-x_e}-(1-\epsilon)e^{x_e}]_+
\le 2\epsilon(1-(9/5)\lambda R)_+\le 2\epsilon e^{-(9/5)\lambda R}.
\]
For the first inequality, differentiate the multiplier difference, whose derivative is at most \(-2\sqrt{1-\epsilon^2}\le-9/5\). The odd Gaussian primitive on the negative sector also obeys \(\overline h_-/\Delta\le(2/\sqrt\pi)[\epsilon-(1+\epsilon)\theta]/\sigma\). Since \(\int_0^{\epsilon/(1+\epsilon)} [\epsilon-(1+\epsilon)\theta]/\sqrt{\theta(1-\theta)}\,d\theta\le (4/3)\epsilon^{3/2}\), its normalized angular integral is at most
\[
\frac{8 C_0}{3\sqrt\pi}\,\Delta\epsilon^{5/2}
\,\lambda^{3/2}\sqrt R\,e^{-(9/5)\lambda R},
\qquad C_0=10/3>2aF_\gamma^3 .
\]
To bound its adverse shape multiplier use \(\mathcal A_0+d_+\le1+d_+\). Integrate each positive cosh term radially. The Gamma moment contributes \((2j+1)/\sqrt\pi\), after division by \((2j)!\), with the remaining tilted rate giving the Beta expectation
\[
J_j=\mathbb E_{R_j\sim{\rm Beta}(1,5+2j)}
 (1+(9/5) R_j)^{-(2j+2)}.
\]
Therefore the total negative primitive error before \(8/189\) is at most \((8 C_0/(3\pi))\Delta\epsilon^{5/2}\) times
\[
\frac{63}{256}J_0+
\sum_{j\ge1}(\mu_{E,j}+\tfrac12\mu_{P,j})(2j+1)(4/9)^j
\frac{315}{256(5+2j)}\,J_j.
\]
The rational directed 512-cell upper rectangles for \(J_0,\ldots,J_8\), and the geometric remaining tail using \(J_j\le1,\ (2j+1)/(5+2j)\le1,\ \mu_{+,j}\le77/200\), yield a strict upper \(23/100\).

For \(d_-\) times the positive ear part use
\[
\widetilde Q_{\text{positive}}\le e^{2\lambda R\epsilon}\Delta(4/\sigma+5\lambda).
\]
The radial integration of each tail term remains geometrically controlled with ratio \(2\epsilon(1-R)/(1-2\epsilon R)\le2/3\). Indeed the derivative contribution uses \(\Gamma(2j+1)/(2j)!\), and the primitive contribution uses \(\Gamma(2j+3/2)/(2j)!\le\sqrt{2j+1}\le j+1\) by Gamma Cauchy–Schwarz. The remaining rate powers after factoring that ratio have bounds \(3\) and \(6\); use \(\mathbb E\sqrt R<1/4,\ \pi<22/7\). Thus the tail error is at most
\[
\frac{\Delta}{200}\sum_{j\ge9}[6+18(j+1)](4/9)^j<\frac{13}{10000}\Delta.
\]
Using \(\pi>3,\ \sqrt3>17/10,\ \epsilon\le1/3\), the sum of the two adverse bounds is strictly less than \((46/1000)\Delta\), below the certified positive core. This proves the finite moderate sign without any large-ratio extrapolation.

The companion standalone `_CORE_REPLAY.js` and `_ADVERSE_REPLAY.js` verify the two strict rational margins. The first uses outward binary64 operations with checked square roots and a directed exponential table from alternating series and multiplication; the second evaluates exact Gamma/Beta moment Fractions and the rational Beta upper sums. There is no dependence on an unverified special-function call or a stochastic estimate.

Replay convention: with `a=-gamma`, the core uses `F_gamma=1+a(1/2-theta)`. The corrected interval signs strengthen the original positive-core lower bound; the absolute adverse bounds are unchanged.
