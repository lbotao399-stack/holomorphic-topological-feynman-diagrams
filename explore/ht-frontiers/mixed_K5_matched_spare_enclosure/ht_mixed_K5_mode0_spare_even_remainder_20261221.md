# Explicit spare remainder with symmetric anchor-angle cancellation

Actual fixed canonical mixed K5 2244343341, moving projected
mode zero, ordinary xy/xu and half yu. This strengthens the
separate spare-tail asymptotic, not the fixed-period endpoint.
It does not apply automatically to the sum of other modes.

Let \(I_u(h)\) be the original physical moving mode-zero
positive mass on \(R_u<h\), \(B\) the normalized two-site
coefficient already enclosed with \(B<.014\). For
\(0<h\le\eta/4,\ 0<\eta\le 1/4\), the following explicit
conservative bound holds:
\[
 |I_u(h)-8\pi\sqrt\pi Bh|
 \le 200 h\eta^2(\log(1/\eta)+1/2)
       +200h^3/\eta^2+1000h^{5/2}/\eta^{3/2}
       +2000h^{5/2}/\eta+10h^4/\eta^3.
\]
In particular taking \(\eta\asymp h^{3/7}(1+\log(1/h))^{-2/7}\)
gives \(O(h^{13/7}(1+\log(1/h))^{3/7})\), improving the prior
absolute remainder of order \(h^{19/13}(1+\log(1/h))\).
The point is that the linear angular change cancels at fixed
retained positions, before any retained integration.

## Positive disjoint exterior and leading normalization

Use the exact balanced-transfer, height and weighted kept-pair
facts of [ht_mixed_K5_finite_spare_ideal_split_two_sided_proof_20261221.md](ht_mixed_K5_finite_spare_ideal_split_two_sided_proof_20261221.md).
Charge retained \(\min(R_x,R_y)<\eta\) first. The true moving
error there is at most \(64\sqrt\pi h\eta^2(\log(1/\eta)+1/2)\)
by the height ratio and spare marginal. The omitted part of
the leading coefficient times h is at most
\(2\pi\sqrt\pi h\eta^2(\log(1/\eta)+1/2)\) using the two-site
height densities at most 1/2. Sum these in the first term.
On the retained complement write \(r=R_u<h,\ t=\theta_u-\pi\)
and distinguish \(|t|\le\eta\), \(\eta<|t|\le\pi/3\),
and \(|t|>\pi/3\). These pieces are disjoint; bound outer
physical pieces positively, separately from the omitted leading
angular tail.

On \(\eta<|t|\le\pi/3\), balance all site measures. The finite
proof's spare pointwise envelope has constants \(a'_0\le1\),
\(k'\ge1/2\), \(a'_5<4\); its normalized spare angular coefficient
\((2/\pi)(a'_0)^{5/4}(k')^{-5/4}a'_5\) is less than 10.
Integrate \(r^{3/2}|t|^{-5/2}\): both angular tails and
\(0<r<h\) give \(8h^{5/2}\eta^{-3/2}/15\).
The balanced kept-pair charge is at most 1/2 by radial
min/max ratio and marginal ceilings; physical prefactor
\(128\sqrt\pi<256\). This fits the third term.

On \(|t|>\pi/3\), \(P_3/P_0\le3\).
The exact transfers are at most
\(2\sqrt2\,r^{3/2}R_x^{-2}R_y^{-1}(P_3/P_0)^{3/4}\).
The kept weighted pair bound \(K_\eta^{(w)}\) from the finite
proof is at most \(3/(2\eta)\); the spare height marginal is
at most one. Integrating \(r^{3/2}\) gives the fourth term,
since \(256\cdot3\cdot3\cdot(3/2)\cdot(2/5)<2000\).

## Even inner comparison with explicit constants

Fix both retained sites, each height at least \(\eta\). At
\(|t|\le\eta\) extract the retained factor
\(e^{-h_{xy}}P_3(x)P_3(y)^{1/2}\) against their original
site measures. Extract the normalized spare Lorentz profile
\[
 (2\pi)^{-1} r^3/(r^2+t^2)^2\,dr\,dt
\]
as well as the angular constant \(\pi/4\).
These are exactly the components whose full t integral,
followed by r and retained integration with the physical
prefactor \(128\sqrt\pi\), gives \(8\pi\sqrt\pi hB\).

The actual-to-these-factors ratio is \(E(r,t) F(r,t) M(r,t)\).
With \(q=\sqrt{1-r^2}\), the even original spare geometry is
\[
 E=\sqrt{2/(1+q\cos t)}
       \left((r^2+t^2)/(2(1-q\cos t))\right)^2 .
\]
Since \(2(1-q)=2r^2/(1+q)\) and
\(2(1-\cos t)/t^2\in[1-t^2/12,1]\),
the inverse of the inner squared factor before squaring
differs from one by at most \(r^2+t^2/12\).
This is at most 1/8 on the stated domain. The derivative of
\(w^{-2}\) there is less than 3 in absolute value, and the
P0 square-root factor differs from one by at most \(r^2+t^2\)
using \(1-q\cos t\le r^2+t^2/2\).
Multiplying gives \(|E-1|\le5(r^2+t^2)\).

The distance and normalized J0 factor F satisfies
\[
 1-4(r/\eta)^2\le F\le 1+20(r/\eta)^2 .
\]
For each retained site, write \(D_\theta=\cosh\rho-
\sinh\rho\cos(\theta-\theta_i)\ge R_i/2\).
Then \(|r\cosh h_{iu}-D_\theta|\le r^2/R_i\), so its relative
error is at most \(2w^2\), \(w=r/\eta\le1/4\).
Since \(\cosh^{-2}h_{iu}\le4w^2/(1-2w^2)^2\le6w^2\),
the exact ratio \(e^{-h_{iu}}/(rP_\theta(i))\) lies between
\(1-2w^2\) and \(1+10w^2\); here we used
\(2/(1+\sqrt{1-z})\le1+z\) on \(0\le z\le1\).
Multiplying the powers 1 and 1/2 yields lower \(1-3w^2\),
upper \(1+20w^2\), by the derivative bound for power 3/2
on \(1\le x\le1+10/16\). The exact positive normalized
\(J_0\) lies between \(1-w^2/4\) and 1 because
\(e^{-2h_{yu}}\le w^2\), using the existing beta lower.
Combining gives the stated F interval uniformly in t.

The remaining angular function is exactly
\[
 M(t)=(1+q\sin t)^{-1}
       \frac{P_{\pi+t}(x)}{P_\pi(x)}
       \bigl(P_{\pi+t}(y)/P_\pi(y)\bigr)^{1/2},\quad M(0)=1.
\]
For each ideal-angle Poisson log the first derivative is
bounded by \(1/\eta\), and the second by \(3/\eta^2\):
differentiate \(-\log D_\theta\) and use
\(|D_\theta''|\le R_i^{-1}\), \(D_\theta\ge R_i/2\).
The log derivatives of the remaining factor
\((1+q\sin t)^{-1}\) are bounded by \(4/3\) and 4 because
\(|t|\le1/4\). Hence
\(|(\log M)'|\le2/\eta,\ |(\log M)''|\le5/\eta^2\);
\(M\le e^2<8\), and \(|M''|\le9e^2/\eta^2<67/\eta^2\).
Consequently the t,-t average of M differs from one by
at most \(34t^2/\eta^2\).
The same average of EFM differs from one by at most
\(300(r^2+t^2)/\eta^2\): add the M error to
\(8(|E-1|+|E||F-1|)\), using \(|E|\le 1+5/8\).
This estimate does not require F itself even.

Both full-line integrals of the Lorentz profile without
the factor \(1/(2\pi)\) are elementary:
\(\int r^3/(r^2+t^2)^2dt=\pi/2\),
\(\int t^2r^3/(r^2+t^2)^2dt=\pi r^2/2\).
Thus the actual inner error is at most
\(8\pi\sqrt\pi B\cdot200h^3/\eta^2<200h^3/\eta^2\).
The missing leading profile outside \(|t|\le\eta\) is
bounded using \(\int_{|t|>\eta}r^3/t^4\,dt=2r^3/(3\eta^3)\),
which fits the final \(10h^4/\eta^3\) term. All estimates are
uniform in the retained sites and refer to the original positive
physical cutoff, not a numerically recognized coefficient.
