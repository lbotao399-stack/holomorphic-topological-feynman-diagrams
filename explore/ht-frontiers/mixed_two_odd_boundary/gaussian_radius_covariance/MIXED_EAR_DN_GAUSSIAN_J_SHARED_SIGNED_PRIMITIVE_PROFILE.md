# Common radial contraction of the opposite primitive terms

For the actual fixed reflected a=−1 Gaussian, the normalized real residual combines the negative minus primitive \(S_-\) and the positive smoothing term \(-G_+\) on the **same** positive radial kernel, rather than paying separate worst cases. The contraction proves
\[
\int_0^\infty B(b)[S_-(b)-G_+(b)]db<.246,\qquad J<.951.
\]
This decreases the previous complete upper 1.166 by more than .2. No full sign or finite-width derivative sign is established.

## Same-radius angular cancellation before taking the positive part

Use \(s=\sqrt L\), \(y=2\theta-1\in[0,1]\), \(d=(1-y²)/4\), \(Q=L/(L+d)\), \(q=Qy²\), and \(k_b(s)=(1+s²/b)^{-4}\). Write \(I(q)=\int_0^1 e^{q(1-t²)}dt\), \(C_y=3y+y³/4\), \(Y_y=2+9y²/2+y⁴/4\). The previously derived exact signs and reflected ray measures give one common signed profile:
\[
S_-(b)-G_+(b)=\int_0^\infty k_b(s)Z(s)ds
\]
where
\[
Z(s)=\int_0^1\left[(2+3y²/2)\{h(1)-h(\sqrt Q)\}
-e^{-4s²}\sqrt Q e^{-q}\{Y_y-C_y y[I(q)+1-Q]\}\right]dy .
\]
There are no extra factors of two: reflected angular measure dy/2 cancels dL/√L=2ds. The second integrand is nonnegative before its minus sign. This is the actual original correlated radius; do not replace the two terms by profile suprema at different radii.

At each of 512 s bins on [0,4], integrate angular upper of the smoothing and angular lower of the minus attenuation on the **same** 256 positive angular boxes, subtract, then take the positive part of the resulting bound for Z. No pointwise negativity is inferred from representative radii. A useful exact lower breakup of the minus polynomial is
\[
Y_y-C_y y[I(q)+1-Q]
=(2-3y²/2-y^4/4)+(Q-[I(q)-1])C_y y.
\]
The first term decreases in y. Sign-aware interval multiplication treats the second, and the independently established positivity lets the lower cancel at zero if needed. Evaluate I(q)-1 by its nonnegative Taylor moments through degree 8, with numerator moment recurrence \(M_n=2nM_{n-1}/(2n+1)\) and tail \(<3/9!\). The original Gaussian and h bounds use the directed alternating-series primitives and exact fixed-point rounding from the earlier plateau checker.

## Radial tails and actual carrier mass

For s≥4 omit only the known negative term; then \(h(1)-h(\sqrt Q)\le e^{-Q}d/(2s²)\), with e^−Q<.38, and \(\int_0^1(2+3y²/2)d\,dy=23/60\). The tail positive bound with k≤1 is therefore <.018209. At b≤1 or b≤4 use monotonic k at the lower s endpoint with respective b=1 or 4, after the whole angular subtraction; the analytic tail uses \(k_b≤b^4/s^8\) and is ≤\(5b^4/(16·9·4^9)\). Adjacent standalone MIXED_EAR_DN_GAUSSIAN_J_SHARED_SIGNED_PRIMITIVE_PROFILE_REPLAY.js passed the directed fixed-point upper guards .270 globally, .191 for b≤1, .205 for b≤4 (totals 269102098, 190554562, 204154226 over 10^9). Single exact Node run nice −n 19 took about one second.

Using the actual correlated B masses \(\int B<.991\), \(\int_0^1 B>.135\), and \(\int_1^4 B>.18\), the whole common contribution is bounded by \(.270(.991)-(.270-.191)(.135)-(.270-.205)(.18)=.245205<.246\). The other retained pieces are the positive principal <.49388487, \(CP<.495(.4679)\), and adverse Gaussian \(G>.020\); using the unrounded common upper gives \(J<.95070037<.951\). Neither negative profile is assumed to dominate alone, and the positivity of the omitted shape factors is used only in the proven direction.