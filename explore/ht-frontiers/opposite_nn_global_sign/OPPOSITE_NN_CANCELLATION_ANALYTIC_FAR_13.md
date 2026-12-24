# Analytic reciprocal far onset at |u|/A = 13

For the physical quartic cancellation NN label (N,N,N,N,D,N), original exterior N,N,D, the full normalized reciprocal quotient is strictly bounded by
   −E*(v)+2K*(v) < −v/3000 for 0<v≤1/26.
Thus Aρ(Ax)<−1/(5,760,000 |x|⁴) for |x|≥13. This is a strict analytic improvement on the prior onset 50; no statement inside the remaining intermediate density gap follows.

## Joint angular control with the true Wick sign

Use the exact triangle formula and let U have Beta(5,3/2) law, r be uniform on [−1,1], σ be uniform on the two signs. Put L=2[(1−U)r−σUc], M=(1−U)r²+U, C=(β−1)Uv², A₀=1+C+Mv². The two opposite angular reflections jointly pair Q=A₀±vL. The Wick average subtracts at least 3C A₀^(−5/2) by convexity. For the bare pair, its positive even binomial series after the constant term has first coefficient (15/8)(vL)² A₀^(−7/2). All successive coefficient ratios in this residual are at most 21/16, and |vL|/A₀≤2v≤1/13. Consequently the total angular correction relative to the signed central term is at most (15/8)v² E[L²]/(1−(21/16)/169). Here E[L²]≤100/39 by the Beta moments and c²≤1. The normalized positive native pin mass is K*(0)=40/2079, so the resulting added error in K* is strictly <.094v².

Because 0≤M≤1, the signed central term is at most (1+C)^(−3/2)−3λ C(1+C)^(−5/2), with λ=(1+v²)^(−5/2)≥5/6. Its defect from one is at least 1−(1+C)^(−4). To see this, multiply the desired inequality by (1+C)^(5/2) and use (1+C)^(−3/2)≥1−(3/2)C≥1−(3λ−1)C. This monotone lower for the defect lets us discard complementary native sectors with no loss of sign.

## Positive native loss and exact elementary scalar

Use the previously audited far native layer t≤1/50, 0<W=tR<1, 1≤V≤min(2,1/W), where W is distinct from the Beta variable U. There β−1=4(1−t)R/α≥3W/t, and √R/α≥(49/50)√(W/t). The truncated native law obeys K_t(W/t)/t≥(2/3)k₀,₂(W). Indeed its three multiplicative factors relative to k₀,₂ exceed 23/25, 99/100 and 11/15: the first is (1+tW)^−4, the second (tV+(1−t)^2)^−3/2≥(1+t²)^−3/2, and for the phase factor use Φ((49/50)^2 x)/Φ(x) bounded below by its value at x=1 as in the prior decreasing scaled-phase argument. Its loss at x=1 is ≤2√[1−(49/50)^2]<2/5, while Φ(1)>3/2. The product of those three lower constants exceeds 2/3.

The truncated positive moment has the exact improvement
   ∫₀¹ W k₀,₂(W)dW = (5/(12π))(16/315)(9π/64−1/6) > 37/20000.
Indeed ∫₀¹ xΦ(x)dx=3π/32, while integration by parts and x=sin²θ give ∫₀^(1/2)xΦ(x)dx=−3π/64+1/6. All comparisons can use π>157/50. Also E√U=945·10395π/(2048·720·24)>87/100.

Integrating the monotone defect over the retained t interval reduces to
   √(3WU) v ∫_{150WU v²}^∞ x^(−3/2)[1−(1+x)^−4]dx.
The full scalar is 35π/16 by integration by parts and Beta(1/2,9/2). The omitted interval endpoint is at most 75/338. The cubic Taylor majorant 1−(1+x)^−4 ≤4x−10x²+20x³ gives omitted mass ≤√a[8−(20/3)a+8a²], where a=75/338 (integrate the nonnegative majorant up to the maximal endpoint). Use √a<59/125 to bound the retained scalar below by 18/5. The prefactor in the triangle is (8 CΓ/π)√R/α before normalized angular averaging, with CΓ=1024/3465. The resulting K* defect is strictly larger than
   (5/4)(49/50)(2/3)(17/10)(2048/3465)(87/100)(18/5)(37/20000) v > .00475 v.
The inequalities use 4/π>5/4 and √3>17/10. Therefore K*(v)−K*(0)<−.00475v+.094v².

The exact pinned cancellation and previously proved convex Jensen active bound E*(0)−E*(v)<.05v² give −E*+2K*<−.0095v+.238v²<−v/3000 at v≤1/26. Finally 4Aρ(Ax)=∫v² p_tent(|x|v)(−E*+2K*)dv; ∫₀^(1/2) y³p_tent(y)dy=1/480 gives the stated bound. Nothing in this proof assumes an empirical or monotone sign beyond the specified domain.
