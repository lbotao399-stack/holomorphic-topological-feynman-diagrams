# Negative compact renormalized J bin up to b=10^-4

Same fixed reflected a=−1 Gaussian and true native normalization as MIXED_EAR_DN_GAUSSIAN_J_SMALL_B_AND_SHAPE_DERIVATIVE.md. This strengthens the first-bin margin without numeric integration. For 0<b≤r=1/10000,
\[
j(b)<-\mathcal B_1(b)/20,\qquad
-18r^{3/2}\le\int_0^r j(b)\,db\le-r^{3/2}/1200.
\]
In particular the concrete interval [−0.000018,−1/1200000000] is an enclosure for this partial contribution only, not total compact J.

For the active derivative change variable L=bλ/w before differentiating. The minus phase exp(−4wL) is then fixed. Put d=θ(1−θ), Q=L/(L+d). At w=1 each actual Gaussian angular derivative is bounded by (7/2)Q/(L+d)^{1/2}, from the prefactor (Q/2), Q derivative (≤Q), and mean derivative (≤2Q). Keep the fair factor and use
\[
\int_0^1\frac{L\,d\theta}{(L+d)^{3/2}}=\frac{\sqrt L}{L+1/4}\le4\sqrt L.
\]
This follows from the elementary antiderivative with θ−1/2 as argument. Pair reflected angles; the even average of Fθ⁴ never exceeds 41/16 (its maximum is at an endpoint). Consequently |dot Dflat|≤(1435π/1024)√b < (9/2)√b by B(3/2,7/2)=5π/128. Passing the derivative under the λ integral follows from this integrable √λ envelope at nearby w, with a constant enlargement; the separate derivative of the common damping vanishes at equality and is dominated by a λ weight against (1+λ)^−5.

For the undifferentiated Dflat at b≤1/100, keep λ≤1. Both means have modulus ≤1, Q≤1, (L+d)^−1/2>19/10, and both phases are at least 1−4b≥24/25. Use ∫Fθ⁴dθ=121/80, the common fair average of the two lower bounds, and ∫₀¹(1+λ)^−5dλ=15/64. Then Dflat>(121/80)(24/25)(19/10)(1/3)(15/64)>1/5.

For the primitive at equality one has |hbar(μ)|/√L≤|μ|/√d, |∂w hbar(μ)|/√L≤1/√d. Bound the fixed-L value by 2Fθ³/√d; bound the fixed-L derivative by 6Fθ³/√d using 4L exp(−4L)≤1 and coefficients 1,1,2,2 from the two rays. The rational relative derivative adds at most 8Fθ³/√d. The even average of Fθ³ is at most 7/4, ∫d^−1/2=π, and ∫(1+L/b)^−4dL=b/3. Thus |Pflat|<4b, |dot Pflat|<26b. These bounds are for the physical signed primitive before taking differences, not for a favorable sector alone.

It follows U>1/5−4b>0 and dot U−U/2<−1/10+(9/2)√b+28b≤−0.0522<−1/20. The established 0≤∂w B≤B/2 gives j<−B/20 as there is no subtraction below b=1. For the other endpoint, Dflat≤(41/16)π/4<3, hence |U|<4 and |dot U|<1. Thus |j|≤5B≤30√b, giving initially absolute bound 20r^{3/2}; sharpen it using B≤2b+4√b≤(201/50)√b to obtain |j|≤(201/10)√b<27√b, giving 18r^{3/2}. The signed upper uses B≥√b/40 and direct integration. All numerical comparisons follow from π<22/7 and finite rational products.