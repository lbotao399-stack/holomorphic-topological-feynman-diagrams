# Even antipodal height trees: no logarithmic resonance and exact N4 example

Use the actual signed one-moving-height zero-cycle tree with N=2k≥4, two direct arms, the other arms subdivided, an exposed antipodal pair +i,−i and all remaining unmoved pins strictly in the right semicircle. The spectral conventions are fixed by the cut formula below. Let d∈{0,1,2} count exposed direct arms, T=1−q, ε=1+σ and D=1+σ q=ε+(1−ε)T. Fix the local D root positive for ε,T>0.

## No-log theorem in this family

The inactive Dirichlet total is A=k+1/2−d. In local coordinates r=Σ Re(z_i)x_i and y=Im Z, with inactive shares x_i, the leading density on r≥0 is r^(A−1) times an analytic factor in (r,y), uniformly in the compact inactive angular simplex and with its fixed integrable Dirichlet angular weight. This is because both active shares stay uniformly close to 1/2. Polar integration at T=r²+y² therefore gives T^(β−1) times an analytic function of √T, where β=(A+1)/2=(k+3/2−d)/2 is an odd quarter. The leading radial coefficient is strictly positive.

For even N the exact rational reduction after v=e z²/(1−z²), e=ℓq, is polynomial plus poles in 1−(1−e)z² of integer order. Its coefficient of K(e)=atanh(√(1−e))/√(1−e) is rational in e with poles only at e=0,1 (the retained polynomial factor (1−ℓ)^p does not affect this). This follows by polynomial division in z² and the denominator-power reduction; all divisions are by powers of e or 1−e. On the negative-axis cut these coefficients are evaluated at e=−σq, so that 1−e=D. Consequently the spectral kernel near ε=T=0 is a finite sum of analytic multipliers times D^(−h−1/2), h a nonnegative integer. The complement of the local T cutoff is analytic in ε because D stays clear of zero and the endpoint bound at q=0 is integrable, uniformly for σ in a disk about −1.

With t=(1−ε)T, every local monomial is a multiple of ∫₀^cutoff t^(β−1+n/2)(ε+t)^(−h−1/2) dt. Its branch power is ε^(β−h−1/2+n/2), possibly with further integer shifts from analytic factors; a logarithm could only occur when this exponent is an integer. It never is: all are odd quarters. This expansion can be justified by the incomplete beta representation or by an outer binomial expansion starting at t=2|ε| and inner scaling; resonance is precisely the occurrence of a t^−1 integrand in the expanded primitive. The local density and kernel have convergent Taylor germs, and their tails can be controlled to arbitrary order by increasing the truncation on a smaller fixed cutoff. No local logarithm occurs, even a subordinate one. The restored height prefactor Hℓ^(3/2)=±ℓ√(1−ℓ) adds a half power and cannot introduce logs. This theorem does not apply to other pinch strata or nonantipodal geometries.

## N4 fixed-chord example, exact cut and coefficient

At N4 put both direct pins at +i,−i and the remaining unmoved subdivided pin at 1. In particular the ordered conjugate chord is −2i, or +2i upon reversal; these choices do not affect the scalar coefficient. Let e=−σq in the cut. The exact stripped spectral scalar, whose Euclidean upper-minus-lower discontinuity carries the additional −2πi convention, is
C₄(σ)=Γ(3/2)/2 ∫ W (1+σq)^−1/2 [(4+e/2)/(1−e)^2 − (3/2)(1+σ)(2+3e)/(1−e)^3].
To derive this directly, in the Euclidean v integral (where e=ℓq), the j=1 numerator is v−1/2 at r=3/2, and j=0 numerator is −v² at r=5/2 with factor (1−ℓ). Both share (1+v)^−2. Under v=e z²/(1−z²), write Y=z², a=1−e. The rational numerators over (1−aY)^2 are respectively
(2/e)[eY(1−Y)−(1−Y)^2/2],
and −2Y²(1−Y).
If P is either displayed numerator, the K(e) coefficient in its z integral is P(1/a)/2−P′(1/a)/a: use the Laurent polynomial division at Y=1/a and ∫₀¹(1−az²)^−2 dz=(2e)^−1+K(e)/2. This gives the terms (4+e/2)/a² and −(2+3e)/a³ respectively, with gamma ratio 3/2. Finally K(e) has spectral density 1/[2√(1+σq)], and evaluation of the rational coefficients at the Euclidean cut uses e=−σq, not e=σq.

The bracket above equals (9/2−D/2)/D²−(3/2)ε(5−3D)/D³. The inactive pin at 1 gives A=1/2, β=3/4. Its r coordinate is its share, with measure r^−1/2 dr. The exposed midpoint product is 1/2 and dy has simplex Jacobian 1/2. The polar density angular factor is B_E(1/2,1/4)/2, so B=B_E(1/2,1/4)/8. The first density term is BT^−1/4.

Now the leading D^−5/2 and ε D^−7/2 terms have the same local exponent −7/4. Their combined coefficient is exactly
Γ(3/2) B [9 B_E(β,5/2−β)−15 B_E(β,7/2−β)]/4
= −3Γ(3/2) B B_E(3/4,7/4)/8 <0,
using B_E(β,7/2−β)/B_E(β,5/2−β)=1−2β/5 at β=3/4. Direct scaling of the two cutoff integrals justifies these coefficients because both scaled beta integrals converge at the upper endpoint; terms from the next density power gain at least 1/2, and terms with a lower D pole gain one. Restoring Hℓ^(3/2)=±ℓ√(1−ℓ) therefore gives a genuine unnormalized ε^−5/4 leading power with nonzero coefficient on either height sheet and either fixed direct-chord orientation. The Euclidean discontinuity multiplies by the fixed −2πi and the chosen vertex normalization; no such nonzero constant converts the power to a log.

## Independent rational-recurrence check and complete minimal orientation table

The e sign follows without complex radicals from K(e)=(1/2)∫₀∞ dy/[(y+e)√(1+y)], substituting y=z^(−2)−1 in its Euclidean z integral. With e=ℓq, its Stieltjes jump at ℓ=−σ evaluates y at σq, giving 1/[2√(1+σq)] (the q scale cancels against the delta Jacobian), while the rational prefactors are evaluated at e=−σq. Their rational pieces have no ordinary cut for σ>0. This pins the sign from the original Euclidean germ rather than choosing it near σ=−1.

To verify the two rational coefficients without the Laurent evaluation method, let I_n=∫₀¹ z^(2n)(1−az²)^−2 dz, J_n=∫₀¹ z^(2n)(1−az²)^−1 dz. Then I₀=(2e)^−1+K/2, J₀=K, I_n=(I_(n−1)−J_(n−1))/a, and J_n=(J_(n−1)−1/(2n−1))/a. The K coefficients in I₀,I₁,I₂,I₃ are 1/2,−1/(2a),−3/(2a²),−5/(2a³). Insert the two original signed N4 Wick numerators after v-to-z substitution, expanded in Y=z²:
−1/e+(2+2/e)Y−(2+1/e)Y² and −2Y²+2Y³.
The K coefficients are exactly (4+e/2)/a² and −(2+3e)/a³, as above.

For every physically valid N4 antipodal orientation, d=0,1,2 yield β=7/4,5/4,3/4. The exact positive density coefficient in all three is
B=2^(−d−1)·Beta(1/2,A/2)·[∏_i Γ(αᵢ)(cos θᵢ)^−αᵢ]/Γ(A),
where i runs over the inactive pins. The angular beta integrals converge because A>0 and each inactive pin lies in the open right semicircle. The same two-term endpoint calculation gives the coefficient
(3/2)Γ(3/2) B (β−1) Beta(β,5/2−β)
of ε^(β−5/2) in the normalized cut. No subleading density terms contribute at this exponent. Thus the restored physical leading powers are ε^(−1/4), ε^(−3/4), ε^(−5/4), respectively, and the stripped signed scalars have respective signs plus, plus, minus. No literal complex sign is assigned before removing the chord and sheet.

For the first odd N in the N≥4 family, N5, d=0 gives the previously frozen leading log, d=1 has β=3/2 and a mandatory simple pole of normalized coefficient −B/6, and d=2 has β=1 and κ₁=−(u₁+u₂)/π<0, yielding a simple pole of coefficient −Bκ₁/6>0. In the last two cases the first contributing effective radial exponent is b=3/2 and the multiplier is exactly c₂ Beta(3/2,1)(−1/2)_2/(1/2)_2=−1/6. The B formula above also applies to these N5 cases with the appropriate inactive A and shapes. This is the complete minimal N4/N5 leading classification in the exposed-pair antipodal geometry; it does not require extending the underlying graph theorem to N3.
