# Unequal source norms: exact pole–log germ and lateral discontinuity at the first positive obstruction

For unequal q(a),q(b), write T=π/√det Q and let B(v) be the analytically continued Borel transform along 0<v<T. In a sufficiently small punctured slit disk about T it has the exact local form
B(v)=P/(1−v/T)+L(v) log(1−v/T)+H(v),
where P is the already computed nonzero real radial residue, and L,H are holomorphic in a full small disk about T. The logarithm is real on the incoming real segment. Thus the upper-minus-lower lateral value on real v>T sufficiently close to T is −2πi L(v), independently of the simple-pole term. No global lateral summation assertion is made.

## Exact local coefficient from the integral
The only two responsible reciprocal-primary branch terms are the perpendicular n=1 pair terms. For source i, let M_i=q(i), A_i(u)=Σ a_{i,n}u^n be its null prefactor, K_i=4πη_i/(2πλ_i)² its Borel geometry prefactor, and widehat A_i(w)=Σ a_{i,n}w^(n+1)/(n+1)!. In its exact Borel integral substitute y=v t/T. The term before coefficientwise-real projection becomes
K_i∫₀^{v/T} e^(−M_i T y) widehat A_i(v−Ty) [(1−y)^−3−(1+y)^−3] dy.
This uses the exact identity 2y(3+y²)/(1−y²)^3 = (d²/dy²)[y/(1−y²)] = (1−y)^−3−(1+y)^−3. Taylor expand the analytic numerator at y=1 through quadratic. Its constant value vanishes to first order in v−T since widehat A_i(0)=0; the integrated cubic/double poles therefore only give a simple pole in v. The integrated quadratic term gives the claimed logarithm, and the remaining integrand is holomorphic across y=1 and its endpoint, so contributes a holomorphic H. All other reciprocal terms are locally normal and holomorphic near T by the established finite-cut avoidance.

In particular the exact holomorphic logarithm coefficient is the coefficientwise-real projection of
−(T²/2) Σ_{i=a,b} K_i e^(−M_i T) ((∂_w+M_i)²widehat A_i)(v−T).
Its explicit value at the threshold, for Q=[[A,C],[C,B]], is
L(T)=−π[(A+2C)²−AB]/(4A²) · [e^(−q(b)T)−e^(−q(a)T)].
Thus the first obstruction has genuine nonzero constant logarithmic monodromy for all unequal-norm Grams off the quadratic locus (A+2C)²=AB. For example Q=diag(1,4) is a definite nonzero case. At Q=I the constant vanishes despite the genuine pole; vanishing there does not decide the higher powers in L(v).

## Simplification audit
Let α,β,γ be the complex orthonormal source variables and δ=α−β. The two normalized prefactors share the derivative identity A_i′(0)/A_i(0)+2M_i=αβ·conj(δ)/δ. Indeed, after stripping (1+M_i u)^−2, their common numerator is proportional to (1+M_a u)β+(1+M_b u)α and the common denominator is p_a(1+M_b u)²−p_b(1+M_a u)². Logarithmic differentiation simplifies to the displayed identity using M_a=|α|²,M_b=|β|². By the perpendicular phase relation the prefactors in the sum obey K_a A_a(0)=−(4 detQ/π)U, K_b A_b(0)=+(4 detQ/π)U, U=γ/(8δ). In coordinates δ=√A real, β=(C+i√detQ)/√A and γ=(1−i(A+C)/√detQ)/√A, direct multiplication gives
Re[U·αβ conj(δ)/δ]=[(A+2C)²−AB]/(8A²).
With T² detQ=π² this yields L(T). The lateral sign follows from arg(1−v/T) tending to −π from the upper v-plane and +π from the lower v-plane.
