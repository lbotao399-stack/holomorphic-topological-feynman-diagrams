# Complete logarithm classification at the first unequal-norm positive Borel obstruction

For Q=[[A,C],[C,B]] SPD with q(a)≠q(b), put T=π/√det Q and E=e^(−q(b)T)−e^(−q(a)T)≠0. Let α,β,γ be the orthonormal complex source variables, δ=α−β, U=γ/(8δ), W=αβ·conj(δ)/δ. The whole holomorphic log coefficient of the local Borel germ is explicitly
L(v)=−2π E · Re_coeff[U W exp(W(v−T))],
where Re_coeff means averaging a holomorphic function with its coefficientwise complex conjugate, not pointwise real part away from real v. In particular the log germ is **never identically zero** at an unequal-norm first obstruction.

The constant L(T) vanishes exactly on (A+2C)²=AB. Within the SPD cone this means, after putting c=C/A, the two branches B/A=(1+2c)² with c<−1 or c>−1/3. At every one of these points L has a simple zero at T, with exact first derivative
L′(T)= [π q(a)q(b)/(4A)] E ≠0.
At the square Q=I this gives L′(π)=(π/2)(e^−π−e^−2π). Thus the square and all other candidate loci have a simple pole plus a nonzero (v−T)log(1−v/T) term, not a pure pole. When L(T)≠0 the usual constant-times-log leading branch remains.

Proof of full simplification. Factor the exact null partial fraction as
A_i(u)=A_i(0) H(u)/(1+M_i u)²,  M_i=q(i),
where H is common to both source branches and normalized H(0)=1. The numerator ratio is 1+n u, n=(M_a β+M_b α)/(α+β)=αβ conj(α+β)/(α+β). The common denominator ratio is 1+d u+e u², with
d=2(M_b p_a−M_a p_b)/(p_a−p_b)=n−W,
e=(M_b²p_a−M_a²p_b)/(p_a−p_b)=−nW.
These identities follow from p_a=4α²,p_b=4β² and straightforward factorization of α²−β². Consequently H(u)=1/(1−W u) exactly, including any cancellation of numerator factors at remote complex u.

If widehat A_i(w)=Σ a_{i,j} w^(j+1)/(j+1)!, then the coefficient of w^n/n! in (∂_w+M_i)²widehat A_i is a_{i,n+1}+2M_i a_{i,n}+M_i²a_{i,n−1} (a_{i,−1}=0). The ordinary generating identity (1+M_i u)²A_i(u)=A_i(0)/(1−Wu) now reduces it to A_i(0)W^(n+1). Therefore (∂_w+M_i)²widehat A_i=A_i(0)W e^(Ww). Substitute into the exact local pole–log coefficient and use the perpendicular prefactors K_aA_a(0)=−(4detQ/π)U and K_bA_b(0)=+(4detQ/π)U; this gives the full formula.

The earlier explicit Re(UW)=[(A+2C)²−AB]/(8A²) gives the zero locus and SPD inequalities. For δ=√A real, Im W=√detQ(A+2C)/A, nonzero whenever q(a)≠q(b), and Re U=1/(8A)>0. If Re(UW)=0, write UW=iY with Y nonzero. From Re(iY/W)=Y Im W/|W|²=1/(8A), it follows that Re(UW²)=−Y Im W=−|W|²/(8A)=−q(a)q(b)/(8A). This proves the stated derivative and the absence of pure-pole exceptions. Lateral jumps near T are consequently nonzero even on the quadratic locus (there they vanish linearly at the threshold itself). No global continuation or lateral summability beyond the previously proved local slit germ is inferred.
