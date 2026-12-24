# General fixed-geometric broad-width designs: provable upper rates

Scope: Gaussian active rank-five averaged DD/NN ratio, a compact nonnegative normalized exterior probability on dimensionless u∈[0,1], independent worst-case absolute error ε at each ratio reading. Let r≥2 be fixed and use squared inverse widths z_j=c^j z, j=0,…,r−1 and fixed c>1. Let M_k=∫u^(2k)dμ and J_k=∫u^(2k)log(u²)dμ, with finite uniform bounds for each fixed k. Then the first moment M_1 has worst-case estimators with these errors:
  r=2m: O(ε^(m/(m+1)) |log ε|^(1/(m+1)));
  r=2m+1, m≥1: O(ε^(m/(m+1)) |log ε|^(−1/(m+1))).
These are upper bounds, not a minimax generalization. The preceding one-, two- and three-reading notes establish matching lower rates only for their stated designs.

## Exact columns built from the readings

Write qhat_j for observed ratios. Let ℓ_(i,k) and b_(i,k) be the Laplace kernel constants in z^k log z and z^k. The gap a_k(q)=ℓ_(D,k)−q ℓ_(N,k) satisfies a_k(1/2)≠0 at every k, by the exact plus coefficient signatures. Write b_k(q)=b_(D,k)−q b_(N,k). At any fixed truncation K the exact identity T_D−qhat_j T_N=(q_j−qhat_j)T_N, after division by z_j, gives the observation vector
  Y_j=g_N(qhat_j−1/2)/z_j
     =Σ_(k=1)^K [A_(k,j) J_k + B_(k,j) M_k] + O(z^K(1+|log z|)+ε/z),
  A_(k,j)=z_j^(k−1) a_k(qhat_j),
  B_(k,j)=z_j^(k−1)[a_k(qhat_j) log z_j+b_k(qhat_j)].
The error is uniform over the profile class and for fixed r,K,c. Previously validated tail expansion to arbitrary order supplies the stated quantitative remainder: subtract through Laplace tail degree u^(−K−1); the residual O(u^(−K−2)) has a Taylor remainder O(a^(K+1)(1+|log a|)) after splitting at u=1/a, and ∫u^(2K+2)|log(u²)|dμ is uniformly bounded. The constants b_(i,k) are fixed kernel data, available as finite-part moments by this subtraction; the construction treats them as known or computable, not nuisance profile moments.

For each complete pair of columns replace it for conditioning purposes by A_k/z^(k−1) and (B_k−(log z)A_k)/z^(k−1). As z,ε→0 these columns tend across j to a_k(1/2)c^((k−1)j) and c^((k−1)j)[a_k(1/2) j log c+b_k(1/2)], respectively. They are precisely common nonzero column scalings and additions of the exponential-polynomial sequence pair λ^j,jλ^j, λ=c^(k−1). The resulting square matrix of pairs has nonzero determinant: a vector in the transpose kernel would form a polynomial P(X)=Σ_(j=0)^(r−1) v_j X^j with both P(λ)=0 and λP′(λ)=0 at each distinct λ. The total mandated multiplicity exceeds the degree unless P=0. The argument also works with one terminal singleton exponential column, imposing one simple zero at the last distinct λ. Thus the contrast solving against these conditioned columns is uniformly bounded, independent of profile and observation errors for small z,ε. Isolating M_1 assigns target 1 to B_1 and zero to A_1, so subtracting log z on that column does not affect the target.

## Even and odd counts

For r=2m choose K=m. Use a contrast w satisfying w·B_1=1 and annihilating A_1 and all A_k,B_k for 2≤k≤m. Then w·Y estimates M_1 with error O(z^m(1+|log z|)+ε/z). Optimize with z proportional to (ε/|log ε|)^(1/(m+1)), giving the even-count rate.

For r=2m+1 choose K=m+1. Use the complete m pairs and as the extra column B_(m+1)/(z^m log z), which tends to a_(m+1)(1/2)c^(mj). Impose the same target for M_1 and annihilate this extra column as well. The sole retained nuisance is J_(m+1) w·A_(m+1). Since B_(m+1)=(log z) A_(m+1)+C with each entry of C=O(z^m), exact annihilation and bounded weights give w·A_(m+1)=O(z^m/|log z|). The next-order response remainder O(z^(m+1)(1+|log z|)) is smaller. Thus the error is O(z^m/|log z|+ε/z); choose z proportional to (ε |log ε|)^(1/(m+1)), giving the odd-count upper rate. The dimensionless optimal z here translates to L=A/sqrt(z). All rates concern any fixed r and c as ε→0; no uniform conditioning in r or c→1 is asserted.

