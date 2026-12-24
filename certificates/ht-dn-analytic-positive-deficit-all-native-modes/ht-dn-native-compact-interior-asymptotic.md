# Native compact-interior profile and eventual logarithmic curvature

For any fixed compact interval I contained in (0,1), the exact positive native covariance polynomial satisfies
  g_j(X)/g_j(1) -> (2-X)/X^3
uniformly on a fixed complex neighborhood of I, after shrinking the neighborhood if needed. Hence the convergence with its first and second X-derivatives holds on I. In particular log(X rho_j(X)) has strictly negative second derivative in log X throughout I for large enough j. This is a fixed compact interior theorem, not uniform at the moving endpoints and not a whole-regional unimodality theorem.

## Direct positive coefficient transform

The all-mode positive triangular numerator gives the following positive q-coefficient representation. Let N=2j+3, s(q)=sqrt(1-q) with s(0)=1, t(q)=(1-s(q))/2, A=s^-5, B=s^-4 and B_X(q)=1-X+Xt(q). Then
  rho_j(X) = C_j [q^j] {
       (N X/2)(A+B) B_X(q)^(N-1)
        +(A/2+B) B_X(q)^N },
  C_j=(48/5)(2j)!/(2j+3)!.
To see it, insert the positive rising-factorial numerator coefficients in the native beta inversion. The second term sums all k with the binomial identity for B_X^N. The first uses k binom(N,k)=N binom(N-1,k-1), which shifts the t-power and produces N X. Terms outside the original k<=j+1 range cannot contribute to [q^j] since t starts at q^1. Thus the coefficient representation applies also for complex X without positivity assumptions there.

## Exact unique saddle and analytic compact control

The exponential factor is B_X(q)^(2j) q^(-j). Its stationary condition 2q B'_X/B_X=1 has the real solution
  s_* = X/(2-X), q_* = 4(1-X)/(2-X)^2,
  B_* = 2(1-X)/(2-X), and B_*^2/q_*=1-X.
This solution is unique on 0<q<1 because the condition reduces algebraically to X=(2-X)s. The second angular derivative has magnitude
  sigma_X^2 = (q d_q)^2 (2 log B_X(q)) at q=q_* = 1/(2s_*^2).
For example q d_q(2 log B_X)=Xq/(2s B_X); differentiating once more at the saddle gives 1/2+q_*/(2s_*^2).

For real X in I, B_X(q)=1-X+Xt(q) has strictly positive constant and degree-one coefficients, and every higher coefficient is nonnegative. Thus for every theta not zero modulo 2pi,
  |B_X(q_* exp(i theta))| < B_*.
Equality in the triangle inequality would require both constant and degree-one terms to have the same phase, forcing theta=0. This is strict aperiodicity and gives a modulus gap uniform for X in I and theta separated from zero. Shrink a complex neighborhood of I so q_* stays analytic and uniformly within |q|<1, B_* stays nonzero, and the off-angle modulus bound for the ratio B_X(q_* exp(i theta))/B_* remains uniformly less than one. This follows from compactness and continuity and does not require the complex coefficients to remain positive. The contour q=q_*(X) exp(i theta) is a legitimate circle for these complex X as well.

For small theta, the phase with the stationary factor removed is
  phi_X(theta)=2 log(B_X(q_* exp(i theta))/B_*)-i theta
             = -sigma_X^2 theta^2/2 + O(theta^3).
It uses the analytic local logarithm based at theta=0. On the same suitably shrunk complex neighborhood, Re sigma_X^2 is bounded positively, so Re phi_X <=-c theta^2 near zero uniformly. Away from zero use the strict modulus gap rather than a logarithm, avoiding any zero of B_X there. The amplitude in the coefficient integral is
  (N X/2)(A+B)B_X^2 +(A/2+B)B_X^3
     = j X(A+B)B_X^2 + O(1),
analytic with uniform bounds after dividing by j. The central angular substitution theta=w/sqrt(j), dominated by the uniform Gaussian bound, gives
  rho_j(X) =
    C_j (1-X)^j [ sqrt(j)/sqrt(pi) *
      X s_* B_*^2(s_*^(-5)+s_*^(-4)) + o(sqrt(j)) ],
uniformly on a fixed complex neighborhood of I. For the Gaussian integral choose the branch sqrt(sigma_X^2)=1/(sqrt(2)s_*) continued from the real saddle. The coefficient integral outside a fixed central window is exponentially small, while its Taylor error after scaling tends uniformly to zero; this also proves the displayed uniform holomorphic asymptotic rather than merely a pointwise real one.

## Normalize and differentiate

Divide by (1-X)^(j+2) g_j(1), with the exact all-mode edge value g_j(1)=(48/5)(2j)!/[4^j j!(j+2)!]. Stirling gives
  (C_j/g_j(1)) sqrt(j)/sqrt(pi) -> 1/8.
The remaining amplitude simplifies exactly:
  X s_* B_*^2(s_*^(-5)+s_*^(-4)) / [8(1-X)^2]
    = (2-X)/X^3.
It is positive on I and nonzero on a smaller complex neighborhood. Cauchy estimates on fixed-radius disks inside the analytic neighborhood now give first and second ordinary X derivatives converging there; equivalently the logarithmic derivatives of g_j are uniformly bounded on I. The physical curvature is the second derivative in u=log X, not the second derivative in X:
  d_u^2 log(X rho_j(X))
    = -(j+2) X/(1-X)^2 + X (log g_j)'(X) + X^2 (log g_j)''(X).
The first term is strictly negative with size proportional to j uniformly on I; the remaining terms are bounded. This gives the asserted eventual strict sign. The radial derivative is also eventually negative on each fixed interior I, since d_X log(X rho_j)=1/X-(j+2)/(1-X)+(log g_j)'.

The compact hypothesis is essential here: at X->0 the saddle q_* approaches the square-root singularity 1 with 1-q_* of order X^2, while the saddle angular width has order X/sqrt(j). Thus this proof loses separation near X of order j^(-1/2). The separate scaled-left proof for X=z/j does not bridge the growing jX range. Near X=1 this compact saddle also degenerates as q_* approaches zero; a different scaled right-edge theorem is available but does not by itself fill all transitions to the fixed interior. No uniform-in-X full sign or Gaussian peak claim is made.
