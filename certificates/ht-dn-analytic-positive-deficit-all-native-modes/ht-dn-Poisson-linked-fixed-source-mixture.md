# Actual even-Poisson-linked DN ratio: a structural large-source one-peak theorem

This concerns the linked Gaussian pin-carrier response at FIXED b>0 while the observation ratio w varies. Put lambda=2b and p=wb. The exact native even-Poisson weights are exp(-lambda) lambda^(2j)/(2j)! (j>=0), in the same normalization as the regional physical pin computations. Every individual mode uses its original unnormalized deficit and density. These are not the freely chosen positive response weights of the two-mode counterexample. For all sufficiently large fixed b, the actual linked elasticity has one ordinary maximum, with strict increasing and decreasing slopes on the two sides. This proves no result for every intermediate b or for the derivative along a path varying b with w.

## Exact linked normalized ratio and derivative scope

Define R_j(p)=delta_j+int_0^1 A(pX)rho_j(X)dX and Q_j(p)=int_0^1 G(pX)rho_j(X)dX, where A(p)=E[1-exp(-pT)], G=pA' for the actual scalar T~BetaPrime(3/2,1/2). Here delta_j=c_A,j-c_M,j, including delta_0=0, and c_M,j=int rho_j. The physical response part in question is
  B(w,b)=exp(-lambda) sum_(j>=0) lambda^(2j)/(2j)! R_j(wb).
At fixed b, its log derivative w.r.t. w is exactly
  Xi_lambda(p) = [sum u_j Q_j(p)]/[sum u_j R_j(p)],  u_j=lambda^(2j)/(2j)!.
This is a ratio of sums of the physical numerator and denominator, not a linear combination of the individual elasticities. Every term is nonnegative; delta_j>0 for j>=1 and all weights positive at b>0, so the mixed deficit is positive. At b=0 the response degenerates at p=0. If instead b varies at fixed w, its log derivative picks up a Poisson-score term:
  b partial_b log B = -lambda + [sum (2j)u_j R_j]/[sum u_j R_j] + Xi_lambda.
The present theorem does not cover that derivative or the coupled total DN observable incorporating other signed carrier terms.

Let mu_lambda be the Poisson(lambda) law conditioned on even index 2j, so mu_lambda(j)=u_j/cosh(lambda), and put L=lambda/2. Write D_lambda=sum mu_lambda c_A,j for total active mass and define the r_lambda density on the scaled left variable by
  r_lambda(z)=D_lambda^(-1) sum mu_lambda(j) rho_j(z/L), 0<=z<=L,
and extend it as zero on real z>L. Set
  H_lambda(Lv)=1-(1/L)int_0^L (1-A(vz))r_lambda(z)dz,
  Gcal_lambda(v)=int_0^L G(vz)r_lambda(z)dz.
These identities come from dividing the exact denominator by D_lambda and changing variables X=z/L, yielding L Xi_lambda(Lv)=Gcal_lambda(v)/H_lambda(Lv). In particular this is still the original physical response normalization; it does not normalize each mode individually before mixing.

## Scaled linked density, concentration and uniform controls

The native left scaling and active beta expectation give
  rho_j(0) ~ C_r j^(-3/2), C_r=4/(5 sqrt(pi));
  c_A,j ~ C_A j^(-3/2), C_A=8/(5 sqrt(pi));
  rho_j(y/j)/rho_j(0) -> phi(y)=exp(-y)(1+2y)
uniformly on every fixed complex y-disk. The constants follow from the exact density at zero and the beta integral at the active endpoint, as in the positive-response mixture analysis. Also the exact positive Laplace representation gives
  rho_j(X) <= C j^(-3/2)(1+jX)e^(-jX), 0<=X<=1, j>=1,
with a uniform C, absorbing finitely small j into the bound. These are statements about the actual native rho_j already derived independently.

The even probability of a Poisson variable is (1+e^(-2lambda))/2 >=1/2. Standard exponential moment bounds therefore show j/L->1 under mu_lambda, with exponentially small tails for j<=L/2 and j>=2L. Such tails remain exponentially small after weighting by exp(C j/L) at any fixed C: for the upper tail use the Poisson exponential moment at a fixed strictly positive tilt, perturbed by C/L, and for the lower tail the factor itself is bounded there. It follows from the active asymptotic and boundedness of c_A,j that D_lambda~C_A L^(-3/2).

For real z>=0, on the good range j>=L/2 one has
  D_lambda^(-1) rho_j(z/L)
      <= C' (1+z/2)e^(-z/2),   0<=z<=L.
Indeed a=j/L>=1/2 and (1+az)e^-az is decreasing in a; j^-3/2/D_lambda is bounded. For j<L/2 the rho_j are uniformly bounded on [0,1], including the single j=0 polynomial. This contribution is O(L^(3/2)e^(-cL)) in supremum and in every fixed polynomial moment, after accounting for the interval of length L. Thus r_lambda has uniform global supremum and polynomial moment bounds.

For local complex z, extend r_lambda by the same polynomial series without the real cutoff. The positive beta-kernel coefficient formula for rho_j gives
  |rho_j(X)| <= (|X|+|1-X|)^(2j+3)
                      rho_j(|X|/(|X|+|1-X|)).
On |z|<=R at X=z/L this is <= C_R j^-3/2 exp(C'_R j/L) for j>=1 (j=0 is harmless). Therefore the bad Poisson tails are negligible also uniformly on compact complex z-disks. On L/2<=j<=2L the exact left scaled convergence applies with y=(j/L)z on a fixed disk, and j/L converges to one. Consequently
  r_lambda(z) -> (1/2) phi(z)
uniformly on compact complex disks, and in real weighted L^1 for every fixed polynomial weight by the good-range envelope and negligible bad tails. In particular r_lambda(0) is bounded below away from zero and r_lambda have uniform local Lipschitz bounds at zero by Cauchy. Their real nonnegativity follows from the native positive density theorem.

## Limiting peak in the true linked observable

All fixed log-v derivatives of G(vz) are bounded by constants uniformly over v,z>=0: after conditioning on T they are fixed polynomials in vzT times exp(-vzT). The weighted L^1 convergence above gives compact C^2 convergence, with log-v as coordinate,
  L Xi_lambda(Lv) -> (1/2) F(v),
  F(v)=int_0^infty e^-z(1+2z)G(vz) dz
      = sqrt(v)(4+sqrt(v))/(1+sqrt(v))^4.
For the exact scalar value, put S(v)=E[(1+vT)^(-1)]=(1+sqrt(v))^(-2). This follows by substituting T=u^2 in the beta-prime density and differentiating in a at a=1 the elementary integral int_0^infty u^2/[(u^2+a^2)(u^2+b^2)]du=pi/[2(a+b)], with b=1/sqrt(v). Integrating z first yields F=E[vT((1+vT)^(-2)+4(1+vT)^(-3))]=-5vS'-2v^2 S'', which gives the displayed rational function. Its derivative in s=sqrt(v) has numerator 4-10s-2s^2 over (1+s)^5, with only one positive simple root s=(sqrt(33)-5)/2. Thus the limiting maximum is ordinary, with strict slopes away from it. Also H_lambda=1+O(1/L) uniformly and D_v H_lambda=Gcal_lambda/L, justifying the quotient and derivative convergence. Here D_v denotes v partial_v.

## Excluding extra peaks escaping to either endpoint

For early v, use the actual scalar estimates
  0<G(p)<=2 sqrt(p)/sqrt(pi),
  D_p G(p) >= sqrt(p)/sqrt(pi)-3p,  D_p=p partial_p.
They follow by writing the beta-prime integrand as (2/pi) p t^-1/2 exp(-pt) times (t/(1+t))^2. The heavy baseline gives 2 sqrt(p)/sqrt(pi) and its derivative half that. The absolute derivative correction is at most (2/pi) p int t^-1/2 [1-(t/(1+t))^2] dt=3p, since |(1-x)e^-x|<=1. The two elementary Beta integrals in this correction have values pi/2 and pi. By the density moment bounds and the nonzero limiting half-moment, uniformly for lambda large,
  Gcal_lambda(v)<=C sqrt(v),  D_v Gcal_lambda(v)>=c sqrt(v)-C v
with c>0. Taking a fixed small v0>0, and using H_lambda>=1/2 for large lambda, the derivative of Gcal_lambda/H_lambda is
  [H_lambda D_v Gcal_lambda-Gcal_lambda^2/L]/H_lambda^2 >0
for 0<v<=v0. This uses the true mixed denominator and does not replace it by one in the sign argument.

For late v, one has int_0^infty G(p)dp=E[1/T]=1, int |D_p G(p)| dp<=3, and int D_p G(p)dp=-1. The absolute bound follows by conditioning on T and integrating the bound pT(1+pT)e^-pT; the last integral follows by parts since pG(p) tends to zero at both ends (at large p, omit the pin density denominator to get G(p)=O(p^-3/2)). Hence
  v D_v Gcal_lambda(v)=int_0^infty (D_p G)(s) r_lambda(s/v) ds
                    =-r_lambda(0)+o(1), v->infinity,
uniformly for large lambda. For this last assertion split at a fixed large s, use uniform local Lipschitz bounds on the first part and uniform global supremum on the second. The uniform positive lower bound on r_lambda(0) makes D_v Gcal_lambda strictly negative above some fixed V; the quotient derivative is then also strictly negative.

Finally choose v0 smaller and V larger than the unique limiting maximizer. On the compact [v0,V], away from a small neighborhood of that point the limiting slope has a uniform strict sign, while in the neighborhood its log-coordinate second derivative is strictly negative. The compact C^2 convergence gives a unique ordinary critical point there for all sufficiently large lambda. The uniform endpoint sign bounds exclude any other critical point. This completes the fixed-source linked-mode result without assigning a numerical source threshold or concluding a theorem for Poisson weights at all lambda.
