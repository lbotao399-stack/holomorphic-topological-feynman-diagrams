# Exact even-Poisson DN resummation and a bounded intermediate-parameter sign criterion

This is for the actual fixed-native-b shape response, with lambda=2b, p=wb, and nontied source a kept distinct. It is not a proof of one peak at every lambda, nor a statement about the full signed DN carrier-integrated observable. The known small-positive and large-lambda physical shape theorems cover the two ends. The identity below replaces the full Poisson series by a finite-dimensional exact beta expectation and gives a rigorous way to isolate what remains for the intermediate range.

## Exact linked resummation in the physical scalar pin

Let A,B,C,D,T0 be the native independent Beta(3/2,7/2), Beta(3/2,1), Beta(1/2,1), Beta(3/2,1/2), and uniform variables, respectively. Put
  R=B(1-C)(1-D)+[D+(1-D)BC] T0,
  W=4(1-A)(1-B)(1-C)D(1-D)/C,
  F_lambda=R cosh(lambda[1-2(1-A)R]),
  C_A(lambda)=E cosh(lambda(1-2A)).
These expectations remove only the common exp(-lambda) factor, irrelevant to fixed-b elasticity, and retain all native weights u_j=lambda^(2j)/(2j)!, including j=0. Let rho_lambda=sum u_j rho_j; its true mixed mass is 2 E F_lambda, and its deficit Delta_lambda=C_A(lambda)-2 E F_lambda is strictly positive for every lambda>0 by the individual true deficits.

From the exact native Mellin identity and the cosh sum,
  int rho_lambda(X) X^(-s)dX = 2 cos(pi s) E[F_lambda W^(-s)]
on the same common strip -1/2<Re(s)<1/2. The sum is justified by absolute integrability of the beta variables on this strip, bounded R and bounded cosh at fixed lambda. The independent actual scalar pin T~BetaPrime(3/2,1/2) has
  E[T^(-s)] = Gamma(3/2-s)Gamma(1/2+s)/[Gamma(3/2)Gamma(1/2)]
             = (1-2s) sec(pi s).
Therefore the product XT in the native mixed measure has the log-coordinate density 2(f_lambda-2 f'_lambda), where f_lambda(u) is the positive F_lambda-weighted density of u=log W. This follows by Fourier uniqueness at Re(s)=0 and integration by parts. It is an exact cancellation, not a positivity claim for the conditional differential operator separately.

Here is the necessary regularity for that use. Conditional on A,B,D,T0, write a=4(1-A)(1-B)D(1-D)>0, C=a/(a+e^u). The base conditional log density is sqrt(a)e^u/[2(a+e^u)^(3/2)], with log slope -1/2+3C/2 in [-1/2,1]. Also R=R0-V C, 0<=V<=1, dR/du=V C(1-C) bounded by 1/4. For lambda in any fixed compact interval F_lambda and its derivative w.r.t. R have common finite bounds. Thus the conditional density and its first derivative are uniformly dominated in L^1 by multiples of the base conditional density. Endpoint boundary terms vanish; for example the base density is uniformly bounded for all positive a,u and tends to zero at each infinite endpoint for each fixed a. These observations justify the differentiations, Fourier identity and following pin integrations by parts.

In physical pin variables the unnormalized linked response H and its log-p derivative G become
  H_lambda(p)=C_A(lambda)-2 E[F_lambda (1-2pW) exp(-pW)],
  G_lambda(p)=2 E[F_lambda pW(3-2pW) exp(-pW)].
Indeed test the log product density against A's integrand 1-exp(-p e^u) and move the single derivative off f_lambda; the derivative of this test is p e^u exp(-p e^u). Differentiate the resulting H to obtain G. Thus p partial_p log B_w(b)=G_lambda/H_lambda exactly at fixed b, apart from the canceled common multiplicative factor. Identifying the repository factor Phi(z)=(1-2z)e^-z, this also explains its precise signed coefficient from the actual scalar pin. This form has no modal truncation, but the scalar derivatives are signed and do not automatically give unimodality.

In particular, if the conditional inverse in log W is attempted before joint averaging, the conditional factor multiplying the positive base log density after applying 1-2 partial_u is (2-3C)F_lambda-2(dR/du)(partial_R F_lambda). As W tends to zero with the other interior variables fixed, C tends to one and dR/du to zero, so the coefficient tends to -F_lambda at C=1, strictly negative for those interiors. Thus term-by-term conditional positivity or conditional shape closure cannot serve as the all-b argument. The *averaged* physical density is of course nonnegative by the independent actual native measure construction.

## Bounded intermediate-parameter proof strategy

Let any compact parameter interval I=[lambda_min,lambda_max] be fixed with lambda_min>0. All possible critical points of the actual linked elasticity lie, uniformly in lambda in I, in a compact p interval [p0,p1]. This is a rigorous reduction, not a sampled claim:
- For early p, use the scalar bound D G_scalar(p)>=sqrt(p)/sqrt(pi)-3p and G_scalar<=2 sqrt(p), with D=p partial_p. Integrating against rho_lambda gives a common positive sqrt(p) lower term in D G_lambda from the j=0 half-moment, and a uniformly bounded p error because the total native mass is bounded by cosh(lambda_max). Meanwhile H_lambda>=delta_1 lambda_min^2/2>0. Thus H_lambda D G_lambda-G_lambda^2>0 at all sufficiently small p, uniformly in I.
- For late p, the exact native positive Bernstein envelopes and factorial weights imply a uniformly bounded analytic density family in X near [0,1] (as in the small-lambda source note). In particular rho_lambda(0)>=rho_0(0)>0 and the family is uniformly locally Lipschitz there. Changing variable q=pX gives p D G_lambda(p)=int D G_scalar(q)rho_lambda(q/p)1_(q<=p)dq -> -rho_lambda(0) uniformly on I, using int D G_scalar=-1 and its absolute integrability. Therefore the quotient derivative is strictly negative at all sufficiently large p uniformly in I.

Define the exact derivative numerators, avoiding any division apart from the already positive response:
  J=H_lambda D G_lambda-G_lambda^2,
  D J=H_lambda D^2 G_lambda-G_lambda D G_lambda.
Writing z=pW, the finite-dimensional kernels for G_lambda, D G_lambda, D^2 G_lambda, respectively, are 2 F_lambda e^-z times
  z(3-2z),
  z(3-7z+2z^2),
  z(3-17z+13z^2-2z^3).
These are exact polynomials, not asymptotic approximations.

A sufficient compact verification would cover I x [p0,p1] by whole parameter cells and on each cell either exclude J=0 by a directed enclosure or prove D J<0 throughout the cell. This implies every critical point is simple downward, so there is exactly one with ordinary peak (the endpoint signs ensure one, and two simple downward crossings cannot occur without another zero between them). This is not verification by finite point samples: every enclosure must cover the whole cell and the original complete beta domains. The resummed expectation makes a directed checker possible without any high Poisson cutoff. The rational beta coordinates can remove endpoint Jacobian singularities (for example C=u^2 gives uniform u, and a sine-square coordinate for D); on a discarded beta endpoint cell the scalar polynomial times exp(-z) and F_lambda have global bounded envelopes, so its contribution can be enclosed by its full mass even when W is unbounded. Implementing explicit p cutoffs, verified source cutoffs separating the known small/large analytic regimes, and the compact sign boxes is still open. No computed guard or intermediate-lambda theorem is claimed here, and the exact expression does not extend this shape result to the full signed carrier observable.
