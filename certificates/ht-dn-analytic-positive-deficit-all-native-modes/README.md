# Fully analytic true positive deficit in every nonzero native Gaussian mode

For every integer j>=1, the original active and mixed masses satisfy c_A,j>c_M,j. This proves the true positive deficit needed as one input to the modal single-peak argument. It neither verifies the required higher-mode regional curvature and radial derivative guards nor establishes higher-mode peak topology or a result for Poisson mixtures. The j=31 native regional attempt timed out at its first slice and supplied no physical signs.

## Native probability representation and normalization

Use independent A,B,C,D,T with laws Beta(3/2,7/2), Beta(3/2,1), Beta(1/2,1), Beta(3/2,1/2), and uniform [0,1], respectively. Define
  L = B(1-C)(1-D),
  H = B + D(1-B),
  R = L+(H-L)T.
Then 0<R<1 almost surely and H-L=D(1-BC)+BC >= D.

Write c_A,j and c_M,j for the exact active/mixed masses of the original covariance mode. The native formulas imply
  c_A,j = E[(1-2A)^(2j)],
  c_M,j = 2 E[R (1-2(1-A)R)^(2j)].
Here is an exact derivation of the second identity, including the factor 2. In the native moment index k, expand powers R^(k+1) from the four summands (1-B)DT, BCT, B(1-C)DT, B(1-C)(1-D). For indices 0<=i<=k+1, 0<=l<=i, 0<=h<=i-l, this gives the same binomial coefficients and T factor 1/(k+2+l-i+h) as the native residue plan. Put K=k+1-i, H0=i-l, N=i-l-h, m=k+1-l. The four unnormalized Beta integrals for E[R^(k+1)(1-A)^k] are
  B(3/2,7/2+k), B(3/2+i,1+K), B(1/2+l,1+H0), B(3/2+K+h,1/2+N).
After cancelling Gamma(k+7/2) and Gamma(i+3/2), their product is
  Gamma(3/2) Gamma(1+K) Gamma(1+H0) Gamma(1/2+l)
  Gamma(3/2+K+h) Gamma(1/2+N) / [(k+4)! (m+1)!].
Now expand the Gamma products into the same two even, two odd, and separate length-l odd lists as the native P(k,0). The (m+1)! denominator cancels the ceil(m/2) initial evens and floor(m/2) odd factors starting at 3, exactly the list crops in the native recurrence. The residual powers of two have denominator 2^(2k+4-l), whereas P(k,0) uses 2^(2k+2-l). Hence the four-Beta sum divided by pi^2 equals P(k,0)/(4(k+4)!). The product of the four base normalizations is (5pi/128)(2/3)2(pi/2)=5pi^2/192.

On the residue side the coefficients of X^(u-1) in the native moment density are (96/5)P(k,u)/prod_(l!=u)(l-u), with u=1,...,k+4. The numerator polynomial has degree at most k+1, since the cropped lists retain a total of k+1 factors, so the rational function (96/5)P(k,s)/prod_(u=1)^(k+4)(u-s) is exactly the sum of those coefficients divided by (u-s). Evaluating at s=0 thus gives the native moment mass (96/5)P(k,0)/(k+4)!, which is 2 times the normalized expectation of R^(k+1)(1-A)^k above. Taking the native binomial sum in k yields c_M,j as stated.


## Staged conditional endpoint estimate

Let C0 be the normalizing constant in f_A(q)=C0 q^(1/2)(1-q)^(5/2). Under the mixed weighted law 2R, the random variable U=(1-A)R has density
  f_M(x)=2 E[f_A(1-x/R) 1_(R>=x)],
because the extra R cancels the conditional Jacobian. Put S=H-L=D+(1-D)BC. Given B,C,D, R is uniform on [L,H], hence the integrand in the expectation of f_M(x)/(2C0) is
  (x/S) 1_(H>=x) int_(x/H)^(min(1,x/L)) sqrt(u(1-u)) du.
Indeed set u=x/r in the conditional R integral; f_A(1-u)=C0 sqrt(1-u) u^(5/2), and dr=-x du/u^2. The convention for x/L when L=0 is infinity.

Conditional on X=BC, one has
  E_D[S^(-1) | X=x]=2/(1+sqrt(x)).
For 0<x<1 this follows by d=sin^2(theta) in the Beta(3/2,1/2) integral: the integrand is (4/pi) sin^2(theta)/[x+(1-x)sin^2(theta)]. Use tan(theta) in the reciprocal integral to obtain integral_0^(pi/2) [x+(1-x)sin^2(theta)]^(-1) dtheta=pi/(2sqrt(x)), and substitute into the decomposed sin^2 integral. Endpoint values follow by monotone limits. Since 1/(1+y)<=1-y/2 for 0<=y<=1, E sqrt(B)=3/4 and E sqrt(C)=1/2, it follows that
  E[S^(-1)] <= 2(1-3/16)=13/8.

For 0<q<=1/2, at x=q use the complete Beta(3/2,3/2) integral pi/8. At x=1-q, the integral over u lies inside [1-q,1], whence the bound int_0^q sqrt(v)dv=(2/3)q^(3/2). Thus
  f_M(q) <= (13/16) C0 (pi/2) q,
  f_M(1-q) <= (13/16) C0 (8/3) (1-q) q^(3/2).
On the active side
  f_A(q)+f_A(1-q) >= C0 sqrt(q)(1-q)^(5/2)
                      >= C0 sqrt(q)(1-(5/2)q),
by convexity of the power. The last pointwise lower comparison can be negative for large q, but its averaged value below is strictly positive.

After symmetrizing the (1-2q)^(2j) weight, normalize q^(1/2)(1-2q)^(2j) on q in [0,1/2]. Then q is half a Beta(3/2,2j+1) variable, with mean m=3/(8j+10). Jensen gives E sqrt(q)<=sqrt(m). Discarding the numerator factor (1-q)<=1 and using the exact normalized lower denominator yields
  c_M,j/c_A,j <= (13/16) [(pi/2)sqrt(m)+(8/3)m]/[1-(5/2)m].
For j>=2, m<=3/26<3/25 and sqrt(m)<17/50. With pi/2<11/7, the numerator is strictly less than
  (13/16)[(11/7)(17/50)+(8/3)(3/25)]=3887/5600,
whereas the denominator exceeds 7/10=3920/5600. This proves strict positivity of the deficit at every j>=2, without a numerical mode scan.

## Mode one by exact beta moments

For j=1:
  E[A]=3/10, E[A^2]=1/8,
  E[1-A]=7/10, E[(1-A)^2]=21/40.
To compute the R moments, write U0=1-D and Y=1-C so L=U0 B Y and H=1-U0(1-B), with U0,B,Y independent. Their first three moments are
  U0: (1/4,1/8,5/64),
  B: (3/5,3/7,1/3),
  Y: (2/3,8/15,16/35).
In the same order, the conditional-uniform formula uses
  (E L,E H)=(1/10,9/10),
  (E L^2,E LH,E H^2)=(1/35,3/35,29/35),
  (E L^3,E L^2 H,E LH^2,E H^3)=(1/84,31/1260,19/252,65/84).
Averaging each row yields E R=1/2, E R^2=11/35, E R^3=31/140. Therefore
  c_A,1=1-4(3/10)+4(1/8)=3/10,
  c_M,1=2[1/2-4(7/10)(11/35)+4(21/40)(31/140)]=17/100,
and the true deficit is 13/100>0.

This all-mode proof is independent of the finite regional sign certificates below. Earlier exact low-mode calculations can be found in `certificates/ht-dn-pin-elasticity-three-nonzero-modes/README.md` and its separate subsequent mode packets, and the nine-through-twenty rational replay `certificates/ht-boundary-dn-modes-nine-twenty/ht-dn-modes-nine-twenty-replay.js`. Their role is independent consistency, not an assumption of this proof.

The four-beta normalization was additionally checked against the exact native recurrence for moment indices 0 through 8; the fully analytic proof above is not contingent on that spot check.
