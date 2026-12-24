# Exact Catalan generator, finite numerator, and native density rows

The alternating moment sum of the native holomorphic/topological boundary covariance can be centralized into a single exact generator. Write
  chi(z)=2/(1+sqrt(1-z^2)),
  G_n(z)=chi(z)^(n+1/2) (1-z)^(-5/2)(1-z^2)^(-1).
The square root and logarithms use their germs at z=0 with positive real branch there. Define B_m(n)=[z^m]G_n(z) and B_(-1)=0. Then for every integer j>=0 the native Mellin moment is the following rational function:
  M_j(n) = (48/5)(2j)! N_j(n)/(n+1)_(2j+4),
  N_j(n) = (n+4j+5)B_(2j)(n) - (2j+1)B_(2j+1)(n) - (n+2j+4)B_(2j-1)(n).
Here rising factorials are used unless explicitly labeled falling. This removes the direct alternating moment-size sum. It is an identity, not an assumption of any positive high-order density.

## 1. Native row and exact mode summation

In the native shifted-factor recurrence for M^[k](n) at s=-n, keep indices K,l,h,N with K+l+h+N=k+1, H0=h+N, m=K+H0. The exact shifted crop restores moments
  (n+1)_K (n+1)_H0 (n+3/2)_(K+h)(n+1/2)_N(1/2-n)_l / (2n+2)_m.
The weight is the corresponding multinomial coefficient times int_0^1 T^(K+l+h)dT; the common native denominator is (n+1)_(k+4), with multiplier 96/5. This is the same crop identity used in the all-order native edge and Mellin derivations: powers of two cancel from the four shifted and one external lists, and the removed factors exactly form the rising product in the denominator.

For Re(n)>0, let D have the normalized Beta(n+3/2,n+1/2) integral, and T be uniform on [0,1]. Independently use a formal Dirichlet polynomial functional for (U,V,W,S) with parameters (n+1,n+1,1/2-n,5/2), total n+5. Its monomial moment is the product of rising factorials of the parameters divided by (n+5) to the total rising order. This is algebraic, not a probability measure claim when a parameter is negative. The coordinates sum to one in this functional by the rising-factorial addition identity. Define
  R=DT U+[DT+(1-D)]V+TW,
  L=1-2R.
The conditional beta moment of D accounts for the factors with K+h,N and their denominator (2n+2)_m. The formal Dirichlet factors account for K,H0,l and denominator (n+5)_(k+1). Since (n+1)_(k+4)=(n+1)_4(n+5)_k, the exact native moment piece is
  M^[k](n)=96(n+k+5) E[R^(k+1)]/[5(n+1)_4].
The extra n+k+5 is essential. Summing the binomial weights and their k-weighted derivative gives
  M_j(n)=48/[5(n+1)_4] * [
    (n+4j+5)E L^(2j) -(n+2j+5)E L^(2j+1) -2j E L^(2j-1)] ,
where the last term is omitted at j=0.

At fixed D,T the coefficients of L in U,V,W,S are
  c_U=1-2DT, c_V=-1+2D-2DT, c_W=1-2T, c_S=1.
The conditional formal moments are E L^m=m!/(n+5)_m times [z^m] of the expectation over D,T of
  (1-c_U z)^(-n-1)(1-c_V z)^(-n-1)
  (1-c_W z)^(n-1/2)(1-z)^(-5/2).
The next step evaluates this expectation exactly.

## 2. Exact stationary phase, Möbius diagonalization, and amplitude

First take n real positive and z real of sufficiently small modulus to make every change of variables real, with later analytic extension. Put x=2D-1, t=T, a=1-t, b=t(1-t), c=1-2t, and write
  Dprod(x)=(1-c_U z)(1-c_V z)=d0+d1 x+d2 x^2,
  d0=1-cz-bz^2, d1=-cz+(1-2b)z^2, d2=-bz^2.
The normalized D integral on x in [-1,1] has weight (1-x^2)^n w(x)/Z_n, with
  w(x)=(1+x)/sqrt(1-x^2), Z_n=B(1/2,n+1/2).
The full exponential phase is [(1-x^2)(1-cz)/Dprod(x)]^n. Put A=d0+d2, B=d1. The stationary equation is Bx^2+2Ax+B=0, and
  A-B=1-z^2, A+B=(1-cz)^2.
Let s=sqrt(1-z^2), S0=(1-cz)s and
  lambda=(1-cz)(1+s)/2, x_*=-B/(A+S0).
The stationary value of Dprod(x)/(1-x^2) is lambda; in fact
  Dprod(x)-lambda(1-x^2)=(d2+lambda)(x-x_*)^2,
  (d2+lambda)(1-x_*^2)=S0.
Thus the saddle phase log((1-cz)/lambda)=log chi(z) is independent of T exactly, not just through its quadratic or quartic expansion.

Use x=(x_*+v)/(1+x_*v), a diffeomorphism of [-1,1] for small real z. Put eta=1-S0/lambda=(1-s)/(1+s). Then
  1-x^2=(1-x_*^2)(1-v^2)/(1+x_*v)^2,
  dx/dv=(1-x_*^2)/(1+x_*v)^2,
  Dprod(x)=lambda(1-x_*^2)(1-eta v^2)/(1+x_*v)^2.
Also
  w(x)=sqrt((1+x_*)/(1-x_*)) (1+v)/sqrt(1-v^2),
  (1+x_*)/(1-x_*)=s/(1-cz).
The remaining integrand amplitude before transformation was
  w(x) (1-cz)^(-1/2)(1-z)^(-5/2)/Dprod(x).
Combining the Jacobian with the three identities gives the transformed t-dependent constant
  s^(1/2) chi(z) (1-z)^(-5/2) (1-cz)^(-2).
The transformed phase contributes chi(z)^n times ((1-v^2)/(1-eta v^2))^n. Thus the nonconstant normalized v integral is
  (1/Z_n) int_-1^1 (1-v^2)^(n-1/2)(1+v)(1-eta v^2)^(-n-1) dv
    = (1-eta)^(-1/2).
The odd part integrates to zero; substituting u=v^2 reduces the integral to the normalized Beta(1/2,n+1/2) binomial series, whose moments (1/2)_r/(n+1)_r cancel the (n+1)_r factors and sum to (1-eta)^(-1/2). Also int_0^1 (1-(1-2t)z)^(-2) dt=(1-z^2)^(-1), directly by integration. Since 1-eta=chi(z)s, the factors give exactly G_n(z) above.

For complex z close to zero and Re(n)>0 the original bounded-coefficient beta integral defines a holomorphic germ; its equality to the computed expression extends from the small real z interval and real n>0 by identity theorems. Its coefficients in z are polynomials in n from the explicit formula, so the resulting rational M_j identities continue away from the finite rational poles. Inserting E L^m=m!B_m(n)/(n+5)_m into the mode sum and cancelling n+2j+5 from the odd upper evaluation proves the stated exact numerator. In particular no extra pole at n=-2j-5 occurs. Expanding the exact saddle gives log chi(z)=z^2/4+3z^4/32+5z^6/96+..., independently recovering the saddle normalization used in the earlier right-sector proof.

## 3. Finite binomial rows by Lagrange inversion and pole mapping

Set q=z^2, f(q)=chi(sqrt(q)). Then f=1+(q/4) f^2, so for any alpha the exact coefficient is
  C_0(alpha)=1,
  C_r(alpha)=[q^r]f(q)^alpha
      = 4^(-r) alpha/r! * prod_(s=1)^(r-1)(alpha+r+s)    (r>=1).
Indeed apply Lagrange inversion to f-1=(q/4)(1+(f-1))^2, which gives alpha/(4^r r) times [u^(r-1)](1+u)^(alpha-1+2r); the displayed product form remains polynomial at every alpha. Put
  h_m=sum_(q=0)^floor(m/2) (5/2)_(m-2q)/(m-2q)!.
Then the finite native coefficient row is
  B_m(n)=sum_(r=0)^floor(m/2) C_r(n+1/2) h_(m-2r).
No large symbolic sum over the original covariance k-index is required. The formula gives, for example, B_0=1,B_1=5/2; B_2(0)=11/2, B_3(0)=75/8, and hence M_1(0)=17/100 as in the independent beta calculation.

At the pole n=-u for 1<=u<=2j+4, the density coefficient of X^(u-1) is exactly
  a_(u-1)=(48/5)(2j)!(-1)^(u-1)N_j(-u)/[(u-1)!(2j+4-u)!].
Indeed the exact rational denominator has those distinct poles and decays at infinity. Their residues give the polynomial of degree <=2j+3 whose moments equal M_j. The degree bound deg N_j<=j+1 follows directly from the finite coefficient row and is another proof of the native right-edge valuation at least j+2. Its leading coefficient 4^(-j)/j! is supplied solely by n B_(2j)(n), and is nonzero, recovering the exact first right-edge coefficient in the prior proof.

For completeness, with d=j+1 and b_k the degree-d Bernstein coefficients of g_j=rho_j/(1-X)^(j+2), the corresponding finite binomial formula is
  b_k=(48/5)(2j)!/[binom(d,k)(2j+3-k)! k!]
       * sum_(v=0)^k (-1)^v binom(k,v) N_j(-1-v).
The beta moment of each Bernstein term has common denominator (n+1)_(2j+4) and numerator binom(d,k)b_k(2j+3-k)!(n+1)_k. Apply the kth forward difference in v at zero, using (-v)_k=(-1)^k times the falling factorial of v, to obtain the formula. These rows are exact in every finite j; their alternating signs have not been converted to an all-mode positivity or global curvature proof.

A separate direct rational multinomial replay checked the exact closed formula for all j=0,1,2,3,4 and n=0,2,17/4,25; all twenty cases agree. The adjacent replay tests both coefficient maps against three known densities.
