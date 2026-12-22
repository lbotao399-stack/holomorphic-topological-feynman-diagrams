# Exact endpoint cutoffs and a two-parameter directed proof design for linked DN

Target one intermediate fixed-source interval, lambda in [1,9/8] with lambda=2b. The exact endpoint bounds below hold on the larger lambda range [1,2]. The remaining proposed test is only the fixed-b positive Poisson-linked shape elasticity, not the full signed DN observable or a derivative that varies b as well. Nothing in the interior test has been run.

Use the original unscaled positive linked sums
  rho_lambda(X)=sum_(j>=0) lambda^(2j)/(2j)! rho_j(X),
  Delta_lambda=sum_(j>=0) lambda^(2j)/(2j)! delta_j,
  H=Delta_lambda+int A(pX)rho_lambda(X)dX,
  G=int G_scalar(pX)rho_lambda(X)dX.
Common exp(-lambda) cancels as before. Let D=p partial_p and set J=H D G-G^2, so D(G/H)=J/H^2. Exact physical peaks are classified here by this ratio derivative, not by a sign of G alone.

## Uniform exact early cutoff p<=1/900

By the exact native beta representation c_M,j=2 E[R(1-2(1-A)R)^(2j)], true mixed masses decrease in j. In particular c_M,j<=c_M,1=17/100 for all j>=1. At lambda<=2, cosh(lambda)<4 since e<11/4, e^-2<1/4. The zero mode rho_0=(12/5)(1-X)^2(1+X) gives
  int sqrt(X)rho_0 dX=256/525,    int X rho_0 dX=7/25.
Consequently the corresponding linked moments satisfy M_(1/2) in [256/525,1), M_1<=79/100. With c=2/sqrt(pi), a=c M_(1/2), d=3 M_1, and h=sqrt(p), we have
  12/25<a<6/5, d<12/5, Delta_lambda>=delta_1/2=13/200
on lambda in [1,2].

For the original BetaPrime(3/2,1/2) scalar pin, its heavy endpoint expansion with positive deficit correction gives exactly
  A(x)>=2c sqrt(x)-3x,
  G_scalar(x)<=c sqrt(x),
  D G_scalar(x)>=c sqrt(x)/2-3x.
These inequalities follow by splitting the scalar integrand into the t^(-3/2) heavy baseline and its omitted factor J_T(t)=1-(t/(1+t))^2. The integral (2/pi) int_0^infty t^(-1/2) J_T(t)dt=3 supplies both correction bounds, using 1-exp(-xt)<=xt for A and (1-xt)exp(-xt)<=1 for D G_scalar.

Therefore H>=Delta+2a h-d h², G<=a h, DG>=a h/2-d h². For 0<h<=1/30 both lower factors are positive. Their product cancels the leading h² term in J, giving
  J/h >= Delta(a/2-dh) -(5/2) a d h² + d² h³
       > 13/1250 - 1/125 = 3/1250 >0.
Thus the actual linked elasticity is strictly increasing throughout 0<p<=1/900, uniformly for lambda in [1,2].

## Uniform exact late cutoff p>=729

Use the native degree N=2j+3 Bernstein form of rho_j (not the degree-j+1 Bernstein form of its edge-divided quotient). Its coefficients are nonnegative. Each is at most (N+1)c_M,j by integrating the positive Bernstein basis on [0,1], so ||rho'_j||_infty<=N(N+1)c_M,j. At the four low orders, sharp enough bounds are instead
  ||rho'_0||<=16/5,
  ||rho'_1||<=17/10,
  ||rho'_2||<=26/25,
  ||rho'_3||<=2.
For j=0, differentiate the above exact polynomial. For j=1 its degree-5 native Bernstein row starts (13/25,21/50,2/25), then zeros. For j=2 the degree-7 native row starts (1162,1029,301,42)/4900, then zeros. Multiply maximal adjacent difference by the row degree. At j=3, the degree-4 quotient coefficients are (1864,3933,3744,2898,2016)/13440, and the degree-9 density rescales entry k by binom(4,k)/binom(9,k). Every rescaled coefficient is less than 2/9, since for k>=1 the binomial ratio is at most 4/9 and the quotient maximum is below 1/3, and the k=0 coefficient is also less than 2/9. These are exactly the known low-order native rows.

For j>=4 use c_M,j<=c_M,3=439/13440<1/30. At lambda<=2 the weighted tail sum of N(N+1) starts at 88/105 for j=4 and its successive ratio is at most 1/16: the ratio is bounded by 4(2j+5)(2j+6)/[(2j+1)(2j+2)(2j+3)(2j+4)], decreasing in j when written as the product of the two declining adjacent-factor ratios and the inverse growing first two factors. Consequently the tail sum is below 1. The total linked derivative obeys
  ||rho'_lambda|| <= 16/5 + (2)(17/10) +(2/3)(26/25) +(4/45)(2)+1/30 < 8.
Also rho_lambda(0)>=rho_0(0)=12/5.

The actual scalar derivative satisfies |D G_scalar(y)| < 3 y^(-3/2), since discarding (1+t)^(-2) after taking absolute values gives constant (2/pi)[Gamma(5/2)+Gamma(7/2)]=21/(4sqrt(pi))<3. Its integral is -1, by scalar integration by parts and int G_scalar=E[1/T]=1. Substituting y=pX gives
  p D G(p)=int_0^p (D G_scalar)(y)rho_lambda(y/p)dy.
Subtract the corresponding full integral with rho_lambda(0). The Lipschitz difference on [0,p] is bounded by (8/p)int_0^p 3 y^(-1/2)dy; the omitted constant-density tail is at most 6 rho_lambda(0)/sqrt(p). Therefore
  p D G(p) <= -rho_lambda(0)+6[8+rho_lambda(0)]/sqrt(p)
            <= -4/45 <0                 for p>=729.
Since H>0 and G>0, J=H D G-G² is then strictly negative. These two endpoint bounds reduce all possible critical points on the target source interval to the real rectangle [1,9/8] times [1/900,729].

## Proposed exact directed test on the bounded rectangle (unrun)

No five-dimensional beta quadrature is needed. The common scalar pin A and its derivatives depend only on pX, and each original native density is a positive polynomial with the now exact fast Catalan generator. A bounded two-parameter verifier can be organized as follows.

1. **Exact finite modal closure.** Use j=0 through 12 only, generating exact positive Catalan rows and comparing signed Lagrange/Newton differences as in the established finite regional verifier. For lambda<=2 the first omitted even-Poisson term is below 2^26/26!<10^-18, and its tail ratio is at most 4/(27*28). Thus its entire coefficient tail is less than 2*10^-18. Multiply this by exact physical uniform envelopes H_j<=c_A,j<=1 and |G_j|<=1, |D G_j|<=2, |D² G_j|<=8 (the scalar polynomials below give these by maxima of y^m e^-y). Enclose each discarded derivative with its own signed interval, not a favorable endpoint.

2. **Positive native X measure.** For each retained j compute exact native bin masses int_a^b rho_j(X)dX using the rational polynomial primitive, with dyadic bins and adaptive refinement. Every mass is positive, so the sign of a scalar interval endpoint can be carried through by ordinary outward interval arithmetic. No quadrature in the beta geometry or Gaussian carrier is needed. Modal weights on a lambda interval are enclosed by the exact monotone endpoints lambda^(2j)/(2j)!; all errors in coupling H,G,DG,D²G are propagated in the final rational interval operations.

3. **Single-scalar pin tables with tail included.** For a scalar argument x=pX, evaluate positive/negative envelopes of A=1-e^-y, G_scalar=y e^-y, D G_scalar=(y-y²)e^-y, and D² G_scalar=(y-3y²+y³)e^-y, with y=x T. Under T=t² and T=t^-² on t in [0,1], the original beta-prime pin densities respectively are (4/pi)t²/(1+t²)^2 and (4/pi)/(1+t²)^2. Split these two univariate t integrals into directed rational bins (geometric refinement at t=0 if useful); positive integrals of each density may be enclosed between exact rational endpoint bounds times width. On the endpoint reciprocal bin use its small full mass times the global polynomial-exponential bound even if y is unbounded; on nonzero bins use outward rational exponent bounds. Cache scalar intervals on the pX ranges shared across the X and source cells. For efficiencies, the derivative polynomials can be bounded by exact extrema or directed low-degree Bernstein ranges before multiplying positive exponent envelopes. The whole scalar bin, not its midpoint, must enter the test.

4. **Two-dimensional verification gate.** Use dyadic lambda cells within [1,9/8], and multiplicatively spaced p cells (each subdivided rationally), not a Cartesian sampling of all five beta variables. For each whole parameter cell, interval-evaluate H,G,DG,D²G and either certify J=H DG-G² has strict sign, or certify D J=H D²G-G DG<0. A failed cell is a gap, not a physical counterexample; refine only where needed under an explicit resource budget, then report first unresolved cells if any. One verified whole-cell cover implies every critical point is simple downward; coupled with strict early/late signs there must be exactly one ordinary peak. No assumption of a fitted critical curve or finite point evidence is used.

This is a usable compact, low-dimensional verification design and exact analytic endpoint certificate. No interior cell has been evaluated, no monotonicity on the proposed source interval beyond the endpoint p ranges is claimed, and no theorem for the coupled signed carrier or all b follows yet.
