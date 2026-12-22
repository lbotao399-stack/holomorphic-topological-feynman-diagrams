# Uniform native left-edge profile at X=z/j and exact limiting regional signs

For every fixed finite R, uniformly on the complex disk |z|<=R,
  rho_j(z/j)/rho_j(0) = e^(-z)(1+2z)+O_R(j^(-1/2)).
The ratio is a true normalized native polynomial. For real z this implies eventual strict positivity of the radial derivative throughout 0<=X<=1/j, and strict negative native logarithmic curvature on 1/j<=X<=R/j for each fixed R>=1. It also implies genuinely positive native logarithmic curvature sufficiently close to the left edge (for example throughout 0<X<=1/(10j) eventually). Thus a global log-concavity argument cannot hold all the way to zero even though regional unimodality may still hold.

## Positive coefficient reduction and left-edge singular coefficient

Use the exact positive coefficient formula
  rho_j(X)=C_j[q^j] {(N X/2)(s^-5+s^-4) B_X^(N-1)
                     +(s^-5/2+s^-4)B_X^N},
  s=sqrt(1-q), B_X=1-X(1+s)/2,
  N=2j+3, C_j=(48/5)(2j)!/(2j+3)!.
This identity is derived in the compact-interior proof from the positive native Bernstein rows. At X=z/j, abbreviate the coefficient integrand as
  s^-5 A_j(s,z)+s^-4 B_j(s,z),
  A_j=(N z/(2j)) (1-z(1+s)/(2j))^(N-1) + (1/2)(1-z(1+s)/(2j))^N,
  B_j=(N z/(2j)) (1-z(1+s)/(2j))^(N-1) + (1-z(1+s)/(2j))^N.
For fixed |z|<=R and any fixed finite s-radius S>sqrt(2), both are bounded uniformly in j on |s|<=S. This follows from |1+w/j|^(2j+3)<=exp(C|w|) for bounded w. Their Taylor coefficients in s are therefore bounded uniformly by C_(R,S) S^-m.

The leading coefficient is exactly A_j(0,z)[q^j](1-q)^(-5/2), and A_j(0,z)=e^(-z)(z+1/2)+O_R(1/j), uniformly on the disk. For the remainder in A_j, terms m=1,2,3,4 multiply (1-q)^((m-5)/2), whose coefficients are O(j), O(sqrt(j)), O(1), O(j^(-1/2)), respectively, by the binomial coefficients. For m>=5 apply Cauchy on |q|=1-1/j (j>=2); then |1-q|<=2, the power is nonnegative, and |q|^-j<=4. Summing these remainder terms is O(1) since S>sqrt(2). The same argument for B_j shows its contribution is O(j), beginning with the power (1-q)^(-2). The leading coefficient a_j=[q^j](1-q)^(-5/2) is asymptotic to j^(3/2)/Gamma(5/2), by the exact binomial-to-gamma ratio. Consequently
  rho_j(z/j)/(C_j a_j) = e^(-z)(z+1/2)+O_R(j^-1/2).
At z=0 the exact reference density is C_j(a_j/2+j+1), which yields the normalized assertion. All steps control the complex disk, not just pointwise real z. Fixed z derivatives converge on smaller disks by Cauchy estimates; R is arbitrary.

## True regional signs and precise remaining scope

Write P_j(z)=rho_j(z/j)/rho_j(0) and P(z)=e^(-z)(1+2z). The radial derivative of X rho_j(X), divided by rho_j(0), is P_j(z)+zP'_j(z), whose limit is e^(-z)(1+3z-2z^2). It is strictly positive on 0<=z<=1. On any fixed real compact z interval starting at zero, P is positive and bounded away from zero; on a small complex neighborhood of that interval a branch of log P_j converges with its derivatives. Thus
  d_(log X)^2 log(X rho_j(X)) =
    z [ (log P_j)'(z)+z(log P_j)''(z) ],
whose bracket converges uniformly to -1+2/(1+2z)^2. This is strictly negative throughout 1<=z<=R and strictly positive on 0<=z<=1/10. Including the positive real factor z proves the stated curvature signs. The true density itself is strictly positive by the independent all-mode numerator proof.

This fixes an actual eventual near-zero cutoff candidate X0=1/j, but only certifies curvature above it as far as R/j for any fixed R. Neither this compact-scaled proof nor the fixed interior saddle covers the transitional ranges with jX growing and X tending to zero. Thus there is no inference of the full unsmoothed or Gaussian-smoothed single peak at arbitrary j.
