# All native Gaussian modal densities are strictly positive; degree-d Bernstein log-concavity eventually fails

For every integer j>=0, the native factorization rho_j(X)=(1-X)^(j+2)g_j(X) has all its degree-d=j+1 Bernstein coefficients strictly positive. In particular rho_j(X)>0 for every 0<X<1. This follows from a positive expansion of the exact Catalan numerator, not from the scaled edge or from numerical testing. Positivity does not prove the curvature or one-peak conclusions for all modes. In fact the ordinary degree-d Bernstein log-concavity fails at the same specific terminal minor for every j>=22.

## Even numerator with exact derivative cancellation

Use the exact Catalan row with G_n(z)=chi(z)^(n+1/2)(1-z)^(-5/2)(1-z^2)^(-1), where chi(z)=2/(1+sqrt(1-z^2)), and B_m(n)=[z^m]G_n(z). Its numerator is
  N_j(n)=(n+4j+5) B_(2j) - (2j+1) B_(2j+1) -(n+2j+4) B_(2j-1).
Thus
  N_j(n)=[z^(2j)]{(n+5)(1-z)G_n -(1-z)^2 G'_n}.
This follows by checking each derivative coefficient, including the factor z^2 G'_n for (2j-1)B_(2j-1). If H=(1-z)G_n, the braces become (n+4)H-(1-z)H'. Write s=sqrt(1-z^2) and alpha=n+1/2. Since
  H=chi^alpha (1+z)^(3/2)/s^5,
  (n+4)H-(1-z)H' = H{alpha[1-(1-z)chi'/chi]+2/(1+z)}
and chi'/chi=z/[s(1+s)], the first bracket equals alpha[1/s-z/(s(1+s))].

Use square roots U=sqrt(1+z), V=sqrt(1-z), so UV=s and U+V=2/sqrt(chi). The even and odd parts of H are
  H_even=chi^n(2-s)/s^5,
  H_odd=chi^(n+1) z(2+s)/(2s^5),
by the sum and difference of cubes of U,V. It follows that
  [H/s - zH/(s(1+s))]_even
    = H_even/s-z H_odd/[s(1+s)]
    = chi^(n+1)/s^5;
indeed (2-s)(1+s)-(1-s)(2+s)=2s. Also
  [2H/(1+z)]_even=2chi^n/s^5
by taking the even part of U. Hence with q=z^2 and p=n+1 the exact closed numerator is
  N_j(n)=[q^j] chi(q)^p [(p+1/2)(1-q)^(-5/2)+(1-q)^(-2)],
where chi(q)=2/(1+sqrt(1-q)); here this notation uses q directly, rather than the initial z convention. The identity is polynomial in n coefficientwise in q.

## Strict positive rising-factorial coefficients

Put t=(1-sqrt(1-q))/2, A=(1-q)^(-5/2), B=(1-q)^(-2). Then chi(q)=(1-t)^(-1). Expand chi(q)^p=sum_(k>=0)(p)_k t^k/k!, with rising factorial. The scalar p multiplies A only, and p(p)_k=(p)_(k+1)-k(p)_k. Consequently the coefficient gamma_(j,k) of (p)_k in N_j(n) is exactly
  [q^j]/k! * { (k/2) t^(k-1) (A+B) + t^k(A/2+B) } ,
with the first summand absent at k=0. Indeed its contribution before simplification is k(1-t)t^(k-1)A, and (1-t)A=(1+s)A/2=(A+B)/2. All three underlying series t,A,B have nonnegative coefficients; t has strictly positive coefficients at every positive index and begins with q/4. For k=0 the second summand is strictly positive at every j. For 1<=k<=j+1 the first is strictly positive at q^j, and for k>j+1 neither can contribute.

The exact native moment is (48/5)(2j)! N_j(n)/(n+1)_(2j+4). Hence beta inversion even gives the following manifestly positive density formula:
  rho_j(X) = (48/5)(2j)! sum_(k=0)^(j+1)
       gamma_(j,k) X^k (1-X)^(2j+3-k)/(2j+3-k)!.
Equivalently b_k=(48/5)(2j)! gamma_(j,k)/[binom(d,k)(2j+3-k)!]>0 are the original degree-d Bernstein coefficients of g_j. This all-mode result subsumes the finite density signs but not any log-curvature or radial signs. The accompanying tiny exact algebra checks the simplified numerator against the original Catalan row at low j as polynomials in n.

## Exact obstruction to the stronger degree-d ULC route

Let c=g_j(1)=b_d>0. From the exact normalized first and second edge derivatives and Bernstein differentiation,
  (b_(d-1)^2-b_(d-2)b_d)/b_d^2
   = (g'_j(1)/c)^2/d^2 - (g''_j(1)/c)/(d(d-1))
   = (-8j^3+148j^2+513j+720)/[4(j+1)^2(j+3)^2(j+4)]  (j>=1).
At j=21 the numerator equals 2673. For j=22+t, t>=0, it is -1546-4591t-380t^2-8t^3, hence strictly negative. Thus a uniform proof using log-concavity of the degree-d Bernstein weights cannot work: those weights do fail the required adjacent-minor inequality from j=22 onward. This is compatible with the separately established physical regional and smoothed peak result at j=22 and higher finite modes. It does not assert failure of global native log-curvature or Gaussian unimodality, and does not rule out a different normalization or sufficient inequality.
