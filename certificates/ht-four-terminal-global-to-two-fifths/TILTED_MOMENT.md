# Time-independent tilted moment envelope

At fixed x, Y=xv under exp(xi*Y) is a truncated exponential on [0,x],
ordered increasingly with x (its conditional CDF for Y< x is
(exp(xi*Y)-1)/(exp(xi*x)-1)). Consequently the conditional mean of
1-Y decreases in x; its covariance with the increasing multiplier
(1-Q*x)^(-3/2) is nonpositive, as seen using two iid copies of x.
Thus the mean is at most its Q=0 value for every 0<=Q<1.

At Q=0, integrating uniform v against the arcsine x density yields
(2/pi)*sqrt((1-Y)/Y). Write w=1-Y and s=xi*w. Then xi*E[w] is the
ratio of integrals with common exp(-s)*(1-s/xi)^(-1/2) and powers
s^(3/2), s^(1/2) respectively. The denominator is at least
Gamma(3/2)-(xi+1)*exp(-xi), since sqrt(s)<=s beyond xi>=45.
On 0<=w<=2/5, (1-w)^(-1/2)<=1+w/2+3*w^2/5: the normalized
residual after the linear term has nonnegative series coefficients,
and sqrt(5/3)<162/125 checks the endpoint. The numerator bulk
is at most the polynomial gamma-integral over [0,infinity).
The numerator tail is <=2*xi^(5/2)*exp(-2*xi/5), bounded at xi=45
by monotonicity, then sqrt(45)<7. Since exp(-1)<3/8 (e>8/3)
and Gamma(3/2)=sqrt(pi)/2>3/4, both absolute tails are less than
Gamma(3/2)/1000. After dividing by Gamma(3/2) the bound is
[3/2+(15/8)/xi0+(63/8)/xi0^2+1/1000]/(999/1000), with xi>=xi0>=45.
This proves 61/40 at xi0=100 or 31/20 at xi0=45.

For the source polynomial P, integrate the derivative upper bound
first along x then Y toward the corner (1,1). Since 0<=Y<=x<=1,
each displacement is <=1-Y and each adverse derivative is replaced
by its nonnegative upper part. The same angular tilt is that defining
the normalized expectation; its normalization and all omitted outer
source factors are positive at every physical delta>0. The analytic
delta=0 endpoint of the coefficient rectangle is not a physical one.

Scope: t=[39/100,2/5], z=[393/400,1], Q=[30927/55600,4/7].
Separate source-only check; no positive sign unless exact check passes.

Immutable previous global strip through 39/100: 6760c1f8d190784f11cd51f7da5cbd1e0b45d142. No old sign is imported into the new band.
