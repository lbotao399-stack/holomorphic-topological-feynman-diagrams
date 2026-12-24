# Exact native Mellin deconvolution and a conditional Stieltjes sign obstruction

For every nonnegative mode integer j use the native covariance density rho_j(X) on 0<X<1 from the exact residue recurrence (signed unless independently proved positive). Take independent A,B,C,D,T with laws Beta(3/2,7/2), Beta(3/2,1), Beta(1/2,1), Beta(3/2,1/2), and uniform [0,1]. Define
  L=B(1-C)(1-D), H=B+D(1-B),
  R=L+(H-L)T,
  F_j=R(1-2(1-A)R)^(2j),
  W=4(1-A)(1-B)(1-C)D(1-D)/C.
Then for the common complex strip -1/2<Re(s)<1/2,
  integral_0^1 rho_j(X) X^(-s) dX = 2 cos(pi s) E[F_j W^(-s)].
Powers of positive real variables use their real logarithms. Absolute convergence on the strip follows from the stated beta endpoint exponents and bounded F_j. At s=0 this recovers the exact mixed mass formula, not the distinct active mass.

## Exact shifted residue derivation

For native moment index k, let P(k,s) be the polynomial appearing in the exact pole recurrence and use the summation indices 0<=i<=k+1, 0<=l<=i, 0<=h<=i-l. Keep K=k+1-i, H0=i-l, N=H0-h, m=K+H0, and the original weight
  w=binom(k+1,i) binom(i,l) binom(i-l,h)/(k+2+l-i+h).
The residue coefficients are (96/5)P(k,u)/prod_(r!=u)(r-u) at u=1,...,k+4. The cropped lists have total k+1 factors, so their partial fraction Mellin transform is exactly
  (96/5) P(k,s) / prod_(u=1)^(k+4)(u-s).

For any single row, before cropping the shifted factor products are two even lists with lengths K,H0 and shift -2s, two odd lists with lengths K+h,N and shift -2s (starts 3 and 1, respectively), and a separate length-l odd list with shift +2s (starts 1). Cropping removes exactly the factors n-2s for n=2,...,m+1: ceil(m/2) initial even factors and floor(m/2) odd factors beginning at 3. In Gamma notation their product is Gamma(m+2-2s)/Gamma(2-2s). Thus with
  D0(s)=Gamma(1-s)^2 Gamma(3/2-s) Gamma(1/2-s) Gamma(1/2+s),
  G=Gamma(1+K-s) Gamma(1+H0-s) Gamma(3/2+K+h-s)
    Gamma(1/2+N-s) Gamma(1/2+l+s),
the original row in P(k,s) equals w Gamma(2-2s) G/[D0(s) Gamma(m+2-2s)]. All powers of 2 cancel: the exact uncut product has 2m+l=k+1+m factors, and 2m+l=2k+2-l is precisely compensated by the original row scalar 2^l/2^(2k+2).

The four-beta representation for the same row is
  B(3/2,7/2+k-s)
  B(3/2+i,1+K-s)
  B(1/2+l+s,1+H0-s)
  B(3/2+K+h-s,1/2+N-s).
Multiplying and canceling the adjacent Gamma factors yields exactly
  Gamma(3/2) G/[Gamma(k+5-s) Gamma(m+2-2s)].
Since prod_(u=1)^(k+4)(u-s)=Gamma(k+5-s)/Gamma(1-s), the common multiplicative coefficient converting this unnormalized beta sum into the moment Mellin transform is
  (96/5) Gamma(1-s) Gamma(2-2s) / [Gamma(3/2) D0(s)]
   = (96/5) 2^(2-2s) cos(pi s)/pi^2,
using Gamma duplication and Gamma(1/2-s)Gamma(1/2+s)=pi/cos(pi s). The four unshifted base beta normalization factors multiply to 5pi^2/192, giving normalized prefactor 2^(1-2s) cos(pi s).

To see the random variables explicitly, expand R^(k+1) in its four summands (1-B)DT, BCT, B(1-C)DT, B(1-C)(1-D). Integration of T produces the factor 1/(k+2+l-i+h). Powers k of (1-A) generate the native quadratic-mode moments. The shifted beta exponents multiply by
  [(1-A)(1-B)(1-C) D(1-D)/C]^(-s).
Absorb 2^(-2s) into W. Finally sum all moments k=0,...,2j with weights binom(2j,k)(-2)^k to obtain the claimed exact formula.

## What does not follow: inverse conditional positivity

Let Z have the beta-prime(1/2,1/2) law, density z^(-1/2)/[pi(1+z)], independent on the native measure side. Its Mellin integral for Z^(-s) is sec(pi s) in the same strip. Hence the pushforward of the positive weight 2F_j under W equals the multiplicative convolution of rho_j(X)dX with the law of Z. The identity is valid even when the native polynomial measure has not been proved positive: equality of finite signed measures follows from Fourier uniqueness after logarithms (take Re(s)=0). Forward positive convolution may smooth signs or extrema. Neither positivity nor log-coordinate curvature passes backward merely from positivity or log-concavity of the beta construction. This is a deconvolution, not a direct positive mixture of the original density.

More explicitly, condition on A,B,D,T and put
  a=4(1-A)(1-B)D(1-D),
  R0=DT+B(1-D), V=B(1-D)(1-T).
Then W=a(1-C)/C and R=R0-VC. The conditional pushforward under C~Beta(1/2,1) has density sqrt(a)/[2(a+y)^(3/2)] at y>0. Using the beta-prime convolution identity therefore gives the native Stieltjes transform
  integral_0^1 sqrt(X) rho_j(X)/(X+y) dX
   = pi sqrt(y) E[
      sqrt(a)/(a+y)^(3/2)
      G_j(R0-V a/(a+y)) ],
  G_j(r)=r(1-2(1-A)r)^(2j).
The formula holds for positive real y and extends analytically to the usual complex cut, with principal branches; uniform bounds on compact sets away from the cut justify averaging.

For almost every fixed interior A,B,D,T, at y=-x+i0 with x>0 sufficiently small and x<a, sqrt(y)=i sqrt(x), a+y>0, and the evaluated real r is close to R0-V=T[D+B(1-D)]>0. The squared power is strictly positive except possibly at an isolated zero (and mode zero has none). Thus a single fixed-parameter summand has strictly positive imaginary part there. But a Stieltjes transform of a nonnegative measure has nonpositive imaginary part in the upper half-plane. By continuity in y near that point for this fixed summand, it cannot be such a positive transform. This rules out termwise positive inversion after conditioning on these variables. Joint averaging and its boundary cancellations may behave differently; near a=x the separate powers require care before exchanging analytic boundary limits. The obstruction does not disprove positivity or the known finite-mode results, and no all-mode native curvature, radial derivative or Gaussian peak theorem is claimed.
