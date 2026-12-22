# Exact normalized first right-edge derivative in every native mode

Use the previously proved exact factorization rho_j(X)=(1-X)^(j+2)g_j(X) and positive edge coefficient g_j(1). For every integer j>=0,
  g'_j(1)/g_j(1)=-(8j-3)/(2(j+3)).
Equivalently, for d=j+1 and degree-d Bernstein coefficients of g_j,
  b_d/b_(d-1)=2(j+1)(j+3)/(2j^2+16j+3).
The denominator b_(d-1) is positive in this exact ratio; no claim follows about interior Bernstein coefficients. The normalized first derivative is uniformly bounded, but this alone does not control second derivatives or a j-uniform curvature neighborhood.

## Homogeneous parts of the normalized moment logarithm

Keep the signed multinomial counts (K,l,h,N), v=K+l+h+N=k+1, H0=h+N, U=K+h, m=K+h+N. For the normalized moment row, introduce z=1/n. The log coefficient of z is Q+L-6, where the respective degrees are 2,1,0:
  Q=(K^2+H0^2+U^2+N^2-l^2)/2-m^2/4-v^2/2,
  L=U-m/4-7v/2.
The log coefficient of z^2 has top parts
  V3=-(K^3+H0^3+U^3+N^3+l^3)/6+m^3/24+v^3/6,
  V2=-(K^2+H0^2)/4-U^2/2+3m^2/16+7v^2/4.
The log coefficient of z^3 has top part
  W4=(K^4+H0^4+U^4+N^4-l^4)/12-m^4/96-v^4/12.

These are direct finite sums of powers of the exact offsets from the six factor groups: the cropped even and odd lists are restored, then the signed external list, common crop divisor and Mellin denominator are collected. The offsets before the logarithm are 1,...,K and 1,...,H0 for the even lists; 3/2,...,U+1/2 and 1/2,...,N-1/2 for the odd-minus lists after factoring their leading 2n; -(1/2),...,-(l-1/2) for external odd-plus after factoring -2n; and the divisor offsets are 1,3/2,...,(m+1)/2 and 1,...,v+3. The sign of the logarithm alternates with order. Thus each log coefficient of order a has polynomial degree <=a+1, as in the leading edge proof.

## The next falling-factorial filtration

Put r=j+1 and M=2j. For the inverse order z^r only total count degrees >=2r-2=M can survive the order-M mode finite difference. In this range the exponential expansion uses only degree defects 0,1,2 (defect is twice the z-order minus count-degree). These pieces are
  e^(zQ),
  e^(zQ) E1,
  e^(zQ) E2,
where
  E1=zL+z^2 V3,
  E2=-6z+z^2 V2+z^3 W4+E1^2/2.
All lower count degrees vanish from the intended finite difference.

For a homogeneous count polynomial f of degree d, the signed multinomial expected value has coefficients f(p), D1 f(p), D2 f(p) on the falling-factorial basis (v)_d,(v)_(d-1),(v)_(d-2), where p=(t,-2t,t,1) and
  D1 f(p)=(1/2) sum_i p_i partial_i^2 f evaluated at p,
  D2 f(p)=[sum_i (p_i/6) partial_i^3+(p_i^2/8) partial_i^4
           +(1/4) sum_(i<q) p_i p_q partial_i^2 partial_q^2] f evaluated at p.
Indeed the first two Stirling numbers below the diagonal are S(a,a-1)=binom(a,2) and S(a,a-2)=binom(a,3)+3binom(a,4). For cross-variable losses of one degree each, multiply their independent S(a,a-1) factors. Signed multinomial falling moments then contribute exactly (v)_q and the appropriate powers of p; no probabilistic positivity is assumed for p. Derivatives act on the count variables before evaluation, with their exterior p coefficients held fixed.

The falling-factorial coefficients on degrees M+1 and M at inverse order z^r are therefore obtained as [z^r] of the t-integrals of
  e^(zQ)E1 + D1 e^(zQ);
  e^(zQ)E2 + D1(e^(zQ)E1) + D2 e^(zQ),
respectively, all evaluated at p. The degree M+2 coefficient does not contribute at all: under the signed finite difference, Delta_k^M (k+1)_d at k=0 equals (d)_M (1)_(d-M), zero when d=M+2. Degrees M+1 and M give (M+1)! and M!, respectively.

For an explicit algebra checkpoint, evaluation at p yields
  Q=1/4, L=3t/2-15/4, V3=-t/4-1/8,
  V2=-7t^2/4+t/4+27/16, W4=t^2/4+t/4+7/96.
The gradient of Q is (2t-3/2,2t-1,2t-1/2,1/2), and its constant Hessian is
  [ 1/2  -1  -1/2  -3/2
    -1   -2  -1    -1
    -1/2 -1   1/2  -1/2
    -3/2 -1  -1/2   1/2 ].
Expanding the displayed derivatives and integrating ordinary powers of t from zero to one gives, respectively,
  e^(z/4) U1(z), U1(z)=-3z/2,
  e^(z/4) U0(z), U0(z)=-6z+3z^2/4-z^3/32.
The accompanying short exact symbolic script is an independent arithmetic replay of these polynomial simplifications; it does not compute native residues.

With the same overall signed-difference moment normalization as in the leading edge proof, divide the next coefficient by the leading one. Since [z^(j+1)] z^a e^(z/4), relative to [z^j] e^(z/4), is 4^(a-1)(j)_(a-1) (with zero when a-1>j), the ratio is
  (2j+1)(-3/2) -6 +3j - j(j-1)/2 = -(j^2-j+15)/2.
This includes j=0 automatically.

## Convert back to the native edge coefficient

Write a=j+2. Expanding the beta moment of (1-X)^a g_j(X) to the next order gives
  moment(n)=g_j(1) a! n^(-a-1)
      * [1+(- (a+1)(a+2)/2 -(a+1)g'_j(1)/g_j(1))/n+O(n^-2)].
Equating with the computed ratio yields the stated first derivative. Finally differentiating the degree-d Bernstein form at X=1 gives g_j'(1)=d(b_d-b_(d-1)), which yields the stated rational terminal ratio. A uniform bound on only this first derivative at one point cannot establish the sought uniform regional curvature: control of the nearby profile and higher derivatives is still missing.
