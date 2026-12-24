# Effective small-source theorem: 0<lambda<=1/2, no finite scan

Use physical positive linked modes from the exact native Catalan
row and true deficit. Put
  rho_lambda=(1-X)^2 Q(X),
  Q=(12/5)(1+X)+sum_(j>=1) u_j q_j(X),
  q_j=rho_j/(1-X)^2, u_j=lambda^(2j)/(2j)!.
All q_j>=0; hence Q>=12/5. For λ≤1/2 the following explicit
ordinary derivative estimate suffices:
  sum_(j>=1) u_j (||q_j'||∞+||q_j''||∞) < 7/5.            (1)

## Exact Bernstein estimates

For a nonnegative degree-d Bernstein row bounded by M, its first
difference row gives ||q'||<=d M and second difference row gives
||q''||<=2d(d-1)M. For mode j=1 the independently pinned native
rho Bernstein row of degree 5 is (13/25,21/50,2/25,0,0,0).
Dividing by (1-X)^2 gives
  q_1 = 13/25+(27/50)X-(46/25)X²+(39/50)X³ .
The degree-2 Bernstein row of q_1' is (27/50,-13/10,-4/5),
and ||q_1''||<=92/25. Thus the j=1 contribution in (1) is at
most (1/8)(13/10+92/25)=249/400.

For j=2 the native rho row degree 7 is
(1162,1029,301,42,0,0,0,0)/4900. The quotient q_2 has degree 5,
with entries multiplied by 42/[(7-k)(6-k)] for k≤5. Its row
is nonnegative and each entry is <3/10: the four nonzero entries
are 1162/4900, (7/5)1029/4900, (21/10)301/4900,
(7/2)42/4900. Hence its derivative sum is <(5+40)*3/10=27/2;
the weighted j=2 contribution is <9/256.

For j>=3 set N=2j+3, d=N-2=2j+1. Native rho Bernstein row is
positive or zero, with entry bound N+1 from exact mass c_M,j<=1.
Since q_j degree ≤N-2, the same quotient conversion makes its
nonnegative degree-d row entries <=M=(N+1)N(N-1)/2.
The derivative sum is therefore ≤d(2d-1)M. The weighted tail at
λ=1/2 starts at j=3 with upper 32760/46080. On increasing j
by one, the ratio is at most
  (1/4)/[(2j+1)(2j+2)] ×
  [(d+2)/d][(2d+3)/(2d-1)][(d+5)/(d+3)]
  ×[(d+4)/(d+2)][(d+3)/(d+1)].
All factors are decreasing. At j=3 the first pair gives 1/224
and the latter product is (9/7)(17/13)(12/10)(11/9)(10/8),
giving total <1/64. Consequently the tail is at most
 (32760/46080)*(64/63)=13/18.
Thus 249/400+9/256+13/18<7/5, proving (1), and all
termwise derivative sums are justified by the same factorial majorant.

## Physical implication

With v=log X, the exact radial logarithmic curvature is
  d_v² log(X rho_lambda)
    = X[-2/(1-X)² + Q'/Q + X Q''/Q - X(Q'/Q)²].
By (1), Q'+X Q'' <=12/5+7/5=19/5 and Q>=12/5; if the
numerator is negative this upper bound still applies. Hence the
bracket is strictly below -2+19/12=-5/12 uniformly for 0<X<1.
This is full native strict log-concavity, not just a sign at a
small set of X, and is valid all the way to λ=1/2.

Use the previous proved native-to-pin transfer, recorded in
ht-dn-Poisson-linked-source-pins-and-small-source.md, but now
with explicit λ endpoint. For clarity, y=-log X, m=X rho_lambda,
F(y)=∫_0^y m(s)ds. At λ>0 the exact j=1 deficit implies
Delta>=13 λ²/200>0. For m/(Delta+F), its log slope equals
h−m/(Delta+F), h=(log m)'; multiplying this slope by the
usual positive integrating factor gives a strictly decreasing
function because h'<0. The slope begins positive by m~C y²
and ends negative since m~C' e^-y, so every positive submaximal
level has the native two-sign-switch property. Apply the
established physical Gaussian confluent TP3 pin transfer to
obtain one ordinary maximum and strictly signed slopes on
the two sides for the actual linked elasticity. This reuses its
same kernel and assumptions; no new cutoff p or sample is used.

Combined with the separately verified [1/2,2] source strip,
this proves the fixed-source shape theorem for every 0<λ≤2 (equivalently 0<b≤1).
It neither includes λ=0 (zero total deficit) nor the full signed
Gaussian carrier, and it is not a large-source gap result.
No execution or publication.
