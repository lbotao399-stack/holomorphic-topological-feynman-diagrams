# Eliminate both quadratures in the small-p linked-DN pilot

Scope: [1,9/8] source, p in [1/32,33/1024], optionally smaller
subcells; not a global p algorithm. No test was run. The earlier
unresolved quadrature packet is not rerun.

Write h=sqrt(p), U=sqrt(X), c=2/sqrt(pi), and E(s)=exp(s²)erfc(s).
For the physical T~BetaPrime(3/2,1/2) the Laplace transform is exactly
L(s²)=(1+2s²)E(s)-c s. Indeed, for real a>0 and x>=0,
I_a(x)=int t^(-1/2) exp(-xt)/(t+a)dt=pi a^(-1/2)E(sqrt(ax)).
To prove it, represent 1/(t+a)=int exp(-(t+a)y)dy by Tonelli,
perform the t gamma integral, and substitute v=sqrt(a(x+y)).
Differentiation in a under the integral is dominated in compact
positive a intervals. Since t/(1+t)^2=1/(1+t)-1/(1+t)^2,
L=(2/pi)(I_1+partial_a I_a at 1), giving the claimed expression.

The entire function E obeys E'=2sE-c, E(0)=1. Its coefficients
a_0=1, a_1=-c, a_n=2a_(n-2)/n satisfy
L(s²)=sum_(n>=0) (n+1)a_n s^n (the n=1 case uses the explicit -cs).
This turns both scalar T integration and positive X integration into
one short polynomial; no scalar bins, endpoint erf calls or X bins
remain. For raw native rho_j(X)=sum_r b_(jr) X^r use exact
  M_(jn)=int X^(n/2)rho_j(X)dX = sum_r b_(jr)/(r+1+n/2).
This is rational, nonnegative, <= c_M,j <=1. The n-even a_n are
rational; n-odd factor the common c with a negative rational.
If C_A,j is the exact rational beta A normalization, then
  H_j=C_A,j - sum_(n>=0) (n+1)a_n M_(jn) h^n,
  G_j=-sum_(n>=1) (n/2)(n+1)a_n M_(jn) h^n,
  DG_j=-sum_(n>=1) (n/2)^2(n+1)a_n M_(jn) h^n,
  D²G_j=-sum_(n>=1) (n/2)^3(n+1)a_n M_(jn) h^n.
In H_j compute C_A,j-M_(j0)=delta_j exactly *before* enclosure.

Here h<=1/5; |a_n|<2 for all n. First omitted n=21 after keeping
n<=20. For each m<=3, the uniform absolute omitted derivative
bound is <(4/3)*2*22*(21/2)^3/5^21 < 10^-9, since successive terms
increase their polynomial factor by at most (22/21)^3*(23/22)
and the full ratio is less than 1/4.
Summing the retained modal weights costs at most cosh(2)<4; add independently the previous j>=13
factorial tails (<2e-18 times the respective global scalar bounds).
Polynomial differentiations and integrations are valid because all
differentiated series converge normally on bounded complex s disks.

Directed pilot recipe: exact low j=0..12 native data and beta
normalization as in check.py, retain n=0..20. Use rational enclosures
for c by squaring against a certified rational pi interval; use h
bounds by rational integer square root, no floating endpoints.
Can simply exploit terms' alternating signs and evaluate powers at
both bounds, or prefer exact interval Horner in centered h and
centered lambda using the binomial shift to reduce dependencies.
For individual cells, combine directed H,G,DG,D²G boxes and use
strict sign J=H DG-G² or DJ=H D²G-G DG<0, verifying H>0.
Failure is inconclusive; fixed subcells chosen up front, no scan
or widening until separate authorization. No claim that the pilot
will pass or that its local result closes the full compact rectangle.
