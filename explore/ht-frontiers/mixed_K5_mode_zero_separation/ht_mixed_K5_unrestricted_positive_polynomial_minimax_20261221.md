# Unrestricted positive-polynomial minimax for the physical K5 mode zero

> **Physical edge assignment correction.** The pinned physical implementation uses the half edge on `y–u`, not `x–u`, with ordinary edges `x–y` and `x–u`. The old two-critical-pair constant below is not certified for that physical assignment. This file is preserved as provenance for its stated edge assignment; see [the correction and scope](PHYSICAL_EDGE_ASSIGNMENT_ERRATUM.md).


Canonical fixed real mixed K5 2244343341, true physical moving mode
zero I. This proves exact parity-dependent flat residual minima and
a sharp asymptotic physical minimax at equal degree over *all*
bounded nonnegative polynomial residuals. It does not claim that
the Christoffel families minimize the finite-degree fixed physical
error, or that arbitrary nonpolynomial, rational, geometry-dependent
or cross-edge approximants obey this limitation.

A feasible residual R in variable S satisfies
  degree(R)<=M, 0<=R<=1 on [0,1], R(1)=1.
It defines the sign-preserving polynomial lower
  L(S)=(1-R(S))/(1-S)
of degree at most D=M-1 to the ordinary resolvent. Conversely any
nonnegative polynomial lower of degree at most D to that resolvent
gives such an R. For the physical product take these pairwise
lowers independently, with the positive Stieltjes mixture on the
half edge. One may choose different feasible R on each ordinary
edge under the same degree budget.

## Exact flat extremizers, both parities

The interval Markov-Lukacs factorization gives
\[
\begin{array}{ll}
M=2d: & R=a^2+S(1-S)b^2,\quad \deg a\le d,\ \deg b\le d-1;\\
M=2d+1: &R=S a^2+(1-S)b^2,\quad \deg a,\deg b\le d.
\end{array}
\]
For completeness apply real Fejer-Riesz to the nonnegative even
trigonometric polynomial R((1+cos theta)/2).
An elementary proof of that factorization is to multiply its real
symmetric Laurent polynomial of effective degree m by z^m.
The zeros are invariant under conjugation and reciprocal pairing;
on the unit circle they have even multiplicity from nonnegativity.
Take the interior roots and half of the unit roots, conjugate
pairs together, to obtain a real polynomial Q with
R((1+cos theta)/2)=|Q(e^(i theta))|² after scaling its positive
factor. If needed pad Q by a power of z to degree M. Recenter it by
e^(-i M theta/2). In even parity the real and imaginary parts
respectively have cosine integer frequencies through d and sine
integer frequencies through d, giving a and sin theta times b.
In odd parity the half-integer frequencies give cos(theta/2)
times a polynomial of degree d and sin(theta/2) times another,
by the elementary cosine recurrence. Since
sin²(theta)=4S(1-S), cos²(theta/2)=S, the stated forms follow.

Only a is constrained at S=1, where a(1)^2=1. Exact endpoint
Cauchy in the corresponding orthogonal basis hence gives
\[
 \inf\int_0^1 R(S)\,dS =
 \begin{cases}
  1/(d+1)^2 & M=2d,\\
  1/[(d+1)(d+2)] & M=2d+1 .
 \end{cases}
\]
The even case uses flat Legendre and was already attained by
the normalized square in the previous Lanczos result. For odd
parity use weight S on the interval. Put
   J_k(S)=Jacobi_k^(0,1)(2S-1).
Rodrigues gives
   J_k(S)=[d^k/dS^k(S^(k+1)(S-1)^k)]/(k! S).
By integration by parts it is orthogonal against lower
polynomials under weight S. Its leading coefficient is
choose(2k+1,k) and J_k(1)=1. One more integration by parts
gives squared norm choose(2k+1,k)Beta(k+2,k+1)
=1/[2(k+1)]. Thus the evaluation kernel at one has squared norm
sum_{k<=d}2(k+1)=(d+1)(d+2). The normalized extremizing a has
that kernel divided by (d+1)(d+2).

It remains to check the upper constraint R<=1, which is not
automatic from endpoint Cauchy and matters for positivity.
For odd case individually |sqrt(S) J_k(S)|<=1. Indeed in the
real symmetric tensor power Sym^(2k+1)(R²), apply the orthogonal
rotation with cosine sqrt(S), sine sqrt(1-S). The diagonal
matrix element of the normalized monomial state with k+1 first
and k second indices is
 sqrt(S) sum_(j=0)^k binom(k,j)binom(k+1,j)S^(k-j)(S-1)^j
 = sqrt(S) J_k(S),
by the binomial expansion (or Rodrigues). Unitarity bounds
its absolute value by one. The weighted endpoint kernel is
a convex combination of the J_k, so S a(S)^2<=1 as required.
The even case similarly follows from |Legendre_j|<=1.
Equality in the two quadratic problems forces b=0 and a
the appropriately normalized kernel up to sign, so R itself
is unique in each parity. These flat statements are exact for
every degree, not only asymptotic.

## A localization lower valid for every feasible polynomial

For any fixed epsilon in (0,1) and any feasible R of degree M,
multiply by S^K. This is still feasible at degree M+K, for
every nonnegative integer K. On [0,1-epsilon] its integral
is at most (1-epsilon)^K since 0<=R<=1; on the remaining
interval R S^K<=R. Therefore
\[
 \int_{1-\epsilon}^1 R(S)dS
 \ge \mu_{M+K}-(1-\epsilon)^K ,
\]
where mu_M is the exact flat minimum just proved. Taking
K=ceil[3 log M/(-log(1-epsilon))], for M>=2, gives
  liminf M² int_[1-epsilon,1] R(S)dS >=4
uniformly over every sequence of feasible R. No endpoint
localization assumption on the candidate sequence is needed.
In particular any finite positive weighted measure with
density bounded below by c-o(1) at this endpoint has
liminf M² times its residual integral at least 4c.
If c=0 the conclusion is only a zero bound: e.g. the even
Christoffel residual under weight 1-S has exact mass of order
M^-3, so a positive M^-2 constant cannot be asserted there.

## Sharp actual physical minimax, no concentration assumption

The fixed-chord coarea proof in
ht_mixed_K5_mode0_Lanczos_Christoffel_sharp_global_20261221.md
gives limiting physical residual densities C_- and C_+ on
the two ordinary critical pairs xy at -x and yu at +x. These
limits hold even if the ordinary pair is restricted to its
respective fixed small critical ideal cap; tangent scaling
has both sites approach that fixed anchor. Their sum is the
known C_* > 0. Such anchor events are projected shape events,
because the lifted squared distance to the ideal anchor is
2(1-a dot p), independent of transverse direction.
Take the caps disjoint. The pair events are then disjoint
in the physical triple, since site y cannot be near both
anchors simultaneously.

At any physical projected triple, let delta_e be a relative
deficit in one chosen pair kernel after its independent orientation
average. Original minus product of lower kernels is
full product times [1-product(1-delta_e)] >= full product
times delta_e, since all 0<=delta_e<=1. Apply that inequality
to the isolated xy defect on its critical cap event, and
to yu defect on its disjoint critical cap event. On the right
use the other two exact physical kernels, NOT their approximants.
Then the endpoint localization lower from the preceding section
and the fixed critical density limits imply
  liminf D² (I-I_lower,D) >= 4(C_-+C_+) = 4 C_* .
This holds even if a feasible residual sequence fails to
concentrate at the endpoint, or the other edge approximants
fail to converge. The potentially large other defects can
only increase the true product error; no subtraction is used.

The earlier even Legendre family attains equality asymptotically.
It suffices for all degree budgets by using the nearest lower
even residual degree (loss of one degree). In fact the exact odd
flat minimizer also attains equality at its own parity.
To see this, its normalized weighted kernel is
  a_d(S)=[J_d(S)-J_(d+1)(S)]/[(2d+3)(1-S)]
from Christoffel-Darboux and the leading coefficients/norms proved
above. The unitary estimate gives
  S a_d(S)^2 <= 4/[(2d+3)^2(1-S)^2] .
Also S J_k(S)=[L_(k+1)(2S-1)+L_k(2S-1)]/2: the right side
vanishes at S=0, equals 1 at S=1, and its quotient is the unique
degree k weight-S orthogonal polynomial by flat Legendre
orthogonality. Since interior Legendre polynomials tend pointwise
to zero, d² S a_d²→0 away from S=1 (apart from endpoints of
zero mass). Its exact flat mass thus localizes at S=1 by dominated
convergence, and the physical coarea argument transfers the
limiting density C_e to each critical defect. The uniform CD
bound away from the endpoint keeps the attached truncated factors
locally convergent; the half-edge Stieltjes endpoint density
vanishes as before. It follows that the odd minimizer has
  I-I_lower = C_*/[(d+1)(d+2)] + o(d^-2).
No assumption of a common lifted angle across the graph is used.

Therefore the physical leading constant 4 C_* is the genuinely
unrestricted asymptotic optimum in this bounded positive
polynomial-residual class, not just among squares or an
arbitrarily imposed endpoint-localized subclass. This is an
analytic minimax of approximation error, not an evaluation of
the period or a new finite-degree bracket.
