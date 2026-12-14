# Inverting the one-loop measurement with two tangent directions

We use the [character and fan conventions](../../explore/twisted-holography-N4/annular-handle/unmarked/handle-descent.md)
at $N\ge2$ and $g\ne0$. Inputs are polynomials in the jets of the
superfield, with their original exterior signs. We give a criterion
for the one-loop test to imply all positive-loop tests, extend the
triangle inversion to **two independent tangent directions**, and
check the saturation and character obstructions.

## Two-direction criterion

A component has support $A\subseteq\{1,2,3\}$ if it multiplies
the monomial $\theta^A$ in $C$. Let $F$ consist of the supports
occurring with at least one tangent derivative in the input $O$.
The following condition suffices. For every pair of letters in
one monomial of $O$ of supports $A,B$ with $A\cup B=\{1,2,3\}$,
we can partition
$$
             A\cap B=S\sqcup T,\qquad S,T\notin F.
$$
Empty parts are allowed. For example, all jets of the three
partners $\beta_i$ can occur in both tangent directions if
ghosts and scalars are undifferentiated and each monomial contains
at most one top component $b$, itself of arbitrary jet order.
In that example every relevant intersection has size at most
two and can be partitioned into parts of size at most one.

Under this condition the following are equivalent.

1. $Q_1 O=0$.
2. Every coefficient of the contracted two-spoke Hessian $H$ in
   the [one-axis test](../../explore/twisted-holography-N4/annular-handle/unmarked/handle-descent.md#recovering-the-two-contracted-letters-from-one-loop)
   vanishes, now with two-component jet variables $p,q$. In its
   definition replace $p^j\nabla_{A,j}$ by $p^\alpha\nabla_{A,\alpha}$
   summed over both jet orders $\alpha=(\alpha_1,\alpha_2)$, and
   likewise for $q$. In the Hessian subscript $A$ denotes color.
3. $Q_nO=0$ for every $n\ge1$.

Indeed the two variational derivatives supply $\theta^{A^c}$
and $\theta^{B^c}$, so a nonzero term requires the indicated
union and leaves the intersection for the output components.
Read the jet pair of supports $S,T$. Both output jets have
positive tangent order, so neither can be a spectator. Their
coefficient, as a polynomial in the two momenta, recovers
$$
       (p_1q_2-p_2q_1)\,\mathcal T H_{DE}
$$
in the complementary $\theta$ coefficient, for all colors
$D,E$, up to the fixed nonzero normalization and ordering sign.
Here $\mathcal T$ is the [displaced triangle](../../sources/LLC_main.tex#L2697)
acting on momentum **vectors**. The exchange of the two odd
endpoint superfields cancels the exchange sign of the spin
contraction and the two orders give equal contributions. When
$S=T=\varnothing$ the jets are odd. If the colors coincide,
the displayed polynomial is antisymmetric under momentum
exchange and the coefficients with two equal jets already vanish.
Every remaining unordered pair thus reads the two equal signed
contributions. The spin polynomial can be canceled because its
leading coefficient is one, including over the exterior algebra.

### Exact inverse

Keep $P=p+q$ fixed and write $h(p)=H(p,P-p)$. In variables
$a=1-r-s$, $b=s$ the operator becomes
$$
  (\mathcal T h)(p)=\int_{a,b\ge0,\ a+b\le1}h(ap+bP)\,da\,db .
$$
For any vector $v$ let $E_v=v\cdot\partial_p$ with $P$ fixed.
The inverse is the differential operator
$$
               (2+E_{p-P})(1+E_p).
$$
In fact the rightmost factor integrates the $a$ derivative of
$a h(ap+bP)$ and yields $\int_0^1 a h(P+a(p-P))\,da$.
The leftmost factor now integrates the derivative of
$a^2 h(P+a(p-P))$ and gives $h(p)$. This works in any number
of momentum coordinates. On the two-direction degree-$m$
space the determinant of $\mathcal T$ is
$$
  \prod_{j=0}^m \big((j+1)(j+2)\big)^{-(j+1)(m-j+1)} .
$$
Indeed the transfer is triangular in degree $j$ of $p$ at
fixed $P$, with leading multiplier the integral of $a^j$.
This proves $1\Rightarrow 2$. For $2\Rightarrow 3$, fixing the
orders of the first two spokes of a longer fan leaves exactly
the corresponding contracted Hessian coefficient, up to sign,
under the remaining commuting variational derivatives. The
displacement integrals are independent of the two internal input
colors. The converse $3\Rightarrow 1$ is direct. The same
inverse in one dimension verifies the one-axis argument with
its distinct hypothesis of no differentiated ghost.

### Exact color kernel

For two fixed jet orders let $h_{AB}$ be the uncontracted Hessian
in traceless colors, with $d=N^2-1$ such colors. Orders need
not agree. The double commutator vanishes precisely when
$$
          h_{AB}=-h_{BA},\qquad
          \sum_{A,B}h_{AB}[t_A,t_B]=0 .
$$
To see this, transpose the double commutator as an operator for
the color trace pairing. It reverses the two adjoint actions.
The symmetric and skew parts must therefore vanish separately.
For the symmetric part the tensor identity
$K\otimes I+I\otimes K=2\sum h_{AB}t_A\otimes t_B$ with
$K=\sum h_{AB}t_A t_B$ holds in the matrix algebra tensored
with its opposite. Taking one trace and then both traces kills
$K$, so the symmetric tensor vanishes. For the skew part the
Jacobi identity reduces the test to one adjoint action. Its
argument is a traceless matrix and hence must vanish. Since the
bracket is onto, the dimension of this kernel on ordered color
pairs is $d(d-3)/2$. At $N=2$ the full ordered Hessian must
vanish. At equal jet orders the Hessian is symmetric, and the
same conclusion holds at every rank.

## Representative obstruction and repair

In the cyclic triple test, terms leaving exactly one partner
separate all three unordered input pairs. The differentiated
scalar in such a term cannot come from its dressing. The two
ordered color contractions thus give the joint anticommutator
test of the [saturation proof](../../explore/twisted-holography-N4/annular-handle/unmarked/handle-descent.md#exactly-when-the-three-cyclic-gravitons-reach-order-two).
After setting two scalars equal to a regular diagonal and choosing
the third with nonzero off-diagonals, a vector in the kernel
must be diagonal and have all diagonal entries equal. This
verifies the injectivity on traceless colors over the rational
function field. Localization is injective on the free exterior
module. The only possible delay to two loops is therefore full
traceless first-ghost saturation.

In the embedded Pauli block, let $Z_{ij}=\epsilon_{3ij}$.
The cubic signed color matrix on three copies of color three
is $6 Z^3=-6 Z$. With the trace factor $1/8$, the difference
of the entries $12$ and $21$ and the
[two-loop prefactor](../../sources/LLC_main.tex#L4080) give
$\mathrm i g^2/(32768\pi^4)$. It is odd under transpose as a
two-loop output on the invariant input. All character coefficients
are transpose even, so it cannot cancel against a one-loop output
on such coefficients. The corresponding repair identity on all
Hessian degrees $r$ is $Q_0(W T)=(3d-r)\Omega T$ in the relative
calculation for homogeneous Hessian polynomials $T$ with relatively
closed scalar coefficients. Indeed applying $Q_0$ to $T$ and then
multiplying by $W$ inserts $\sum u_j\partial^L_{u_j}$ against
$\Omega$. Gauge terms cancel for invariant products. In particular
the required factor at $r=2$ is $3d-2$. This corrects a specified
representative whose leading saturated term is already classically
exact.

## The rank-two derivative threshold

For the two-color case, center separately and put
$A_i=\partial_{\theta_i} C$ in traceless colors. With no tangent
derivatives the single-graviton character is generated by the
coefficients of the pairings $A_i\cdot A_j$ by the two-by-two
characteristic equation. Test a coefficient by writing it as
$\int d^3\theta\,F^{ij}(\theta) A_i\cdot A_j$ with symmetric
$F^{ij}$. Its variational derivative is, up to the indicated
extraction's ordering sign,
$$
  2\partial_{\theta_i}(F^{ij} A_j)=
                  2(\partial_{\theta_i}F^{ij})A_j .
$$
The other term cancels by antisymmetry of the two odd derivatives.
Thus the two partners entering a one-loop cross term are at the
same $\theta$ as both output letters. The identity for a contracted
pair of three-index alternating tensors expresses this term by
products of scalar pairings at that same point. All these pairings
are coefficients of the character with tangent parameters restored.
Every single graviton is closed, and the loop contracts only two
letters, proving that the one-loop output on derivative-free
products belongs to the full character algebra.

For an independent check of the failure with one derivative, take
$t_1,t_2,t_3$ the Pauli matrices divided by two and write
$A=\cos(\phi)t_1+\sin(\phi)t_2$, $D=\partial_\phi A$, $B=t_3$.
The angle $\phi(x,y)$ is any formal tangent series with zero
constant. Use three odd constants $\xi,\eta,\zeta$ and take
$$
  C=\mathrm i g(x\xi+y\eta)B+\theta_1 A-\theta_1\theta_2\zeta D.
$$
All pairings of first superderivatives are fixed independently of
$\phi$. In particular the mixed term with the first odd derivative
and a tangent derivative is proportional to the derivative of
$A\cdot D=0$. Higher traces follow by the characteristic equation.

Take $G=\operatorname{Tr}((\gamma^1)^2)$ and
$H=[\theta_2\theta_3]\operatorname{Tr}(A_1 A_2)$. In the
cross term for $G(0)H(x,y)$ only the $\beta_1\beta_3$ term of
$H$ contributes, with the hit on $\beta_1$. The two output ghost
jets are constant, so the displaced triangle has its ordinary
area $1/2$. Both spin orders add. With the two physical traces
the result is
$$
       -\frac{g^2}{64\pi^2}\,\xi\eta\zeta\sin(\phi(x,y)),
$$
since $A(0)\cdot D(x,y)=-\sin(\phi(x,y))$ in component coordinates.
A single tangent derivative detects a difference. Even all the
Taylor coefficients can be prescribed independently by taking
the formal inverse sine on a series with vanishing constant term.

## Checks

The [independent program](2026-12-13-handle-jets.py) expands the
triangle on all 715 monomials through total degree nine, multiplies
and divides by the spin form, then applies the differential
inverse. It computes ordered color ranks for $N=2,3,4,5$, checks
all 512 two-color exterior monomials in the repair identity and
the cubic color coefficient, and checks the sixteen frame pairings
and the two-point formula above. As a second frame comparison,
set both $\gamma^1$ and $\gamma^2$ to the same rotating $A(x)$
at angle $x$, and all partners to zero. Use the original $G$
and $\operatorname{Tr}(\gamma^2\beta_1)$ with separate arguments
$z,w$. The corresponding coefficient in units of
$g^2\xi\eta/(64\pi^2)$ is $\cos(z-w)$. The program checks
all 441 ordered pairs of derivatives through order twenty in
each argument against this formula.

~~~sh
python3 -B 2026-12-13-handle-jets.py | cmp - 2026-12-13-handle-jets.json
~~~
