# An initialized system for all words on a graph

For a fixed graph and fixed residues of the powers modulo one,
one rational first-order system evaluates every strictly convergent
scalar integral. This includes every source coefficient at arbitrary
current order on a purely holomorphic graph. The dimension is the
normalized volume of the cotree polytope. At the initial point the
residue is nilpotent on a finite root cover. **Only the constant
vector is needed**, given below by finite products and derivatives
of the gamma function at rational arguments. There is no list of
periods to determine at any reference value.

The [earlier algorithm](README.md) reduces to a finite set of
convergent periods on the original graph. We use the sharper
[half-open enumeration](../../../notes/reviews/2026-12-13-rational-poles.md)
to obtain a new initial-value calculation. Normalized volume is
a sufficient size. Symmetries and other identities can make the
minimal size smaller. This construction does not require an
arithmetic classification of the periods.

## 1. All the data of the equation

Let $E$ be the edge count and suppose $E>1$. Delete the last
coordinate of every spanning-tree complement indicator, writing
$v_i$ for the shortened vector and $u_i=(1,v_i)$.
Let $x=(q,a)$ consist of a positive pole and the first $E-1$
edge powers. The last edge has power $nq-\sum a_j$ at $n$ loops.
Use the projective chart with last resistance one, and fix a
rational translate of $\mathbb Z^E$ for all $x$. For a deformation
parameter $z>0$ define
$$
 F_z(R)=\sum_i z^{w_i}R^{v_i},\qquad
 I_x(z)=\int_{(0,\infty)^{E-1}} R^a F_z(R)^{-q}
                         \prod_{j=1}^{E-1}\frac{dR_j}{R_j}.
$$
The target is $I_x(1)$. The admissible points are exactly the
interior of the full cone of columns $u_i$ by exponential decay
in logarithmic coordinates. If the cone has smaller dimension
there are no such points. The empty chart $E=1$ needs no
deformation.

Choose nonnegative integer heights $w_i$ making the lower
subdivision simplicial. More explicitly enumerate the invertible
$E$-column matrices $M$ with the following property. Write
$L_M$ for the linear functional taking the value $w_i$ at
each of its columns. Retain $M$ when $w_j\ge L_M(u_j)$ for
all $j$. Require strict inequality outside $M$ for each retained
matrix. Such heights exist by avoiding finitely many proper
hyperplanes and translating the heights by a common integer.
In the formulas each retained set of columns is used once.
Put
$$
 h(x)=\max_M L_M(x),\qquad
 V=\sum_M|\det M|.
$$
Indeed $h(x)$ minimizes $\sum w_i c_i$ over nonnegative
representations $x=\sum c_i u_i$. A point of the cone belongs
to the cone of $M$ precisely when $h=L_M$ there. This follows
by taking the lower faces of the convex hull at first coordinate
one. Their simplex volumes give $V$ in units of $1/(E-1)!$.

Choose a rational $\delta$ in the negative open cone with no
zero entry in any $M^{-1}\delta$. Assign $x$ to the cone
containing $x+\epsilon\delta$ for small positive $\epsilon$.
For $\lambda=M^{-1}x$, $\eta=M^{-1}\delta$ keep as **box points**
$$
 0<\lambda_i\le1\ \text{if }\eta_i<0,\qquad
 0\le\lambda_i<1\ \text{if }\eta_i>0 .
$$
Only interior points are assigned because the perturbation
points out through every exterior facet. Each box contains
$|\det M|$ points of the chosen translate, one per class modulo
$M\mathbb Z^E$. Let $D$ clear all denominators of $L_M$ and of
their values on the translate. Use $z=t^D$ and the normalized entries
$$
                          Y_x(t)=t^{D h(x)} I_x(t^D).
$$
The column $Y$ contains the $V$ box entries only.

For a point $y$ with pole $q_y$ put
$g_j(y)=h(y)+w_j-h(y+u_j)\ge0$. For every linear functional $l$
the following two rules suffice:
$$
\begin{aligned}
 q_y\sum_j l(u_j)t^{Dg_j(y)}Y_{y+u_j}&=l(y)Y_y,\\
 t\,Y_y'&=D h(y)Y_y-D q_y\sum_j w_j t^{Dg_j(y)}Y_{y+u_j}.       \tag{1}
\end{aligned}
$$
The first line is multiplication by $F_z$ and integration of
logarithmic derivatives. The second is ordinary differentiation.
All shifted points are interior, and these operations hold for
every positive $t$ by local uniform exponential bounds.

For a non-box point $x$ with assigned cone $M$ choose any $i$
with $\lambda_i>1$ or with $\lambda_i=1$ and $\eta_i>0$.
Put $y=x-u_i$, which stays assigned there.
Use the first line of (1) at $y$ with $l$ dual to column $i$
on $M$. Solve these rows simultaneously at the level of $x$,
using box points at that level and the level below. Each level
is finite since its polytope is bounded.

For clarity, order the points by decreasing slope
$s(x)=L_M(\delta)$ for their assigned cones. This slope is the
largest among the linear forms active at $x$, uniquely since the
perturbation enters just one cone. The scaled diagonal entry
after division by $q_y$ equals one. Any other constant term
uses $j$ outside $M$. Equality $g_j(y)=0$ means the assigned
cone at $y+u_j$ is active at $y$ and contains $u_j$.
Its slope is strictly smaller than $s(y)=s(x)$.
Thus the system on non-box columns is upper triangular with
unit diagonal at zero. All lowering rows are rational and
regular there. At zero a row for $x$ can use only boxes of
slope at most $s(x)$, by induction in the level and this
triangular order.

Applying this to the second line of (1) gives the desired system
$$
                  tY'=A(t)Y,\qquad A\in\mathbb Q(t)^{V\times V}. \tag{2}
$$
Here $A(0)$ is **strictly** upper triangular. Indeed in the
second line for a box point $y$ subtract the first line with
$l=L_M$ from the weighted sum, cancelling $D h(y)Y_y$.
All remaining terms are outside $M$, and each constant term
therefore uses only strictly smaller slopes. This argument is
valid even at overlapping faces and for integral powers.

## 2. The initial vector

For each box point $x$ with pole $q$, the entry of the constant
vector $C$ is
$$
 \boxed{\displaystyle
 C_x=[\epsilon^0]\sum_{M:\ L_M(x)=h(x)}
    \frac{\prod_i\Gamma(\lambda_i+\epsilon\eta_i)}
         {|\det M|\,\Gamma(q+\epsilon\delta_0)} .}                   \tag{3}
$$
Here $\delta_0$ is the first coordinate, $[\epsilon^0]$ takes the
constant Laurent coefficient and $\lambda,\eta$ are recomputed in
each active cone. Zeros in $\lambda$ are removed by
$\Gamma(u)=\Gamma(1+u)/u$. At most $E-1$ derivatives are needed,
since $q>0$. The linear Euler constant cancels between numerator
and denominator since $\sum\eta_i=\delta_0$.

Write $A(t)=\sum_{i\ge0}A_i t^i$. The exact local solution is
$Y(t)=\sum_{k\ge0}t^k P_k(\log t)$ with polynomial columns
determined by
$$
 P_0(l)=\exp(l A_0)C,\qquad
 (kI-A_0+\partial_l)P_k=\sum_{i=1}^k A_i P_{k-i}\quad (k\ge1).          \tag{4}
$$
The exponential terminates. On polynomials of bounded degree
$A_0-\partial_l$ is nilpotent, so each inverse in (4) is a
finite geometric sum. The proof below also gives a normally
convergent expansion on a small positive interval.
In particular, only the vector (3) must be supplied. For a
target outside the boxes use its rational lowering row from
(1) and remove the factor $t^{D h(x)}$.

Continue from small positive $t$ to $t=1$. The scalar integrals
themselves are analytic near every positive point since each
monomial is bounded by the denominator there before raising
the pole. Thus any poles of the system on this interval can be
bypassed in small complex disks. Explicitly, keep
$D(\max_i w_i)|\arg t|<\pi/3$ so the real part of the denominator
dominates half the corresponding positive sum. If all heights are
zero no restriction is needed. At the target take the analytic
value even when a lowering row has a pole. Equivalently use the
constant Laurent coefficient in a small circle around one,
enclosing no other pole. This requires no boundary period.
The prescription is an evaluation by a finite initialized
ordinary differential system. It imposes no simplification of
its connection constants.

## 3. Why the gamma products initialize the physical solution

Perturb the whole translate by $\epsilon\delta$. For sufficiently
small $\epsilon>0$ this keeps all assigned cones and box points
with their coordinates shifted, and all admitted lattice points
are strictly inside their assigned cones. Indeed finitely many
rational inverse matrices act on a fixed rational translate,
so all nonzero coordinates have a uniform gap from zero and
all nonintegral coordinates a uniform gap from integers. The
same statement for exterior facets proves that no new points
are admitted. In this proof use $X=x+\epsilon\delta$ and its
pole $Q$, leaving the original $x$ as a lattice label. Write
$X^{(i)}=X+u_i$ for a shift. Temporarily work before normalization
by powers of $t$.

For each $M$ let $J$ be the column indices outside $M$,
$r_j=w_j-L_M(u_j)>0$, $N_j=M^{-1}u_j$ for $j\in J$,
and $\beta=M^{-1}X$. For each class $\gamma$ of the original
translate modulo $M\mathbb Z^E$ define
$$
 \begin{aligned}
 G_X^{M,\gamma}(z)=
 \frac{z^{-L_M(X)}}{|\det M|\,\Gamma(Q)}
 \sum_{\substack{k\in\mathbb Z_{\ge0}^{J}\\
                 x+\sum_{j\in J} k_j u_j\in\gamma}}
 \left(\prod_{j\in J}\frac{(-1)^{k_j} z^{k_j r_j}}{k_j!}\right)
 \prod_i\Gamma\left(\beta_i+\sum_{j\in J} k_j(N_j)_i\right).
                                                                    \tag{5}
 \end{aligned}
$$
These are constructed solutions. Termwise expansion of a scalar
integral in its extra monomials over the full domain would not
in general be justified.

**Convergence.** For any finite set of $x$ the coefficients after
removing $z^{-L_M(X)}$ grow at most exponentially in $|k|=\sum k_j$,
uniformly on a sufficiently small complex circle in $\epsilon$.
The arguments of the numerator gamma functions are fixed shifts
of a rational lattice with bounded denominator. A small punctured
disk avoids all poles and even all integers in these arguments.
Write $b_i=\sum k_j(N_j)_i$. We have $\sum b_i=|k|$ since
the first coordinate of every $u_j$ is one. By recurrence or
the gamma estimate on the positive real axis and reflection
for negative arguments, the magnitude at entry $i$ is bounded
by a fixed polynomial in $1+|k|$ times
$\lfloor |b_i|\rfloor!$ for $b_i\ge0$ and its reciprocal for
$b_i<0$. The positive factorials are bounded by the factorial
of the sum of their arguments. The negative factorials and
$\prod k_j!$ in the denominator have the same summed argument
up to bounded rounding error. The multinomial theorem bounds
the quotient by an exponential, absorbing polynomial factors.
Thus (5) and termwise derivatives converge normally for small
positive $z$. This also works for each fixed small nonzero real
perturbation. The finitely many points required at any bounded
level can use one common interval.

**Equations.** Each column (5), as $X$ ranges through the
shifted points, obeys (1) before normalization. In the sum
$Q\sum z^{w_i}u_i G_{X^{(i)}}$, a column of $M$ multiplies the
term in (5) by its shifted gamma argument. Adding those terms
produces the vector $X+\sum k_j u_j$. An outside column $j$
reindexes to the same $k$ by incrementing the old $k_j$ by one.
This gives $-k_j u_j$, with exactly the stated class restriction.
The result is $X G_X$. Weighting by $w_i$ instead gives the
negative logarithmic derivative in $z$ by the same calculation.
Hence, after scaling the rows by $z^{h(X)}$, the $V$ columns
on the boxes solve the $V$-dimensional perturbed system. One
needs the equations only up to one unit above the box levels.

**Matching.** For an assigned $X$, its cone is the unique
maximizer. In the scaled matrix just one column has nonzero
limit at that row, the column of the assigned cone and the
class of $x$. Its limit is
$$
                 \frac{\prod\Gamma(\beta_i)}{|\det M|\Gamma(Q)}.       \tag{6}
$$
These entries are positive and on a permuted diagonal. This
proves independence on a small interval. The actual integral
has precisely the same scaled limit. Indeed use one extra
positive variable for the gamma integral and take logarithms
of all $E$ variables. This gives
$$
 \Gamma(Q) I_X(z)=\int_{\mathbb R^E}
       \exp\left(X\cdot y-\sum_i z^{w_i} e^{u_i\cdot y}\right)\,dy .
                                                                    \tag{7}
$$
Change to $a_i=z^{w_i}e^{u_i\cdot y}$ for the columns of
the assigned $M$. The scaled density is bounded by the product
of the gamma densities of arguments $\beta_i>0$ divided by
$|\det M|$, in the variables $a_i$. Every outside term has
positive height gap and tends pointwise to zero in the sum
in (7). Dominated convergence gives (6).
By uniqueness for a first-order linear system at an ordinary
point of the small interval, the physical box vector is a
constant combination of the constructed columns. These limits
make **all coefficients one**. The lowering equations give
the same expression for any prescribed additional points.

**Removing the perturbation.** At fixed small positive $z$ the
integral is analytic in the exponent perturbation. The series
above therefore give its constant Laurent coefficient, by
continuation from positive $\epsilon$ and uniform convergence
on the small circle. Normalize now by $z^{h(x)}$, with the
unperturbed $h(x)$. For each $M,k$ in (5) the unperturbed
power of $t$ is the nonnegative integer
$$
       D\left(h(x)-L_M(x)+\sum k_j r_j\right).
$$
The exponential $e^{-D\epsilon L_M(\delta)\log t}$
contributes only powers of $\log t$ in the constant coefficient.
At most $E-1$ factors can have poles because the unperturbed
sum of their arguments is $q+|k|>0$. Laurent coefficients
of the gamma products obey the same exponential bounds by
Cauchy's formula. Thus the expansion converges with at most
$E-1$ logarithms at every power. Power zero uses just the
active $M$ with $k=0$ and at log degree zero gives exactly
(3). Substitution in (2) proves (4), also at resonance.

## 4. Sharp logarithmic degree

This also determines the leading term at the initial point for
**each** admissible $x$. Take the common positive support of an
optimal representation $x=B\lambda$, with $\lambda>0$ now
restricted to just these columns. It is unique. Indeed every
minimizer uses only columns in any active $M$, where the solution
is unique. Put $k=\operatorname{rank} B$, $r=E-k$ and let
$$
 \mathcal D_x=\{y:\ u_j\cdot y\le w_j\ \text{for all }j,\
                           x\cdot y=h(x)\}.
$$
The dimension of $\mathcal D_x$ is $r$ and its volume below uses
ordinary Euclidean measure in its affine plane, with volume one
for a point. Then
$$
 \boxed{\displaystyle
 \lim_{z\downarrow0}
  \frac{z^{h(x)} I_x(z)}{(-\log z)^r}
  =\frac{\operatorname{vol}_r(\mathcal D_x)}
              {\sqrt{\det(B^{\mathsf T}B)}}\,
                 \frac{\prod_{i=1}^k\Gamma(\lambda_i)}{\Gamma(q)} .}   \tag{8}
$$
In particular the logarithmic degree is exactly $r$. The volume
ratio is rational, as follows by triangulating in rational
coordinates orthogonal to $B$ and completing to a square matrix
with the columns of $B$. The leading term in (8) has no signed
cancellations.

To justify the dimension, $\mathcal D_x$ is nonempty by any
active $L_M$, identified with its coefficient vector. It is
bounded since $x$ is interior. Otherwise its recession cone
would give a nonzero direction pairing nonpositively with every
column and to zero with $x$. Every point of $\mathcal D_x$ has
equalities on the columns of $B$. Starting with one active
$L_M$, change its values on the other basis columns by small
negative amounts. Every column outside $M$ already has strict
inequality. This gives a relative interior point $y_0$ with
only the indicated equalities, proving the dimension claim.

In (7) put $s=-\log z$ and write
$y=s(y_0+\theta)+v$, with $v$ in the span of $B$ and
$\theta$ orthogonal to it. The Jacobian is $s^r$. After
normalization the first factor of the integrand is
$$
           \exp\left(x\cdot v-\sum_{i\in B} e^{u_i\cdot v}\right).
$$
The other factor tends almost everywhere to the indicator of
$y_0+\theta\in\mathcal D_x$. For domination, boundedness of
$\mathcal D_x$ gives
$\max_j u_j\cdot\theta\ge c|\theta|$ for some $c>0$
on its direction space when $r>0$. Thus for
$|\theta|>C(1+|v|)$ with $C$ large and $s\ge1$, at least one
outside exponential in the sum in (7) is at least
$\exp(c|\theta|/2)$. This bounds the $\theta$-integral by a
polynomial in $1+|v|$. The first factor in $v$ has all polynomial
moments by the ordinary gamma integral, since $\lambda>0$.
The same calculation without the extra polynomial gives
$\prod_i\Gamma(\lambda_i)/\sqrt{\det(B^{\mathsf T}B)}$.
This proves (8).

**Exact nilpotence.** Let $b(x)$ denote the number of positive
columns in the optimal representation. In the reduction of
a non-box row at zero every contributing box has at least
$b(x)$ such columns. Indeed if $x=y+u_i$ in the assigned cone
of $y$, the coefficient of $Y_y$ is
$(\lambda_i-1)/q_y$, which vanishes whenever removing $i$
shrinks the support. For any outside $j$ with $g_j(y)=0$ the
optimal representation of $y+u_j$ adds column $j$ to that
of $y$ without changing the other coefficients. Its support
therefore has size $b(y)+1\ge b(x)$. The finite triangular
induction of §1 proves the assertion. Applying the same rule
to the derivative at a box shows
$$
            (A_0)_{x,x'}\ne0\quad\Longrightarrow\quad
                                b(x')\ge b(x)+1.
$$
Consequently the nilpotence index of $A_0$ is at most
$1+\max_{x\ \mathrm{box}}(E-b(x))$. At a maximizing box the
coefficient of this highest log power is nonzero by (8).
By (4) the upper bound is attained. The maximum is unchanged
if one ranges over the entire admissible translate since all
lowering rows are regular at zero and (8) applies everywhere.
In particular this is a computable **exact** index using just
the subdivision and the residues. Each $P_k$ in (4) obeys
the same bound on degree as $P_0$.

## 5. Source moments at arbitrary loop order

In the [current-volume expansion](../twistor-wheel-periods/README.md#a-finite-sum-of-individually-convergent-integrals)
a surviving minor uses $E$ affinely independent tree complements.
A product of $m$ marked original currents contributes $m$ more
complements, independently chosen. Its numerator coefficient
uses the signed determinant of tree responses times the product
of their prescribed component readings. All depend polynomially
on the balanced sources with rational coefficients. Each resulting
power point is interior since it is a sum of the independent basis
columns and additional columns of the same cone. Thus for an
arbitrary fixed graph a **single system (2) for integer points**
serves every bare and marked source polynomial, including arbitrary
prescribed edges and component lists. One forms the finite polynomial
combination of rational rows or evaluates any one coefficient by
the same steps. Vanishing minors require no integral.

The same construction applies to every rational pole and power
class of a fixed graph, in particular to half-integral levels
with rational Gaussian numerators expanded into monomials.
One must first ensure termwise convergence, collecting identical
monomials for a signed polynomial as in the
[interior criterion](README.md#1-convergence-and-a-fixed-congruence-class).
A bounded common denominator needs just finitely many systems.
These are evaluations in regular singular initial-value form at
zero. They do not assert a multiple zeta alphabet for the
connection to one.

## 6. Exact computation on the tetrahedron

In lexicographic spanning-tree order with edges $01,02,03,12,13,23$,
take heights
$$
           (2,2,5,8,9,3,3,11,5,9,7,2,7,11,5,4).
$$
At integral powers use $\delta=-(92,39,41,47,44,44)$ and $D=2$.
The lower cones have determinant magnitudes one (30 times)
and two (6 times). They give 42 box points. At $q=2,3,4,5,6$
their counts are $1,10,20,10,1$. In this order of powers
the ranks of $A_0,A_0^2,A_0^3,A_0^4$ are $19,8,1,0$.
The logarithmic degrees at order zero are $0,1,2,3$ with
multiplicities $4,12,20,6$. For $x=(2,1,1,1,1,1)$ the first
four coefficients of $t^{11} I_x(t^2)$, in $l=\log t$, are
$$
\begin{aligned}
 (P_0)_x &=\pi^4/4+\pi^2(8\log^2 2-15l\log 2+27l^2/4),\\
 (P_1)_x &=0,\qquad (P_2)_x=-\pi^3,\\
 (P_3)_x &=-\pi^3+5\pi^2/12+45l^2/4-21l/2+3.
\end{aligned}
$$
The [independent check](../../../notes/reviews/2026-12-14-initial.md)
uses the area of the dual quadrilateral for (8) and a second
perturbation for the expansion through order two.

The [exact computation](initial.py) builds the matrix coefficients
through order six by the lowering rows of (1). It evaluates (5)
separately, testing the pole cancellation on all 1,000 contributing
products after summing. For the latter use the expansion of
$\log\Gamma(1+z)$ with coefficient $(-1)^k\zeta(k)/k$ for $k\ge2$.
At $1/2$ multiply this coefficient by $2^k-1$ and subtract
$2\log 2$ from the linear coefficient by duplication. Ordinary
recurrence supplies all integer shifts. The resulting polynomial
arithmetic uses rational coefficients in $\pi,\log 2,\zeta(3)$,
$\zeta(5),l$, with no assumption of independence needed.
All 1,764 logarithmic derivative and multiplication identities
and 294 differential rows agree. The [receipt](initial.json)
gives the coefficient and matrix hashes. The check is local at
the initial point.

Run from this directory with Python and python-flint.

~~~sh
python3 -B initial.py | cmp - initial.json
~~~
