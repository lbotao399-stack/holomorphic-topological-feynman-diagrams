# Logarithmic systems for all 62 marks on the two adjacent cores

The [17 and 45 marked terms](diagonal5.md) on five-loop cores 1
and 2 have **two-dimensional formulas**. The two remaining
ratios are $g,f$ below. In the last integrated variable $w$
the coefficients use fundamental matrices of logarithmic systems
of size **at most 128**. This bound is per diagonal block.
It holds at arbitrary powers in the polynomial numerator.
We give the sites, matrices, initialization and endpoint rules.
We do not infer a rank of integrated physical coefficients.

The order of integrations is important. Translate the two
adjacent lengths but interleave their integrations with the
two diagonal terminal entries. Keep the complete elliptic
integrals on the first core as a column in the system. This
avoids taking derivatives of a family of hyperelliptic period
matrices in two independent parameters.

## Two lists of bilinear factors

Use the [marked permutations](diagonal5.json) to place the root
on edge 3 on core 1 and on edge 3 or 4 on core 2. Transform
the entire ordered numerator, with no symmetry factor. Keep
the $\pi$ and the normalization of the [adjacent integrals](seven5.md#four-terminal-network).
Use the inverse grounded response
$$
 H=\begin{pmatrix}u&w&g\\w&\ell&f\\g&f&h\end{pmatrix},
 \quad D=\det H .
$$
For this note write $a,b,e,G,c,d$ for the **barred** conductances
of the [diagonal chart](diagonal5.md#coordinates-and-marks),
in lexicographic pair order. Thus the physical conductances
are these divided by $D$. Use $h=1$ after forming the Jacobian.
Take all six bars positive. This implies positive definite $H$
away from $D=0$, since its adjugate is then a positive grounded
Laplacian and $h=1$. Indeed all three eigenvalues of $H$ have
the same sign. On core 1 impose also $w>g$ and $f>g$ from
$ad>bc$ and $eG>bc$. On core 2 split the shared conductance
directly. There is no ratio of differences needed in this split.

More precisely, form the absolute Jacobian of all seven
[exterior lengths](seven5.md) including $h$, in the six independent
entries of $H$ and the split below. Use the original length
formulas at the physical conductances. Drop $dh$ with unit
radial factor and include $(V/D)^{-15/2}$ and the distinguished
root, with $V$ the exterior factor defined in that calculation.
Write the inner determinant as $\mathcal U=U/(V/D)$ for the
full cycle determinant $U$.

Set
$$
 v=x+u,\qquad L=y+\ell
$$
with $x,y$ the two adjacent lengths and Jacobian one. Thus
$v>u,\ L>\ell$. After the split and the three incident
integrations use the order
$$
                   v,\quad u,\quad L,\quad\ell,\quad w .
 \tag{1}
$$

### Inner factors

Put $X=v-w,\ Y=L-w$ and
$$
 \begin{aligned}
 A&=X+Y,& B&=wA+XY,& R&=hA-(g-f)^2,& W&=fX+gY,\\
 C&=D\big|_{u=v,\,\ell=L},&
 (B_1,B_2,B_3)&=(B-W,R-W,W),\\
 &&(D_1,D_2,D_3)&=(R,B,B+R-2W).
 \end{aligned}
$$
Then $AC=BR-W^2$ and $\mathcal U=C+\sum D_i t_i+
A\sum_{i<j}t_it_j$ in the three incident lengths. The
[incident rule](adjacent.md#isolating-just-three-moving-moments)
gives rational multiples of
$$
           1/\sqrt C,\qquad
           \alpha_i/\sqrt A,\quad
           \alpha_i=\arctan(B_i/\sqrt{AC}).
$$
The rational factors have poles only in the eight factors
$A,C,B_i,D_i$. The total derivative of the second type has
diagonal part $-\tfrac12 d\log A$ and connects to the first
with a rational coefficient. Indeed
$$
 \frac{d\alpha_i}{\sqrt A}=
 \frac{C\,dB_i-B_i(dC+C\,d\log A)/2}{D_jD_k\sqrt C},
 \qquad \{i,j,k\}=\{1,2,3\}.
$$
The first type has diagonal part $-\tfrac12d\log C$.
Every one of the eight factors is affine separately in $v,L$.
In particular the finite $v$ sites are fractional linear
functions of $L$.

### Exterior factors

Besides the six bars and $D$, include $a+b,c+d$. The remaining
possible rational factors depending on $u,\ell$ are
$$
 \begin{array}{c|l}
 1 & a+c,\ b+d,\ u-w,\ \ell-w+g-f,\ b-c\\
 2 & ab+(a+b)G,\ D-eu .
 \end{array}
 \tag{2}
$$
Each is affine separately in $u,\ell$. In the first row use
$$
 M=\frac{ad}{bc},\quad \rho=\frac{eG}{bc},\quad
 F=\frac{G(a+b)}{b(a+c)},\quad S=\frac{G(c+d)}{c(b+d)}.
$$
The split is $1<\zeta<\rho$ with physical $z=ab\zeta/(GD)$.
The [elliptic split](diagonal5.md#the-split-on-core-1) works
without trading $\ell$ for $\rho$. The rational exterior lengths
and their derivatives introduce only the bars, $D$, $M-1$,
leading sums and the split factors $\zeta,\zeta-1,\rho-\zeta,
\zeta+F,\zeta+S$. Since $M-1=(w-g)D/(bc)$ and
$\rho-1=(f-g)D/(bc)$, the only extra possible sites from
reducing in $\zeta$ come from the two negative poles. The
four shifted numerators are those of the
[diagonal calculation](diagonal5.md#no-more-than-eight-branch-points-per-state).
For the collision of the two poles the factorization
$$
 (a+b)c(b+d)-(c+d)b(a+c)=(b-c)(bc-ad)
$$
completes (2).

On core 2 use $z$ equal to $D$ times the physical split
coordinate. Thus $0<z<G$ and the two star factors after
multiplication by $D^2$ are $cd+(c+d)z$ and
$L_2(z)=ab+(a+b)(G-z)$. The Jacobian follows directly
by substituting the inverse stars and the single reciprocal
edge. The [conic split](diagonal5.md#the-split-on-core-2)
uses $s=0,G,p$ with $p=-cd/(c+d)$. For the extra collision
use
$$
                 (c+d)L_2(p)=D(D-eu).
$$
This proves (2) for the second core as well.

We distinguish the rational factors from the factors of the
**homogeneous** differential equation for each function. Denote
by $r$ its number of entries. In the table, $j=d,c$ respectively
for mark 3 or 4 on core 2. The entries in the third column
list all homogeneous factors depending on $u,\ell$.

| Core | Function | Factors | $r$ |
|---|---|---|---:|
| 1 | Complete column | $b,c,e,G,D$ | 2 |
| 1 | Pole at $-F$ | $a+b,a+c$ | 1 |
| 1 | Pole at $-S$ | $c+d,u-w,\ell-w+g-f,b+d$ | 1 |
| 2 | Endpoint $G$ | $D,j,e,a,b$ | 1 |
| 2 | Endpoint zero | $D,j,e,ab+(a+b)G$ | 1 |
| 2 | Pole at $p$ | $j,e,D-eu,c+d$ | 1 |

For explicit matrices take the function divided by the square
root of its class. Move any rational square into the outside
multiplier. On core 1 take the complete column
$(\mathbb K(1-\rho),\mathbb E(1-\rho))^{\mathsf T}$ with class
$D(M-1)$, represented by $(w-g)bc$. Add its
[Legendre matrices](move0.md#explicit-systems-in-the-final-ratio)
at argument $1-\rho$ to the scalar logarithmic derivative
of the inverse root. At the negative poles use the
[normalized simple integrals](elliptic0.md#transport-on-the-moving-cubic)
with $q=(\zeta-1)/(\rho-1)$. Multiply the original class
$D(M-1)$ by $F(F+1)(F+\rho)$ or $S(S+1)(S+\rho)$
respectively. Up to squares these give
$$
 \begin{aligned}
 &g(h-f)(w-g)(a+b)(a+c),\\
 &(w-g)(c+d)(u-w)(\ell-w+g-f)(b+d).
 \end{aligned}
$$
The derivatives of the normalized simple integrals connect
only to the complete column with rational coefficients after
the roots are included. On core 2 use the classes $D(j/e)L_2(s)$.
The two endpoint functions are constants before dividing by
the roots. The normalized simple pole connects only to these
functions by the conic rule. Thus all remaining diagonal
matrices are the scalar $-\tfrac12d\log$ of the stated class.
The only sites needed in lower coefficients are among the
rational factors already listed.

## A transfer with no nonresonance hypothesis

The following matrix rule extends the [simple-pole calculation](move0.md#explicit-systems-in-the-final-ratio).
Let $s$ be the integration variable and let $Y$ now denote a
column of size $r$ whose total derivative has form
$$
 dY=\left(B+\sum_j A_j\,d\log(s-p_j)\right)Y+T.
 \tag{3}
$$
Here $B$ is a sum of constant matrices times logarithmic
differentials independent of $s$. The $p_j$ depend on the
other parameters, and the $A_j$ are constant matrices. Call
sites with $A_j\ne0$ active. Other sites can be included with
zero matrices. The column $T$ uses strictly lower functions
and rational one-forms, with poles among the same full list
of sites. Products are treated by the product rule.

Decompose outside rational multipliers into partial fractions.
Keep the integrals of $Y/(s-p_i)^k$ for $k\ge1$ and of $s^kY$
for $k\ge0$ as needed. For $k=1$ write $I_i$ for the integral.
The coupled homogeneous block consists only of the active simple
moments and is
$$
 dI_i=B I_i+
    \sum_{j\ne i}A_j\,d\log(p_i-p_j)(I_i-I_j)
       \quad \text{modulo lower terms}.
 \tag{4}
$$
Each inactive simple moment is a separate block after these.
Its matrix, and likewise that for any higher finite moment at
$p_i$, is
$$
                  B+\sum_{j\ne i}A_j\,d\log(p_i-p_j).
 \tag{5}
$$
For polynomial moments the matrix is $B$.

To check all the lower terms use velocity $dp_i$ in the
finite case and zero in the polynomial case. Include endpoint
values of the integrand times the endpoint velocity minus the
chosen velocity, with opposite signs at the two ends. Include
$T$ evaluated along this velocity against the original rational
kernel. The remaining terms in the finite case, for each
$j\ne i$, have multiplier
$$
 A_j(dp_i-dp_j)\frac1{(s-p_i)^k(s-p_j)} .
$$
The coefficient at order $k$ at $p_i$ gives (5), and all
others are lower orders or active simple moments. In the
polynomial case the fraction is $-A_j\,dp_j\,s^k/(s-p_j)$,
so polynomial degree decreases and the simple moment is
active. Thus even when a residue prevents reduction by an
exact primitive, no extra coupled block is necessary. First
order by the original functions, then by the simple and higher
moments as above. Every descending calculation is finite by
induction on this order. In particular high powers can increase
the number of blocks but do not increase their individual sizes.

At an endpoint $s=p_i$ the homogeneous matrix for a coefficient
of a local expansion is (5), and at infinity it is $B$. Use
$s=p_i+\epsilon$ or $s=1/\epsilon$ at fixed cutoff. The
singular logarithmic differential has no parameter part in
this coordinate. All other logarithmic differentials have
a Taylor expansion with the constant term just stated. Thus
lower exponents in the expansion and lower functions supply
the other terms. At an ordinary endpoint include its location
as an inactive site. More details on the expansions are below.

## Site construction and size bounds

Here is an explicit elimination prescription. For all rational
poles, endpoints and active sites in the integration variable
keep leading coefficients, discriminants and pairwise resultants
for the next step, separating factors and dropping numerical
constants. Carry factors independent of the current variable
forward. Merge identical sites. This follows directly from
partial fractions and (3)–(5), including the endpoint rule.
The full lists also suffice for cutting the real domain into
regular intervals. In particular $v=u$ is an endpoint for the
first step and $L=\ell$ for the third. The inequalities on
$u,\ell$ use only the exterior factors. There is no need to
cut at arbitrary additional parameter-dependent points.

In $v$ the only active finite site for each inner function is
the zero of $P=A$ or $C$. All homogeneous blocks are scalar.
They have logarithmic derivative $-\tfrac12d\log$ of one of
$$
 P(u,L),\qquad \partial_vP,\qquad P(p_i(L),L)
 \tag{6}
$$
where $p_i(L)$ is a root of one of the eight factors, omitting
identical zero evaluations. The last class has numerator of
degree at most two and denominator of degree at most one in
$L$. All $u$ sites are now inner positions $p_i(L)$ or
exterior positions $q_j(\ell)$, both fractional linear or
constant. The only new comparisons mixing $L,\ell$ are
$p_i(L)=q_j(\ell)$. Consequently each $L$ site is fractional
linear in $\ell$ or independent of it, allowing algebraic
constants over $w,g,f$. Indeed the comparisons of two
$p_i$ give quadratics in $L$ independent of $\ell$. After
the $L$ calculation all $\ell$ sites are roots of polynomials
of degree at most two over those constants. Thus (3) applies
through the fourth step of (1). Each new matrix uses only
logarithmic differentials of algebraic functions of $w,g,f$.

We count **active** sites to bound block sizes more sharply.
For an exterior row let $k$ be the number of factors depending
on $u$, and $m$ the number among them whose root varies in
$\ell$. Let $n$ count the finite $\ell$ sites of the leading
coefficients in $u$, the factors independent of $u$ and
the pairwise resultants in $u$ of those $k$ factors. In this
paragraph $k$ is independent of the moment order. The
[exact factor list](chains5.json) gives the following table.

| Row | $r$ | $k$ | $m$ | $n$ | Maximum size bound |
|---|---:|---:|---:|---:|---:|
| Complete column | 2 | 3 | 1 | 3 | 128 |
| $F$ | 1 | 1 | 0 | 1 | 12 |
| $S$ | 1 | 3 | 2 | 4 | 96 |
| Mark 3 at $G$ | 1 | 2 | 2 | 4 | 72 |
| Mark 3 at zero | 1 | 3 | 3 | 5 | 128 |
| Mark 3 at $p$ | 1 | 3 | 3 | 4 | 112 |
| Mark 4 at $G$ | 1 | 2 | 1 | 3 | 42 |
| Mark 4 at zero | 1 | 3 | 2 | 4 | 96 |
| Mark 4 at $p$ | 1 | 3 | 2 | 3 | 80 |

For example, on the complete column the three $u$ sites
come from $c,G,D$. Only the root of $D$ moves in $\ell$.
The $\ell$ factors are $h\ell-f^2,b,e$. We give the full
size calculation next. In the following bounds all row
factors are allowed, including any whose matrix may vanish.

The $u$ step has at most $k+1$ active sites, hence size
at most $r(k+1)$. An inner site $p(L)$ compared with the
$k$ exterior sites produces a family of at most $k$ points
in $L$ of which at most $m$ vary with $\ell$. The following
observations will be used for each such family.

* Write $p(L)=(a_1L+a_0)/(b_1L+b_0)$. The leading coefficient
  of a comparison with a moving $q_j$ adds at most one
  $\ell$ site besides those counted by $n$. Two members of
  the family have differences whose new zeros are already
  accounted for by $q_i-q_j$. Indeed for a fractional linear
  function $H(s)=(as+b)/(cs+d)$,
  $H(s)-H(t)=(ad-bc)(s-t)/((cs+d)(ct+d))$.
  The extra poles of such differences are the leading
  coefficients just counted.
* The denominator root of $p(L)$ meets the family only
  when $q_j$ reaches infinity, already counted by $n$.
  Each **other** constant point in $L$ adds at most $m$
  sites in $\ell$ through these comparisons. A constant
  $p$ gives just the at most $m$ extra sites directly.
* In applying (5) at any other $L$ site one extra denominator
  in $\ell$ suffices for its position. Its differences from
  constant points contribute at most one zero each, and
  from moving points at most two each. This also covers
  endpoints, including $L=\ell$.

There are three cases after the $u$ step. For each, give the
size bound after $\ell$ in two columns. The first is for
the coupled block (4) in $L$. The second covers all other
blocks there, including endpoint terms. A block of size $b$
with at most $N$ active $\ell$ sites produces blocks of
size at most $b\max(1,N)$.

| Block after $u$ | Coupled in $L$ | Other in $L$ |
|---|---:|---:|
| Coupled | $r(k+1)^2(n+m)$ | $r(k+1)(n+2m+k+2)$ |
| Single inner site | $r(k+4)(n+4m)$ | $r(n+2m+k+5)$ |
| Single exterior site or infinity | $3r(n+2k+1)$ | $r(n+2k+6)$ |

Here a single site means an uncoupled block of the original
size $r$, including (5). To verify the table proceed as follows.

1. In the coupled $u$ block with the first class in (6),
   the active $L$ points are the comparison family and at
   most the denominator root of the one inner position. Thus
   there are at most $k+1$, and at most $n+m$ active $\ell$
   sites in the coupled $L$ block. In the other $L$ blocks
   allow another $1+k+1+m$ sites for a single comparison
   position and its differences. If (6) has no $u$ dependence
   the coupled $u$ size is at most $rk$. There are then at
   most three constant points of $L$ and no family. The bounds
   $3rkn$ and $rk(n+4)$ fit the first row since $k\ge1$.
2. At a single inner position $p_i(L)$, (5) uses the comparison
   family and the denominator of $p_i$. From (6) there are
   at most three other points independent of $\ell$, since
   evaluation of $P$ at this position again gives a quadratic
   over an affine polynomial. Thus there are at most $k+4$
   active $L$ sites and $n+m+3m$ active $\ell$ sites in
   the coupled case. For the single comparison in $L$ use
   $n+m+1+k+4+m$.
3. At a single exterior position $q(\ell)$ allow $n+1+2k$
   sites in $\ell$ from its denominator and the $k$ comparisons.
   The only $L$ dependence is then either at most three fixed
   sites from (6) or a single fractional linear site from
   $P(q(\ell),L)$. In the latter case include one possible
   additional leading coefficient, which fits the bound
   $3r(n+2k+1)$ since the size before $\ell$ is only $r$.
   For an uncoupled $L$ block allow at most five extra sites,
   covering that leading coefficient, the denominator of
   the comparison position and the differences. Polynomial
   moments and infinity omit the extra comparisons in $u$.

These are bounds on logarithmic diagonal blocks only.
The off-diagonal rational coefficients use the full lists
and can require more points. The earlier block sizes are
also bounded by the displayed maxima.

## Initial values and limits

At fixed $f,g$ apply (1) with the real roots ordered on each
piece. All comparisons needed for the $w$ intervals are
algebraic, by the finite lists above. At $w$ poles, collisions,
critical values of the algebraic positions or changes of
ordering, use separate regular intervals. Concretely one can
keep the leading coefficients, discriminants and resultants
of each list before a root is selected. Include leading
coefficients and denominators introduced in selecting a
branch. Continue each choice of branch on the interval.

For a resulting diagonal matrix one-form $M$ in $w$, use
$dX=M X$ with $X(w_0)=I$ at a regular point algebraic over
$f,g$. For example take a midpoint between finite endpoints
or one unit inside an unbounded end starting at the opposite
finite endpoint. Solve the equation by the
[power series recursion](move0.md#explicit-systems-in-the-final-ratio).
For a column satisfying $dJ=MJ+T$ use
$$
          J=X\left(J(w_0)+\int_{w_0}^w X^{-1}T\right).
$$
Every homogeneous matrix is a sum of fixed rational matrices
times logarithmic differentials of algebraic functions.
On their common finite cover these have only simple poles.
The exponential of the trace integral is a product of ratios
of algebraic functions to rational powers. Therefore $X^{-1}$
uses polynomial products of entries of $X$ and algebraic
functions. Integrate the lower columns first and finally
append the $w$ measure. For $J(w_0)$ at fixed $f,g,w_0$
use the same calculation through $L$ and then integrate the
prescribed moments in $\ell$ at that setting. The same
instruction recursively initializes the shorter steps, ending
with the angular and split integrals at ordinary networks.
Each requires just successive one-variable equations and
differentials with the given initial points. This prescription
has two free variables $g,f$.

For convergence first separate monomials of the original
numerator by [dilation and interpolation](direct.md#two-separate-ratio-integrations).
The absolute integral, positive changes of variables and
Fubini justify the stated order almost everywhere. On an
artificial split use the same cutoff in the current variable
for all terms. Take constants after recombination, including
at an infinite endpoint in the reciprocal variable. All
variations of the cutoff endpoint must be retained before
extraction of a coefficient. Thus lower coefficients are
not required to be separately integrable.

For completeness, the local expansions used in (5) exist
throughout this construction. At any one stage the diagonal
matrices are logarithmic on a finite cover and strictly
lower coefficients are meromorphic. On a small disk with
coordinate $t$ a power of $t$ on each block makes the whole
system logarithmic. Indeed in an ordering by increasing depth,
choose each new power large enough compared with all its
predecessors to remove poles of order greater than one
from the lower couplings. On the diagonal this only adds
a scalar multiple of $dt/t$. Write the resulting equation as
$$
 tZ'=\left(R_0+\sum_{n\ge1} R_n t^n\right) Z .
$$
For each eigenvalue $\lambda$ of $R_0$ and basis vector $b$
of its generalized eigenspace start with
$P_0(s)=\exp((R_0-\lambda I)s)b$, polynomial in $s$.
In $t^\lambda\sum_{n\ge0}t^n P_n(\log t)$ solve
$$
 \left(\partial_s+(\lambda+n)I-R_0\right)P_n
       =\sum_{i=1}^n R_i P_{n-i}.
$$
Off resonance invert on polynomials by the finite derivative
series. At a resonance use polynomial integration on the
nilpotent part, taking zero integration constants. Only finitely
many $n$ resonate, so polynomial degrees are bounded. For
large $n$ the inverse on this bounded polynomial space is
bounded by a constant divided by $n$. A geometric bound on the
$R_i$ then gives one on the $P_n$ by induction, proving
convergence on a smaller disk. These solutions are independent
by their leading terms, grouping exponents differing by
integers and using the least occurring order in each group.
Different groups are separated by continuation around zero
since they have distinct monodromy eigenvalues.

This argument applies locally uniformly on parameter pieces
with fixed collision pattern. The residues are constant
there, since the orders of all logarithmic factors are fixed.
Thus parameter derivatives can be taken coefficientwise.
In the original block ordering a coefficient at an endpoint
depends through (3) only on earlier blocks and finitely many
smaller exponents in its own integer progression, in addition
to the homogeneous term (5). This proves the endpoint rule
also in resonant cases. A convergent combined expression has
its ordinary limit as constant term, by linear independence
of the finitely many nondecaying powers times log powers
on a ray. At the final $w$ endpoints take the combined
one-sided limits.

## A positive control through the mixed sites

Use core 2 with mark 4, in the chamber
$0<g<f<1,\ w>f$ of the
[positive diagonal test](diagonal5.md#a-positive-test-through-the-three-remaining-variables).
Write $J=w-fg$ and put
$$
 \begin{aligned}
 U&=u-g^2,& X&=\ell-f^2,& Y&=L-f^2,\\
 U_0&=(1-g)J/(1-f),& U_1&=gJ/f,\\
 X_0&=(1-f)J/(1-g),& X_1&=fJ/g .
 \end{aligned}
$$
These local symbols denote shifts only in this test. Then
$D=UX-J^2$, $C=(v-g^2)Y-J^2$ and the bars satisfy
$$
 a=J,\quad b=g(X-X_1),\quad e=(1-g)(X-X_0),\quad
 c=(1-f)(U-U_0),\quad G=f(U-U_1).
$$
Take $U>U_0,\ X>X_1$, the whole physical rectangle in
this chamber. Use the inner density
$$
 -Y\,\partial_{t_1}\partial_{t_2}\partial_{t_3}
               \mathcal U^{-5/2}.
$$
It is nonnegative by five Gaussian copies of the cycle
metric, with a polynomial numerator in the inner lengths over
$\mathcal U^{15/2}$. In the exterior specify the test density
after the change of variables to be
$$
       \frac{g^2}{fG}\sqrt{\frac c{eD}}\,
           \partial_z\frac{z}{\sqrt{L_2(z)}} .
$$
This is positive and is a rational multiple of the exterior
Jacobian times $(V/D)^{-15/2}\sqrt{T_4}$. Indeed the square
class is just that of $c/(eD L_2(z))$. This is a control
without a physical bracket factor.

Integrating $z$ and the three incident lengths gives
$$
        \frac{g^2}{f}\sqrt{\frac c{eabD}}\,
                    Y C^{-5/2}.
$$
The $v$ integral replaces $Y C^{-5/2}$ by
$2(UY-J^2)^{-3/2}/3$. Put
$$
 p=U_0/U,\quad q=X_1/X,\quad R=X_1/Y,\qquad
 t=U_1/U_0=X_0/X_1 .
$$
Now $0<p,q<1$, $0<R<q$, $0<t<1$. Up to the common factor
$$
          \frac{2g^2}{3f}\frac{(1-f)\sqrt g}{(1-g)fJ^2}
$$
the next three integrations in $u,L,\ell$ are
$$
 \int_0^1\frac{dq}{\sqrt{q(1-q)(1-tq)}}
 \int_0^q\frac{dR}{\sqrt R}
 \int_0^1
  \frac{\sqrt{1-p}\,dp}
       {\sqrt p\,\sqrt{1-tpq}\,(1-tpR)^{3/2}} .
 \tag{7}
$$
In particular there are four distinct finite branch points
in $p$ before the next integration. A primitive in $R$ of
the inner period divided by $\sqrt R$ is obtained by replacing
$(1-tpR)^{-3/2}$ by $2\sqrt{R/(1-tpR)}$ in the $p$ integral,
by differentiation at fixed $q,t$. The lower value is zero.
The upper one uses
$$
 \int_0^1\sqrt{\frac{1-p}p}\frac{dp}{1-zp}
       =\frac{\pi}{1+\sqrt{1-z}},
$$
by $p=s^2/(1+s^2)$ and two simple quadratic fractions.
Consequently (7) equals
$$
 2\pi\int_0^1\frac{dq}{\sqrt{(1-q)(1-tq)}(1+\sqrt{1-tq})}
 =-\frac{2\pi}{t}\log(1-t).
$$
For the second equality use $q=1-s^2$, $b_0=\sqrt{1-t}$,
$\sqrt t\,s=b_0\sinh y$. The resulting integral is
$4\pi/\sqrt t$ times the integral of $dy/(1+b_0\cosh y)$
from zero to $\operatorname{artanh}\sqrt t$. Substitution
$\tanh(y/2)$ gives the upper inverse hyperbolic tangent
at $(1-b_0)/(1+b_0)$, equal to $-\tfrac12\log b_0$.

Finally $\int_f^\infty dw/J^2=1/(f(1-g))$.
Use $f=g/(g+(1-g)t)$ with $g$ fixed. The last density is
$-4\pi\sqrt g\,\log(1-t)/3$ on the unit square, with value
$$
                         \boxed{\frac{8\pi}{9}} .
$$

The [replay](chains5.py) verifies both site lists, the two
factorizations and square classes, all size bounds, transfer
identities and the control. Compare the [receipt](chains5.json).

~~~sh
python3 -B chains5.py | cmp - chains5.json
~~~
