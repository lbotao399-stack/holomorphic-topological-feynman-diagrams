# Complete marked periods by Gaussian lower bounds

For the [five signs on the triangular core](triangle_sign.md)
and [two signs on the cube](cube_sign.md), retain every monomial
in the signed polynomial for each placement. A full-covariance
Gaussian test in logarithmic lengths gives substantially stronger
rigorous lower bounds on all seven magnitudes. The test integrates
the **entire eleven-dimensional projective domain**. All rounding
in the certificate is one-sided and uses integers.

In the conventions of those two calculations, including the signed
rational graph factors and leaving out $1/(6\pi^3)$, one obtains
$$
 \begin{aligned}
 -(J_{204}+J_{286}+J_{292})/\pi
      &>251741243053357622337153588897/10^{35},\\
 (J_{232}+J_{295})/\pi
      &>11656255981693370487923126181/10^{35},\\
 -(J_{97}+J_{106})/\pi
      &>51558807459284120147993317031/10^{35}.
 \end{aligned}
$$
The replay used all 8,827,327 monomials with zero failed tests.
The first two inequalities bound opposite signs separately.
To combine them one also needs an upper bound for one sign.

## Trial measures

Use the [logarithmic monomial convention](cube_sector.md#sector-gaps)
on either graph. Set $q=15/2$, $a_i=2\alpha_i$ and $b_i=a_i/15$,
so $\sum_i b_i=5$. In this note $C$ denotes both a five-edge cotree
and its indicator vector. For twelve arbitrary positive trial lengths
$t_i$, use actual lengths $t_i\exp x_i$ with $x_{11}=0$.
This fixes a regular section at length $t_{11}$ on the last edge
in the **original** order. Changing from any other length section
to this one has unit absolute Jacobian in logarithmic coordinates.
For $u_C=C-b$ omit its last entry in scalar products with vectors
of length eleven. The monomial integral is
$$
 F=\prod_i t_i^{\alpha_i}\int_{\mathbb R^{11}}
       Z(x)^{-q}\,dx,\qquad
 Z(x)=\sum_C t^C e^{u_C\cdot x},
 \quad t^C=\prod_{i\in C}t_i .
$$

Take any lower triangular real matrix $B$ of size eleven with
positive diagonal, and any real vector $d$ of length eleven.
The bound used below is
$$
 \boxed{\displaystyle
 F\ \ge\
 (2\pi e/q)^{11/2} \det B\prod_i t_i^{\alpha_i}
 \left[\sum_C t^C \exp\!\left(
       \frac{\|B^tu_C\|^2-d\cdot u_C}{15}\right)\right]^{-q}.}
                                                               \tag{1}
$$
Here $e$ is the base of the natural logarithm. To prove (1),
take a Gaussian density $g$ with mean $-d/15$ and covariance
$BB^t/q$. Applying concavity of the logarithm twice yields
$$
 \log\int Z^{-q}
  =\log\mathbb E_g[Z^{-q}/g]
  \ \ge\ -\mathbb E_g\log g-q\mathbb E_g\log Z
  \ \ge\ -\mathbb E_g\log g-q\log\mathbb E_g Z .
$$
The first term equals $\tfrac{11}2\log(2\pi e/q)+\log\det B$
by direct Gaussian integration. The last expectation is the
bracket in (1) by completing the square. The strictness of the
second inequality follows since $Z$ is nonconstant on every
open set. All logarithmic expectations are finite by Gaussian
decay and the linear growth bound on $|\log Z|$. The proof
also works as a lower bound if the first integral is infinite.

### Choosing accurate tests

For clarity we give the origin of the mean shift $d$, which
substantially changes the bound even at fixed $B$. The following
choices only propose tests. Equation (1) holds without requiring
any stationarity condition, convergence rate or exact matrix
inverse in this step.

For cotree probabilities proportional to $t^C$, the gradient and
Hessian of $\log U$ in logarithmic lengths are the mean and the
covariance of $C$. In the first eleven coordinates adjust $\log t$
by Newton iteration so the mean approaches $b$. The script starts
at $t_i=b_i/(1-b_i)$ and caps each change in logarithm at one in
absolute value. If $K$ is the Gram matrix of the
[normalized cycle columns](cube_sector.md#entropy-gain), the mean
is $K_{ii}$ and the covariance is
$\mathbf1_{i=j}K_{ii}-K_{ij}^2$, by differentiating the Gram
determinant twice. Let $R$ be the inverse of the covariance on the
first eleven indices. Choose $B$ by a triangular factorization
$R=BB^t$. For $v_C=u_C^t R u_C$ and exact centering,
$\mathbb E v_C=11$. Then
$$
          d=R\,\mathbb E[u_C v_C]
$$
minimizes $\mathbb E[(v_C-d\cdot u_C)^2]$ by completing the
quadratic in $d$. The shift suppresses the second-order term in
the average exponential of (1) without changing its linear term.
The script uses $R(\mathbb E[C v_C]-11 b)$ even if the iteration
ends slightly off center.

## Integer certificate

The [implementation](gaussian.cpp) uses floating point only to
propose the three inputs of (1). It rescales $t$ by a common
factor, immaterial by homogeneity. It then checks each proposed
input against
$$
 1\le t_i\le8192,\quad B=B_0/S,\quad d=d_0/S,\qquad S=4096,
 \quad |(B_0)_{ij}|\le64S,\quad |(d_0)_i|\le128S,
$$
with integral $t,B_0,d_0$, and checks triangularity and positive
diagonal. All calculations from these integers to the certified
bound are exact or rounded in a proved direction. A failed trial
would be counted and contribute zero.

Write $r_C=15C-a$ on the first eleven coordinates. The exponent
in (1) is computed from the integer numerator
$$
 z_C=\|B_0^t r_C\|^2-15S\,d_0\cdot r_C,\qquad
 \text{denominator }3375 S^2 .
$$
The code precomputes its constant, linear and pair coefficients
on indicator vectors, using $C_i^2=C_i$. In particular with
$A=B_0B_0^t$ the three parts are
$$
 \begin{aligned}
    &a^t A a+15S d_0\cdot a,\\
    &225A_{ii}-30(Aa)_i-225S(d_0)_i,\\
    &450A_{ij}\qquad (i<j),
 \end{aligned}
$$
and any coefficient involving index 11 is zero. Each entry of
$A$ is bounded by $11(64S)^2<2^{40}$. Summing absolute values
in the displayed expansion with at most five linear and ten
pair terms gives an upper bound below $2^{57}$, including
intermediate partial sums.

Round the exponent upward to $k/1024$, using $k=-2048$ if
the ceiling is lower and omitting the trial if $k>20480$.
For $m=1024$ generate integer upper values $E_k$ of
$2^{24}\exp(k/m)$ by starting at $E_0=2^{24}$, using
$$
 E_{k+1}=\left\lceil E_k\frac{2m+1}{2m-1}\right\rceil\ (k\ge0),
 \qquad
 E_{k-1}=\left\lceil E_k\frac m{m+1}\right\rceil\ (k\le0).
$$
For the first use
$\log((2m+1)/(2m-1))>1/m$ by the positive odd-power series,
and for the second use $\exp(1/m)>1+1/m$. The table is checked
to stay below $2^{53}$. The sum $Y=\sum_C t^C E_{k(C)}$ is
therefore below $384\cdot 2^{65+53}<2^{127}$.

For absolute integer monomial coefficient $c$, put $D=1596672000$.
The squared lower value in units $10^{-35}$ after applying $c/D$
is bounded below by
$$
 \frac{10^{70} c^2}{D^2}
 \left(\frac{4\pi e}{15}\right)^{11}
 \frac{2^{24\cdot15}\prod_i t_i^{a_i}
                  \prod_{j=0}^{10}(B_0)_{jj}^2}
      {S^{22}Y^{15}} .
$$
Use the first twenty terms in the positive series for $e$.
For $\pi$ use $16\arctan(1/5)-4\arctan(1/239)$, taking
sixteen and five terms respectively of the alternating series
to get a lower bound. The identity follows by the tangent
addition formulas with both angles in the first quadrant.
Integer division followed by integer square root rounds the
magnitude down. Summing these floors gives the integer
lower bounds in the [receipt](gaussian.json). Thus numerical
choices of test points affect tightness alone.

## Replay

Use the cached polynomial streams of the [triangle](triangle_sign.md#replay)
and the [cube](cube_sign.md#replay) in the same order as there.
[The driver](gaussian.py) checks every input hash against the
corresponding signed polynomial receipt. Run with Python, NetworkX,
and a C++17 compiler with OpenMP, 128-bit integers and the GNU
multiple precision C++ library.

~~~sh
OMP_NUM_THREADS=2 python3 -B gaussian.py /tmp/triangle /tmp/cube | cmp - gaussian.json
~~~

The trial search uses binary64 with fused multiply-add contraction
disabled. On a platform choosing different rounded trial inputs the
integer certificate still applies to those inputs, so the resulting
bounds should be compared directly.
