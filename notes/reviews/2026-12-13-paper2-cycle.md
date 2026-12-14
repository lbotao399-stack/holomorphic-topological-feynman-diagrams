# Paper II, the abelian operator at all even orders

**Internal mathematical review.** I checked the
[main statement](../../papers/II_supercharges/sec3_cycle.tex)
and the [full cycle proof](../../papers/II_supercharges/supp_cycle.tex)
against the [ordered heat convention](../../papers/II_supercharges/sec3_signs.tex),
the [fan dividers](../../papers/II_supercharges/supp_ward.tex)
and the independent [ordered current replay](2026-12-13-mixing.md).
The cycle theorem passes, including the normalization of every finite
jet. The scope is the direct graph operator at zero bare level and
zero superpotential. The separate comparison concerns neutral graded
dimensions with two nonzero real charges of unequal magnitudes.

## Edge variables, sources and signs

There are at most two matter half-edges on each of $n+1$ cubic
vertices. Simplicity at the root leaves either $n$ or $n+1$ matter
edges. A cycle with all spokes would have $2k$ edges on its $k$
vertices and the root, exceeding $2k-1$. Thus the only shapes are
the full fan and the cycle with one missing spoke. The fan consumes
$n+1$ root letters. Its two divider exponents for $i<n$ are
$(n-1-i)/2$ on $u_i$ and $1/2,i/2-1$ on $v_i,1-v_i$.
The last triangle has powers $-1/2,n/2-1,0$. These reproduce all
the displayed beta parameters. Eliminating the prefix gives the
current returning through its shunt as
$(1-v_i)(\alpha\prod_{j\le i}u_j-x_{i+1})$, yielding the stated
recurrence for $x_i$. The terminal resistance sum is one, giving
the minus sign on $v_n\beta$.

For the cycle fix $T_n=1$. The determinant on log variables
$(A_i,T_{i-1})$ has rows $(1,-1),(1,0)$ modulo later columns.
Each such block has positive determinant. The outer pair has
ordered coordinates $A_1,A_{n+1}$, and moving $A_1$ past
$2(n-1)$ forms preserves the sign. The omitted last resistance
has positive radial-first sign. In the unconditioned Gaussian
variables the coefficient of $Z_0$ in $D_0$ is $\Phi_n-\Phi_1$.
Eliminating the conditional mean cancels it. For $i\ge2$ and
$j\ge i$, the tridiagonal jump gives
$$
 2\mathbb E[D_iX_j]=\Phi_0 H_{1j} A_i/A_1,\qquad
 2\mathbb E[D_iX_1]=-\Phi_0 H_{1n}A_i/A_{n+1}.
$$
These imply both off-diagonal pairings of the supplement, using
the source equation in the pairing with $D_0$. A perfect pairing
has one $D_0$ factor and $h-1$ interior pairs. Its signed product,
before the wedge grouping sign, is
$$
 (-1)^h
 \frac{\lambda\Phi_0^{n-1}H_{1n}^h\prod_{i=2}^n A_i}
      {2^h(A_1 A_{n+1})^{h-1}} .
$$
Since $\binom n2$ has parity $h$, the sign cancels. Dividing by
all the resistances, inserting the endpoint cofactor and
multiplying by the determinant weight and the number of pairings
gives the positive scalar of the supplement at unit source.

For the forward matter direction, the $n-1$ internal pairs in the
odd list contribute $n-1$ inversions. The $2n-1$ entries before
the final triple each exceed both $0$ and $1$. The triple has one
inversion, giving $5n-2$. The reverse list has $2n$ inversions.
Both signs are positive, cancelling the reflection divisor. All
$n!$ labelled assignments remain even if some derivative orders
coincide. The sign after restoring the heat factor and the loop
parameter is positive since each contributes $(-1)^h$.

## Newton kernel and transport

The cycle density in conductance variables, after removing
$q^{-p}$, has degree $p-(2n+1)$, where $p=n+1/2$. Thus introducing
the full scale gives exactly $\Gamma(p)$, or $\Gamma(p+D)$ after
marking. The derivative in $s$ of the critical energy at zero
is twice the first edge flux at voltage one. Its second derivative
vanishes because the whole variation points along the same null
vector. Null insertions have no pair covariance. The powers at each
inverted interior position give
$-2d+2(d-2)+3=-1$ from the Jacobian, links and spoke. The endpoint
weight is $r^{d-2}$, since the original squared length there is
$r^{-2}$.

The $k$th angular term in the heat kernel has moment
$(\nu)_k/(2\nu)_k$. This cancels the rising factorial in the
hypergeometric series and the corresponding radial gamma ratio.
It gives precisely the Poisson mass and the stated squared distance.
Integration in reciprocal time gives the binomial series of the
Newton link with constant $1/((d-2)S)$. The identity $[A,B]=0$
follows by expanding the two commutators separately using
$[R\Delta,E]=R\Delta$ and $[R\Delta,D_v]=-(X/R)\Delta$.
Together with $[X,V]=0$ the first two commutators successively
give $[X,B]=[V,B]=0$ by Jacobi. The transport therefore terminates
at the quadratic term with coefficient $-s^2$.

For fixed positive times the integration by parts has a vanishing
inner boundary since the kernel and radial derivatives of the
transported terms stay bounded and the area tends to zero.
The square-root Dirichlet form controls the outer boundary.
The first endpoint is continued with positive squared norm at
fixed times. For unbounded times it matters that angular averaging
is performed first. Every completed pairing of $v,e,f$ (or
$v,e,y$) is nonnegative. This licenses the coefficientwise
Tonelli step and the comparison of the Newton and heat expansions.
The argument never requires absolute convergence of the unaveraged
complex Newton expansion at all real angles.

At the transported endpoint $X=r^2$ and the flow of $V/u$ replaces
the argument of the hypergeometric series by $(u(1+r)+zr)^2/4$.
After the time integrals the angular tilt gives
$\mathbb E(1-Z)^{-1}=n/(n-1)$. In particular at $r=1$ one
gets $n/(2(n-1))$. For an independent normalization check,
multiply the unmarked integral in the supplement by its prefactor.
Using $(d-2)\Gamma(h+1/2)=2\Gamma(d/2)$ gives
$$
 \frac{K}{\pi^h}
 =\frac{(n-1)!!\,2^{n-h}(n+1)\Gamma(h+1/2)}
        {\Gamma(n+1/2)n!(n+1)!}\frac{n}{2(n-1)}
 =\frac{2^{n-1}n}{(n-1)(2n)!}\binom n h.
$$
In the last equality $(n-1)!!=n!/(2^h h!)$. The $1/n!$
here comes from the ordered heat simplex. It is distinct from
the subsequent counting of assignments at the operator.

Both simplex laws satisfy the calculated moments. The
[separate binomial proof and positive recursion](2026-12-13-mixing.md)
check the first-edge law before symmetrization, and the
permutation average on all 696 ordered inputs of the replay.
In the four-jet example the coefficient is
$24(1+2^5)(725/3325608)/630=145/529074$ exactly.

## Additional control in the original variables

The following exact check uses the grounded covariance before any
conditioning. It verifies 2,856 distinct off-diagonal pairings
on sixteen nonuniform resistance lists through order 32.

~~~python
from math import comb
from sympy import Rational as Q, zeros

pairs = 0
for n in range(2, 34, 2):
    A = [0]+[Q((j*j+2*j+7)%47+3, j%5+2) for j in range(1,n+2)]
    T = [0]+[Q((j*j+2)%19+1, j%7+1) for j in range(1,n+1)]
    L = zeros(n+1)
    for j in range(1,n+1):
        L[j,j] += 1/T[j]
    for j in range(1,n+2):
        a,b = j-1, j%(n+1)
        L[a,a] += 1/A[j]
        L[b,b] += 1/A[j]
        L[a,b] -= 1/A[j]
        L[b,a] -= 1/A[j]
    G,H = L.inv(), L[1:,1:].inv()
    phi = G[:,0]
    D = zeros(n,n+1)
    D[0,0],D[0,1],D[0,n] = phi[n]-phi[1], phi[0]-phi[n], phi[1]-phi[0]
    for i in range(2,n+1):
        D[i-1,i],D[i-1,i-1] = phi[i-1], -phi[i]
    W = D*G*D.T/2
    for j in range(2,n+1):
        assert W[0,j-1] == -phi[0]*H[0,n-1]*A[j]/2
        for i in range(2,j):
            assert W[i-1,j-1] == -phi[0]**2*H[0,n-1]*A[i]*A[j]/(2*A[1]*A[n+1])
    pairs += comb(n,2)
assert pairs == 2856
~~~

## Manuscript scope

The preceding revision supplied the even multipliers and a family
of fourth images. The new sections add the direct finite-jet
evaluation at every order and the comparison in every spin
through degree two, plus the higher-degree checks at spins nine
and ten. The comparison is a separate proof obligation. I reviewed
the cycle theorem here and contributed to the neutral proof.
An independent check of the latter and successful final builds
support the same internal manuscript milestone as the other two
writing rows. I recommend at most $1/8$ additional D3 credit for
the whole integration, leaving $1/4$ open. No extra B3 credit
follows. General neutral dimensions in higher degrees, author
decisions, outside review and hosted Reader publication remain open.
