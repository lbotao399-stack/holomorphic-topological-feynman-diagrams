# A joint shift theorem without a sign hypothesis

Use a marking from the [one-line jet calculation](../../explore/line-defects/4d-cs-crossing/chambers/arbitrary-poles/jets.md).
The fixed-power [shift theorem](../../explore/line-defects/4d-cs-crossing/chambers/arbitrary-poles/shift.md)
uses a sign at the leading coefficient. Here the test power can
also vary, independently of every derivative order. We only need
one nonzero moment of the original sequence, anywhere on the
unrestricted grid.

Use the normalization of (1) in the shift theorem. Thus for
$\ell$ spokes, derivative orders $j_i\ge0$ of sum $J$ and test power
$p>0$, the normalized moment $M_j(p)$ is the coefficient of
$z^{p-1}$ in
$$
             \int Q(z,1)\prod_{i=1}^{\ell}(u_i+zv_i)^{j_i}\,d\mu .
$$
Terms with $p>3+J$ are zero. Here $u,v$ are the two vectors of
positive ground currents, both with sum one, and each coefficient
of $Q$ is absolutely integrable against $d\mu$. The assertion
concerns these moments after integration.

Take arbitrary positive strides $m_0,m_1,\ldots,m_\ell$ and offsets
$p_0\ge1$, $b_i\ge0$. On the grid
$$
           p=p_0+m_0 k_0,\qquad j_i=b_i+m_i k_i
           \quad(k_0,k_i\ge0)
$$
let $P$ increase $k_0$ by one and $T_i$ increase $k_i$ by one.
If the full sequence anywhere is nonzero, the ideal of all
constant-coefficient recurrences on this grid, over either the
rationals or the complex numbers, has the **single generator**
$$
 \mathcal R(P,T)=
 \prod_{\omega_i^{m_i}=1}
 \left[1-P\left(\sum_i\omega_i T_i^{1/m_i}-1\right)^{m_0}\right].
 \tag{1}
$$
The product uses all tuples of roots of unity. Otherwise all
grids vanish. In particular every nonzero unrestricted sequence
remains nonzero on **every** such subgrid, even after arbitrarily
large starting offsets. The conclusion holds on every marking with
a signed first nonzero coefficient from either end. Taking the
first admissible moment at that end with $J=0$ proves nonvanishing.

## Proof

Put $x_i=u_i+zv_i$. On extracting Laurent coefficients, the
shifts act by $P=z^{-m_0}$ and $T_i=x_i^{m_i}$. Equation (1)
is a polynomial by invariance under each change of root, with
rational coefficients by Galois invariance. Its trivial tuple
factor vanishes because $\sum_i x_i=1+z$. This proves sufficiency.

For necessity let $F$ be a recurrence. Use the ordinary polynomial
$$
 R(T)=\prod_{\omega_i^{m_i}=1}\left(1-\sum_i\omega_i T_i^{1/m_i}\right).
$$
At the substituted arguments its order at zero is at least one.
Choose an integer $b$ with $b-m_0\deg_P F\ge p_0-1$. Then for
**every** polynomial $A(T)$ the Laurent polynomial
$$
 L_A(z)=\int Q(z,1)\prod_i x_i^{b_i}\,
         R(T)^b A(T) F(z^{-m_0},T)\,d\mu ,
         \qquad T_i=x_i^{m_i}
$$
has no terms below order $p_0-1$. All its coefficients of
degree $p_0-1$ modulo $m_0$ vanish by the recurrence, since
$R^bA$ is a polynomial in the allowed forward shifts. Consequently
$$
            \sum_{\xi^{m_0}=1}\xi^{1-p_0} L_A(\xi z)=0.
$$

Fix a positive real $s$. In this last identity at $z=s$, replace
$A$ by its product with
$$
    \prod_{\substack{\xi^{m_0}=1\\\xi\ne1}}
    \prod_{\omega_i^{m_i}=1}
            \left(1+\xi s-\sum_i\omega_i T_i^{1/m_i}\right).
$$
This is a polynomial in the $T_i$ with coefficients depending
only on the chosen $s$. It kills every term except $\xi=1$.
On the real simplex $\sum_i x_i=1+s$ this polynomial and
$R(x_i^{m_i})$ are nonzero almost everywhere. Indeed the only
linear forms in these products constant there have all $\omega_i$
equal. Their sum then has modulus $1+s$, strictly greater than
$1$ or $|1+\xi s|$ for $\xi\ne1$.

The finite signed measure $Q(s,1)d\mu$ pushes forward under
$x=u+sv$ to an **absolutely continuous** measure on that
simplex. To see this, fix the original internal resistances and
normalize the injections to $1/(1+s),s/(1+s)$. Prescribe the
discharge vector $x/(1+s)$ and solve the connected internal
network with these withdrawals. All potentials are determined
up to a common additive constant. Divide each incident potential
by its prescribed discharge to recover each spoke resistance,
using the open range of the constant where these are positive.
Conversely the ordinary Dirichlet solution recovers the
discharges and that constant smoothly from positive spoke
resistances. This is a change of variables between open sets.
One internal resistance fixes the projective scale. Integrating
out the other parameters preserves absolute continuity.

Moreover the pushed measure is nonzero for all but finitely
many positive $s$. One unrestricted nonzero moment means that
the integral of some monomial in $x$ against it is a nonzero
polynomial in $s$. The filtered identity says the measure
multiplied by the displayed factors, the offset monomial and
$F(s^{-m_0},x_i^{m_i})$ vanishes against every polynomial in
$x_i^{m_i}$. These polynomials separate points on the compact
closed simplex and are dense in its continuous functions. Thus
the multiplied measure vanishes. A nonzero absolutely continuous
measure cannot be supported on the zero set of a nonzero
polynomial. We conclude
$$
     F(s^{-m_0},x_i^{m_i})=0\quad\text{on }\sum x_i=1+s
$$
for all but finitely many positive $s$. This is a rational
identity, by substituting for the last variable and comparing
coefficients.

In the polynomial ring in $P,x_1,\ldots,x_\ell$, the primitive
linear factor $1-P(\sum x_i-1)^{m_0}$ therefore divides
$F(P,x_i^{m_i})$. Independent rotations of the $x_i$ give
all the factors in (1), each irreducible and distinct. Equality
of two powers would force equality of their bases up to a root
of unity, fixed to one by the constant term. Their product
divides the substituted polynomial. The quotient is invariant,
so descends to a polynomial in $P,T$ as claimed.

## Rank and checks

Write $L=\prod_{i=1}^{\ell}m_i$. The total degree of (1) is
$D=L+m_0 L/\min_{i\ge1}m_i$, by taking the highest pure power
on any spoke of least stride. Thus the span of all shifted
sequences of total shift degree at most $d$ has dimension
$$
   \binom{d+\ell+1}{\ell+1}-
   \binom{d-D+\ell+1}{\ell+1}
$$
in the nonzero case, with the second term zero for $d<D$.
This follows by counting multiples of the generator, and uses
all nonnegative rows of the sequence.

I also checked the fixed-test argument. The signed leading
measure is enough there. If a putative annihilator has fewer
than $p-e$ factors of $R$, add shifts to bring that order to
$p-e-1$. The leading term then tests its remaining factor
against the signed measure. Multiplying by the conjugate of
that remaining factor gives strict sign. Its degree together
with the added shifts gives the rectangular cutoff in (3).
In (4), the upper bound uses the mode of the binomial law.
For the lower bound the common-potential translation above
sends the two discharge vectors to the same prescribed vector
in the limit. Compactness then makes the open lower bounds
uniform, including sequences tending to the boundary.

The [script](2026-12-13-wilson-shift.py) substitutes
$s=r/(1+r),\,t=w/(1+w)$ in each split coefficient and clears
the two denominators to its bidegree. Ordinary monomial sign
tests give exactly the recorded codes on all 102 markings,
both before and after division by the transverse factors.
There are 45 signed initial terms in either orientation and
19 uniformly signed markings. For an independent finite test
of (1) take the simplex model $u=v$ with ordinary coordinate
volume and $Q=1$. The entries are
$\binom J{p-1}\prod_i j_i!/(J+\ell-1)!$.
The [receipt](2026-12-13-wilson-shift.json) gives the two kinds
of stride, generator degree, row cutoff, column and row counts
and rank modulo $1000000007$ at $d=D$. Here $p_0=2$ and each
$b_i=1$. All four ranks are exactly one below the column
counts. The theorem gives the upper bound and these modular
tests give matching rational lower bounds.

~~~sh
cd notes/reviews
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-wilson-shift.py | cmp - 2026-12-13-wilson-shift.json
~~~
