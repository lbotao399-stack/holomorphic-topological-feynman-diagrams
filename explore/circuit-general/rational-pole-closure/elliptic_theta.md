# All displacements on the mixed two-loop theta

The three paths have $n_A,n_B,n_C$ edges in the
[original order](../../../code/htk/CONVENTIONS.md#3-relation-to-the-source-notes),
with $\sum_P n_P=2H+3$, $1\le n_P\le H+1$ in $H$ complex dimensions and
one real direction. We evaluate the reduced kernel $\mathcal K(s)$
with **arbitrary simultaneous** displacements $sZ_e$ on the original
edges. The [direct-edge rule](displacement.md#3-a-closed-nonzero-displacement-on-every-two-loop-split-with-a-direct-edge)
has simpler functions in its restricted directions.

**Theorem.** Put $M=n_A n_B n_C$. Multiply Taylor coefficient $m$ by
$(2H+1)_m=(2H+m)!/(2H)!$, starting at $m=0$, and call the resulting
germ $J(s)$. It is a finite combination of elliptic integrals on at most
$M$ cubics, taking joint limits at degeneracies. It satisfies a nonzero
linear differential equation over the rational function field in $s$
and the input data, of order at most
$$
                1+(H+2)M.                 \tag{1}
$$
The bound holds also for every fixed specialization. Only rational
moments times $\pi$ are needed to initialize it at zero for rational
data. This gives a polynomial bound in $H$ on the number of required
orders, including for the full labelled source polynomial. By comparison,
the cotree volume for the lengths $H+1,H+1,1$ alone is
$\binom{2H+2}{H+1}-1$. We do not assert minimality in (1).

## Current and simplex factors

Let $S_{Pi}$ be the source sum at the first $i$ internal vertices of
path $P$ for $0\le i<n_P$. Write $\Lambda$ for the source at the
common input. The output balances all sources. Use the resistance
fractions $x_{Pi}$ on each path and the conductance fractions $w_P$
of the three paths. Write $\bar S_P=\sum_i x_{Pi}S_{Pi}$. The edge
current is
$$
        Y_{Pi}=S_{Pi}-\bar S_P+w_P\left(\Lambda+\sum_Q\bar S_Q\right).
                                                                    \tag{2}
$$
The jumps, sum of the input currents and equality of path voltages
verify Kirchhoff's equations. Thus $L=\sum_{Pi}Z_{Pi}\cdot Y_{Pi}$
is affine in the joint $x$ variables for fixed $w$ and affine in $w$
for fixed $x$. The displacement contributes $\exp(-sL)$.

Set $m_P=H+1-n_P$, so $\sum m_P=H$. Write $D_\theta$ for the
[chain determinant](../../../code/htk/brute.py), with block rows
$(\Lambda_A,\Lambda_B,0)$ and $(0,\Lambda_B,\Lambda_C)$ where
$\Lambda_P$ contains the internal sources of path $P$ as columns.
In the [two-loop density](../../../notes/reviews/2026-12-14-elliptic-theta.md)
the signed prefactor is
$$
             c=(-1)^{\lceil H/2\rceil+(H+1)(n_B+1)}D_\theta/2.
$$
The remaining measure is ordinary coordinate simplex measure in
each $x_P$ and $\prod_P w_P^{m_P-1/2}\,dw_A\,dw_B$ in the positive
unit triangle. This proof never divides by $D_\theta$. For $H=0$
there is just the constant $\pi$, so take $H\ge1$ below.

At each vertex $v=(i_A,i_B,i_C)$ of the product of the three $x$
simplices, evaluate $1+sL$ at each vertex of the $w$ triangle as
well. Denote the three numbers by $a_{vP}=1+s d_{vP}$ in path order,
and put $\lambda_v=\sum_P w_P a_{vP}$. Use a general affine function in $x$ for each of the three
conductance vertices, perturbing the constant and individual path
increments independently. Thus the vertex data are additive in
the three grid coordinates. The physical data (2) satisfy this
condition.

Use the increasing paths $\gamma$ in the grid of vertices from
$(0,0,0)$ to $(n_A-1,n_B-1,n_C-1)$, increasing one coordinate by
one at each step. Each path has $2H+1$ vertices. Its simplex has
volume $1/(2H)!$. Indeed the downstream tail fractions on each path
are ordered between zero and one, and merging the three ordered
lists gives these simplices with unit absolute Jacobian. The
binomial series replaces the exponential by $(1+sL)^{-2H-1}$
in $J$. Integration on one simplex gives the inverse product of
the vertex values divided by $(2H)!$. To see this integrate
$\exp(-\sum_{v\in\gamma}\lambda_v u_v)$ over independent positive
$u_v$, then separate their sum. Consequently
$$
 J(s)=\frac{c}{(2H)!}\int\prod_P w_P^{m_P-1/2}
             \sum_\gamma\prod_{v\in\gamma}\lambda_v^{-1}\,dw_A\,dw_B .
                                                                    \tag{3}
$$
For exact Taylor data use the coefficient of $z^m$ in
$\prod_{v\in\gamma}(1-z\sum_P w_P d_{vP})^{-1}$, with sign $(-1)^m$.
Each monomial $\prod_P w_P^{j_P}$ has integral
$\prod_P\Gamma(m_P+1/2+j_P)/\Gamma(H+3/2+m)$ in this weight.
These are finite operations for each coefficient. Path products
or sums through a designated vertex can be evaluated by forward
and backward addition over nearest neighbours in the grid.

## One cubic for each grid vertex

Write $t=w_A$, $y=w_B$, $b=1-t$, and
$$
 A_v=t a_{vA}+b a_{vC},\qquad B_v=a_{vB}-a_{vC},\qquad
 y_v=-A_v/B_v,\qquad F_v=t A_v(A_v+bB_v).
$$
First use real generic $d_{vP}$ with distinct positive differences
$d_{vB}-d_{vC}$ and sufficiently small positive $s$. The roots
$y_v$ are distinct and negative uniformly on $0\le t\le1$.
In the partial fraction decomposition in $y$ of
$y^{m_B}(b-y)^{m_C}\sum_\gamma\prod_{u\in\gamma}\lambda_u^{-1}$
there is no polynomial part since $m_B+m_C\le H<2H+1$.
The coefficient of $1/\lambda_v$, including the remaining
polynomial factor $t^{m_A}$, is
$$
 R_v(t)=t^{m_A} y_v^{m_B}(b-y_v)^{m_C}
             \sum_{\gamma\ni v}\prod_{u\in\gamma\setminus\{v\}}
                    (A_u+B_u y_v)^{-1}.
$$
The elementary arcsine average of $1/(A_v+B_v y)$ from zero to
$b$ is $1/\sqrt{A_v(A_v+bB_v)}$, by setting $y=b z^2/(1+z^2)$.
This evaluates (3) as
$$
            J(s)=\frac{\pi c}{(2H)!}
                    \sum_v\int_0^1\frac{R_v(t)\,dt}{\sqrt{F_v(t)}}.   \tag{4}
$$
Use the positive square roots here. Each $F_v$ is generically a
square-free cubic. Only pairs differing along **one axis** contribute poles.
Indeed take $\tau>0$ and integrate $\exp(-\tau(1+sL))$ in the
three fraction simplices with $w$ fixed. For a single simplex
with $n$ nodes $l_i$ the integral of
$\exp(-\tau\sum x_i l_i)$ is
$$
     \tau^{1-n}\sum_i e^{-\tau l_i}
                       \prod_{j\ne i}(l_j-l_i)^{-1}.
$$
Multiplying by $\tau^{n-1}$ and taking a Laplace transform gives
$\prod_i(z+l_i)^{-1}$ by the change to independent positive variables.
Ordinary partial fractions prove the formula. Additivity allows
multiplication of the three rules. Multiply by $\tau^{2H}$ and
integrate from zero to infinity. This gives the alternative identity
$$
   \sum_\gamma\prod_{v\in\gamma}\lambda_v^{-1}=
   \sum_v\frac1{\lambda_v}
       \prod_{u\sim v}\frac1{\lambda_u-\lambda_v},
$$
where $u\sim v$ means they differ in precisely one coordinate, by
any distance. Work first off all coincidences, then use the rational
identity. At $y=y_v$ this gives
$$
 R_v=t^{m_A}y_v^{m_B}(b-y_v)^{m_C}
           \prod_{u\sim v}(A_u+B_u y_v)^{-1}.
$$
There are $2H$ neighbours and hence the degree at infinity is at
most $-H$. The only possible poles are simple, at the zeros $r_{vu}$
of the affine polynomials $B_v A_u-B_u A_v$ for these pairs.
The roots for fixed $v$ are generically distinct and avoid branch
points and endpoints. Indeed the values of an affine function on
a vertex and its $2H$ neighbours are independent, since the
differences are bases separately along the three simplices.
The differences $B_v/s$ can be made distinct and positive on the
whole grid by taking a positive constant and distinct digit weights.

There is a saving of one integral for each such pair. At
$t=r_{vu}$ both roots in $y$ coincide. On the common paths all
other factors agree there, and the two remaining denominators
are $(B_vA_u-B_uA_v)/B_v$ and its negative with $B_u$ in place
of $B_v$. Hence the residues of $R_v/B_v$ and $R_u/B_u$ are
opposite. Formula (4) uses only the paired integrals
$$
          \int_0^1\left(\frac{B_v}{\sqrt{F_v(t)}}-
                         \frac{B_u}{\sqrt{F_u(t)}}\right)
                        \frac{dt}{t-r_{vu}}.                        \tag{5}
$$
The rational multiplier for the displayed order is the residue
of $R_v/B_v$ at that point.

## Differentiation and collision limits

Adjoin the constant one and the two integrals of $1,t$ against
$dt/\sqrt{F_v}$ for each vertex. This list is closed under
differentiating in $s$ over the rational function field.
The following reduction verifies the assertion, including the
moving poles.

In the numerator of a differential with denominator $\sqrt F$
one can subtract
$$
        F\,\partial_t h+\tfrac12(\partial_t F)h
$$
at the cost of the endpoint term $[h\sqrt F]_0^1$, for the
rational functions $h$ used below. It is rational because
$\sqrt{F_v(1)}=a_{vA}$ and $h$ stays finite at zero. At a nonzero
root $\beta$ of $F$ a simple pole is removed using $h=1/(t-\beta)$,
whose contribution has residue $-F'(\beta)/2$ where the prime
denotes the $t$ derivative. All these roots are rational functions
of the parameters. The fixed factor $t$ gives no pole at zero
under $s$ differentiation. A polynomial degree $j\ge2$ is reduced
with $h=t^{j-2}$, which gives leading coefficient $j-1/2$ times
the leading coefficient of $F$.

For the positive summand of (5) abbreviate $B=B_v$, $F=F_v$,
$r=r_{vu}$ and use dots for $s$ derivatives. After differentiating
subtract the above expression with
$h=-B\dot r/(F(r)(t-r))$ to remove the double pole. Its remaining
simple coefficient, divided by $B$, is
$$
       \frac{\dot B}{B}
           -\frac{\partial_s F(r)+F'(r)\dot r}{2F(r)} .
$$
Here $\partial_s$ acts at fixed $t$ before evaluation. This is
the same for both members of the pair because
$F_v(r)/B_v^2=F_u(r)/B_u^2$. The remaining simple contributions
therefore stay paired. The integrals are convergent throughout
the open chamber used in the derivation. There are
$HM$ unordered one-axis pairs, proving (1)
by taking a dependence of the derivative rows of (4).

Finally (3) is analytic near $s=0$ locally uniformly in all vertex
data. Thus (4) has a joint continuation as a sum, including when
individual terms have poles. For a specialized equation perturb the
vertex data along a generic rational direction, clear denominators
of the differential relation, cancel every common power of the
perturbation parameter and set it to zero. At least one coefficient
survives, and analyticity proves the specialized identity. The same
argument works over indeterminate physical sources. Writing the
equation in $s\partial_s$ and cancelling the common power of $s$
gives the [Taylor recursion](displacement.md#2-recurrence-including-all-orders).
The exceptional orders are nonnegative integral roots of a nonzero
polynomial of degree at most (1). Initialize those by (3), then
divide the coefficients by $(2H+1)_m$ to obtain the entire original
kernel. This last series converges at every displacement by (2)
and compactness of the four closed simplices.

## Exact replay

The [calculation](elliptic_theta.py) gives all coefficients of
$\mathcal K(s)/\pi$ through degree eight for one integral choice
of sources and displacements per unordered shape for $1\le H\le5$.
The [fifteen rows](elliptic_theta.json) include the split $(2,2,3)$,
for which the first three are $1/3,-93/14,54073/756$. The script
generates the data with a fixed integer seed. It compares (2) and
the density against the original Kirchhoff and exterior systems at
two sets of times per graph. At 81 conductance nodes per shape it
checks each merged path sum against separate simplex moments.
Writing $t=w_A$ and $u=w_B/(1-t)$ gives independent beta variables.
Interpolation on nine nodes per variable is exact because each
degree is at most eight. On a second, generic additive input the
calculation checks all 2,494 paired residues, the common branch
factor and the two reconstructions through (3) and (5) at two
rational points per graph.

~~~sh
python3 -B elliptic_theta.py | cmp - elliptic_theta.json
~~~
