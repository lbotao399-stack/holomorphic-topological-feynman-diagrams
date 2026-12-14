# Stereographic gauge for all sixth-order monomials

The [shifted column](shift.md#formula) has a positive series with
**eighteen outer indices**, one per original edge, and finite rational
coefficients per group. It also has a fully expanded hypergeometric
version with **at most 47 independent unbounded indices**. This
requires more parity choices than the
[ball formula](ball_horn.md) and its
[sixty-index variant](../../../../notes/reviews/2026-12-13-ball-horn.md).
All coefficients of the angular functions are nonnegative. They are
common to every resistance monomial in all three rank powers. Signs
of the physical polynomial remain in the finite differential operators.
Neither representation gives a fast numerical evaluation by itself.

## A positive change of scale

Use the monomial conventions of (1) and (4) of the ball formula. A
nonzero coefficient $P_{d,p}$ has edge powers $a_e=13/2-p_e>0$
summing to 90. Fix a ground vertex $g$. Write
$$
 \alpha_i=\sum_{e\ni i}a_e,\qquad
 \beta_i=15-\alpha_i,\qquad
 \lambda_i=\beta_i+5 .
$$
The vertices have degree at most three, so $\lambda_i\ge1/2$.
Also $\sum_{i\ne g}\beta_i=\alpha_g$. For the twelve nonground
positions with $x_g=0$ and $\max |x_i|=1$, insert the identity
$$
 1=-\int_0^\infty \frac{d}{dT}
    \prod_{j\ne g}(1+T|x_j|^2)^{-\lambda_j}\,dT .
$$
The derivative gives the same product times
$\sum_{i\ne g}\lambda_i T|x_i|^2/(1+T|x_i|^2)$ in logarithmic
measure $dT/T$. Setting $y_i=\sqrt T x_i$ thus restores the ordinary
volume on all twelve positions. Indeed the degree of the volume cancels
the degree $-180$ of the edge kernels, and the removed scale in (4)
is the logarithm of the squared radius.

Stereographic coordinates give independent spherical variables
$\omega_i=(2y_i,1-|y_i|^2)/(1+|y_i|^2)$ on $S^{15}$, with the ground
at the north pole. Write $u_{jk}=\omega_j\cdot\omega_k$,
$z_j=u_{jg}$, and put
$$
 F_i=\frac{1-z_i}2\prod_{j\ne g}\left(\frac{1+z_j}2\right)^5 .
$$
The ordinary volume and edge distances satisfy
$$
 d^{15}y_j=(1+z_j)^{-15}dS_j,\qquad
 |y_j-y_k|^2=\frac{2(1-u_{jk})}{(1+z_j)(1+z_k)} .
$$
The factor $2^{\alpha_g}$ cancels $2^{-\sum_{j\ne g}\beta_j}$.
The sphere area is $2\pi^8/7!$. Thus the original monomial integral
in (4) of the ball formula is
$$
 I(a)=\frac{2^{-78}\pi^6\prod_e\Gamma(a_e)}{(7!)^{12}}
 \sum_{i\ne g}\lambda_i
          \mathbb E\left[F_i\prod_e(1-u_e)^{-a_e}\right].       \tag{1}
$$
Here and below spherical expectations use probability measure. By
rotation invariance the ground can also be averaged independently.

The extra five units at every vertex serve two purposes. First all
terms in the derivative of the damping factor have the same sign.
Second, each $F_i$ contains $1-z_i^2$. This kills the total collision
also in angular expansions that replace signed coordinates by their
absolute values. A bare insertion $1-z_i$ can leave an antipodal
singularity after that replacement.

## The common functions

For variables $v_e$ define $\vartheta_e=v_e\partial_{v_e}$ and use
the rising factorial $(x)_m$. For each nonground $i$ put
$$
 H_i(v)=
 \sum_{n\in\mathbb N^{18}}
   \prod_e\frac{(1/2)_{n_e}}{n_e!}\,v_e^{n_e}
      \ \mathbb E\left[F_i\prod_e u_e^{n_e}\right],\qquad
 P_{di}(\vartheta)=\sum_p P_{d,p}\lambda_i(p)
                  \prod_e(1/2+\vartheta_e)_{6-p_e}.
$$
The sum over $p$ is restricted to nonzero monomials. With the finite
column, ordered rows and denominators of the shifted formula, the
three coefficients are
$$
 \boxed{\displaystyle
 c_d=F_d+\frac{2^{-78}\pi^{12}}{6(7!)^{12}}
 \sum_{[j,g_{\rm core},m,D,W]}\frac1D
       \sum_{i\ne g} \left.P_{di}(\vartheta)H_i(v)\right|_{v=\mathbf1}.} \tag{2}
$$
Here $F_d$ with a rank subscript denotes the finite column, distinct
from the angular factor. Indeed
$\Gamma(a)(a)_n=\sqrt\pi(1/2)_n(1/2+n)_{6-p}$ and there
are eighteen edge factors. The remaining power of $\pi$ in (2)
includes the $1/(6\pi^3)$ from the original trivalent measure.
Differentiate in the open polydisk and take the limit coefficientwise
by the absolute convergence proved below.

The finite expectation in each of the eighteen-index groups can be
evaluated directly. Expand $F_i$ in ordinary powers of $z$, allowing
extra edges to the ground. Let $m_e$ denote the resulting dot powers
on this augmented graph, and $d_j$ the sums incident to each vertex.
An odd $d_j$ gives zero. Otherwise for the symmetric matrix $A(t)$
with zero diagonal and off-diagonal entries the sum of the variables
$t_e$ joining the two labels, the moment is
$$
  \frac{\prod_e m_e!}{\prod_j 2^{d_j/2}(8)_{d_j/2}}
         [t^m]\det(I-A(t))^{-8}.
$$
This is the moment generating function of the edge dot products of
independent standard Gaussians in sixteen dimensions. Division by the
independent radial moments gives the displayed expression. For a
calculation without any signed intermediate expansion use the next rule.

## Unrestricted indices and positivity

Keep the ground axis first. Write
$\omega_j=(\sqrt{1-z_j^2}\,\xi_j,z_j)$, where the $\xi_j$ are
independent uniform unit vectors in dimension 15. On every edge write
$n_e=h_e+k_e$. Take $k_e=0$ at the ground and expand the remaining
powers into $h_e$ longitudinal factors and $k_e$ transverse dot products,
including $\binom{n_e}{h_e}$. At vertex $j\ne g$ let
$H=\sum_{e\ni j}h_e$, $2B=\sum_{e\ni j}k_e$ and
$\delta=\mathbf1_{i=j}$. Odd transverse incidence vanishes. The
first-coordinate factor is
$$
 \frac1{2^{5+\delta}}
 \sum_{\substack{0\le l\le5-\delta\\H+l\ {\rm even}}}
   \binom{5-\delta}{l}
   \frac{(1/2)_{(H+l)/2}(15/2)_{B+\delta}}
        {(8)_{(H+l)/2+B+\delta}} .                            \tag{3}
$$
This follows by writing the marked factor as
$(1-z_j^2)(1+z_j)^4/64$ and using the beta law of $z_j^2$.
For each parity at least one term survives and all are positive.

Evaluate the remaining moments of $\prod(\xi_j\cdot\xi_k)^{k_e}$
by the [two exact operations](../../../../notes/reviews/2026-12-13-ball-horn.md#two-exact-operations)
in dimension 15. Use the same choice of leaf or bivalent vertex
and the same minimizing axis in a component of minimum degree three.
Choose the ground to minimize the resulting number of indices, then
parity bits, then ground label. This time the first layer costs just
18 indices and 18 parity bits, from $h_e=2r_e+\epsilon_e$ for each
edge. All $r_e$ run freely. Reconstruct $k_e$ from the later layers,
so $n_e=h_e+k_e$ introduces no extra index. In each parity pattern
all arguments in (3) change by integers under the free increments,
and the finite sum is a rational factor times any one of its terms.
Hence every unit-step coefficient ratio is rational. The census gives

| Independent indices | 43 | 44 | 45 | 46 | 47 |
|---|---:|---:|---:|---:|---:|
| Graphs | 15 | 95 | 262 | 821 | 100 |

There are at most 24 parity bits. Counting all twelve possible
marks and all parity choices separately gives 208,851,173,376
series. The grouped version requires just twelve common series
per graph, each indexed by the eighteen original powers with
finite coefficient computations.

For convergence before any cancellations, first expand the original
dot products in an orthonormal basis starting with the ground
axis. Leave $1-z_i^2$ intact. The absolute sum of the multinomial
terms is bounded by replacing every coordinate by its absolute value,
including in $(1+z_j)$. The resulting integral is at most
$2^{16\cdot12}$ times the positive integral in (1), by reflection
symmetry and restriction to the positive orthant. This also proves
integrability for the base functions alone by domination whenever
one admissible monomial on that graph is present. At fixed $n$ the
changes to (3) and the transverse moment rule are finite identities.
Regrouping their positive terms therefore preserves the sum.

## An effective cutoff

Fix a monomial before its signed physical multiplier and let
$0<\eta<1/2$, for instance $1/4$. For omission of $n_e\ge M$ use
$$
 \frac{(a_e)_n}{(a_e+\eta)_n}
  \le\left(\frac{a_e+\eta}{a_e+\eta+M}\right)^\eta
             \qquad(n\ge M).
$$
The grouped coefficients are positive, so it remains to bound (1)
with only the angular edge exponent raised by $\eta$, keeping the
old prefactor and weights. Absolute convergence at the raised exponent
follows by the same orthant argument once the positive bound below is
established. Back on the maximum-radius section with $y=\sqrt T x$
the additional factor at $e=jk$ is at most
$$
     2^{-\eta}(1+T)^{2\eta}T^{-\eta}|x_j-x_k|^{-2\eta}.
$$
The damping product is at most $(1+T)^{-1/2}$ from the vertex
realizing the maximum, and the marked flux is at most $T/(1+T)$.
Including $dT/T$ the scale integral is thus bounded by
$2^{-\eta}\mathrm B(1-\eta,1/2-\eta)$ before the distance factor.
For a maximum vertex choose a simple path from the ground to it.
On that section $1\le\sum_f |x_{f_1}-x_{f_2}|^{2\eta}$, summing
along the path. One may enlarge this to all graph edges, removing
dependence on the leader. An upper bound for the raised expression
is consequently
$$
  2^{-\eta}\mathrm B(1-\eta,1/2-\eta)
    \left(\sum_{i\ne g}\lambda_i\right)
     \sum_f
       \frac{\prod_j \Gamma(a_j)}{\prod_j\Gamma(a'_j)} I(a'),
 \qquad a'=a+\eta\,\mathbf1_e-\eta\,\mathbf1_f.                \tag{4}
$$
Here $j$ in the gamma products runs over edges. Each changed
monomial has the same homogeneity and retains strictly positive
cut margins by the [half-integral slack test](ball_horn.md).
Use the [Riesz elimination](riesz_mesh.md) for finite upper
bounds. Multiply (4) by the ratio estimate, sum over omitted
edges, and use absolute multipliers from the physical polynomial.
This yields a terminating absolute-error prescription.

## Exact checks

In dimension $2q$, the one-grounded-edge integral of power $q$
equals one. The dot variable $(1+z)/2$ on $S^{2q}$ has law
$\mathrm{Beta}(q,q)$. Replacing five by any $\gamma\ge0$, the
angular factor, including its weight, is
$(q+\gamma)2^{-q}\mathrm B(q+\gamma,1)/\mathrm B(q,q)$.
The volume prefactor is
$2^{-q}\Gamma(q)\pi^{-q}|S^{2q}|$. Their product equals one by
duplication of gamma.

A cycle check in dimension three takes a triangle with all powers
one. The original integral is
$\int_{u,v>0}(uv+u+v)^{-3/2}\,du\,dv=2\pi$.
The volume prefactor is $\pi/2$. To compute the angular factor
directly, mark vertex one and write
$z_1=wz_2+\sqrt{(1-w^2)(1-z_2^2)}t$, where $w=u_{12}$.
Here $t$ is uniform on $[-1,1]$ and the two remaining cosine
variables are independent with the shifted $\mathrm{Beta}(3/2,3/2)$
law. Cancel $1-z_1$ and use symmetry of the two marks. The
remaining expectation is
$$
 (1+\gamma)\mathbb E
 \frac{((1+z_1)/2)^\gamma ((1+z_2)/2)^\gamma}
 {(1-w)(1-z_2)}=4 .
$$
The [replay](sphere.py) verifies this by finite beta sums at
$\gamma=0,\ldots,12$, checks (3) against a signed beta expansion
in 1,462 cases, and tests a longest even subgraph on every one
of the 1,293 rows with additional longitudinal powers on the
ground edges. The independent tensor test contracts each cycle
as the trace of a product of second moments, using the one
longitudinal and fifteen transverse eigenvalues. The digest in
[the receipt](sphere.json) includes every plan and exact moment.

~~~sh
python3 -B sphere.py /tmp/shifted.jsonl | cmp - sphere.json
~~~
