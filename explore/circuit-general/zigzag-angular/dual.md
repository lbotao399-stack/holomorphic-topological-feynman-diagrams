# An all-level weight bound from planar duality

For each of the cores V7_0 and V7_2, every absolutely convergent scalar
period with positive integer Schwinger powers at any integer level $q$
belongs to the rational span of
$$
  1,\quad\zeta(3),\quad\zeta(5),\quad\zeta(3)^2,\quad\zeta(7).
$$
No assertion of numerical independence is needed. The proof below
uses planar duality to lower the number of position variables to four.
The main point is that **an entire edge of any admissible integer
power raises the weight by at most two** in a sequential integration.
This also gives the same bound for other strictly convergent
six-vertex graphs with the path property used below.

## Dual edges

Use the original edge orders from the level-three tables
[V7_0](../fiveloop/tables/V7_0_q3.json) and
[V7_2](../fiveloop/tables/V7_2_q3.json). In the table, each pair of
digits specifies an unordered pair of vertices. Hubs are held at
zero and a unit vector. All remaining edges away from these two
hubs form exactly the indicated path.

| Core | Dual edges in original slot order | Hubs | Path |
| --- | --- | --- | --- |
| V7_0 | 30 01 23 12 40 34 41 24 15 52 45 | 4,2 | 3,0,1,5 |
| V7_2 | 30 01 23 12 40 34 41 25 53 15 54 | 1,3 | 0,4,5,2 |

For each row [check_dual.py](check_dual.py) verifies over all
$\binom{11}6=462$ choices that a six-edge subset is a primal spanning
tree if and only if its complement is a dual spanning tree. It repeats
the test in the [historical edge orders](original_v7.json).
Writing $U$ for the resistance polynomial, the sum of products over
tree complements, this proves
$$
 U_G(t)=\left(\prod_e t_e\right) U_{G^*}(1/t).
$$
Make the reciprocal substitution on a chart with one edge fixed at
one, using the absolute Jacobian. Then
$$
 I_q(G;\alpha)= I_q(G^*;q-\alpha)
  =\frac{\prod_e\Gamma(\alpha_e)}{\Gamma(q)}
    \int\prod_{v\ {\rm off\ the\ hubs}}\frac{d^{2q}x_v}{\pi^q}
    \prod_{e=uv}|x_u-x_v|^{-2\alpha_e}.
$$
The second equality uses the [position dictionary](../graphical/REPORT.md).
In this formula **the original Schwinger powers are the dual position
powers**. Each lies in $[1,q-1]$ by strict convergence, and their sum
is $5q$. The dual has six loops. Its Schwinger powers therefore sum
to $11q-5q=6q$ as required.

There is also a direct shortcut for V7_0. With vertex 4 at zero,
1 at unit distance and 2 at the variable $z$, the remaining vertices
0 and 3 form the path $1,0,3,2$ centered at 4. Vertex 5 is an
independent triangle with legs to $4,1,2$. The three edges $12,41,42$
are direct rational factors. This is the
[zigzag calculation](spectrum.md) with one extra power of $|z|^2$
in the denominator. This extra factor is regular on the open diagonal,
so the same two-factor [diagonal argument](diagonal.md) applies.

## A class of functions preserved by convolution

Use the variables of the [sequential calculus](../graphical/gf.py).
Write $x=(x_1,x_\perp)$ in dimension $2q$, place the unit vector along
the first axis and set
$$
 z=x_1+i|x_\perp|,\quad b=\bar z,\quad w=z-b,\quad
 \lambda=q-1,\quad D=\partial_z\partial_b,\quad
 T=\frac{\partial_z-\partial_b}{w},\qquad M_\lambda=D-\lambda T.
$$
On functions invariant under rotations of $x_\perp$, the operator
$M_\lambda$ equals one quarter of the Laplacian, by radial differentiation.

Use finite sums of the form
$$
 f=\sum_{h=0}^{\lambda-1}T^h\!\left(\frac{\Phi_h}{w}\right).
 \tag{1}
$$
Each $\Phi_h$ is odd under exchange of $z,b$. It is a sum of
[binary single-valued words](../graphical/sv.py) times rational
functions with poles only at $0,1,\infty$ in the separate variables.
Coefficients can also contain single-valued endpoint constants.
Weight counts the word length and the weights of such constants.
All weight claims below are upper bounds on the terms of an explicit
representation. On the open diagonal the odd numerator vanishes and
division by $w$ is regular. Applying $T$ to a regular even function
preserves regularity and parity.

A rational hub factor $r=|x|^{-2a}|x-1|^{-2b_1}$ is even and belongs
to (1) by taking $\Phi_0=wr$. Multiplication by it preserves (1)
and the weight bound. In fact $T^k r$ has no diagonal pole by
symmetry, and the product rule gives
$$
 rT^h A=\sum_{i=0}^h(-1)^{h-i}\binom hi
 T^i\big((T^{h-i}r)A\big).
$$

Suppose $f$ is nonnegative, of weight at most $k$ in (1), and
$$
 g_m(x)=\int_{\mathbb R^{2q}}\frac{d^{2q}y}{\pi^q}
              f(y)|x-y|^{-2(q-m)}
 \tag{2}
$$
is finite at some separated $x$, with $1\le m\le\lambda$. We show
that $g_m$ belongs to (1) with weight at most $k+2$. The hypotheses
hold at every application along either path by positivity and
Fubini's theorem for the full convergent integral.

### Growth and differential equations

Take $g_0=f$ and use (2) for all $1\le j\le m$ in place of $m$.
Near either hub, if $r$ is the distance to that hub,
$f=O(r^{-2q+\epsilon})$ for some $0<\epsilon<1$. At infinity,
with $r=|x|$, one has $f=O(r^{-2m-\epsilon})$. To justify both
estimates, finiteness of (2) gives local integrability at the hubs
and integrability at infinity against $|y|^{-2(q-m)}$. The word
expansions in the three charts are convergent Laurent series with
a finite logarithmic polynomial at each degree, bounded below in
radial degree. These follow by iterated integration at zero and the
substitutions $1-z,1/z$ at the other charts. They are uniform in
direction. Indeed, after removing powers of the radial logarithm
and a fixed power of the squared distance, odd analytic numerators
divide by the angular difference and give even analytic functions.
The operator $T$ on even analytic factors again has a removable
diagonal denominator. Equivalently one can divide each homogeneous
odd polynomial by $z-b$ in the local chart. A nonzero leading
coefficient persists on an open set of directions, and a nonnegative
logarithm degree cannot give integrability at the borderline.
This proves the two strict power estimates.

For $1\le j\le m$, splitting the integral at distances $r/2,2r$
from the relevant hub or the origin gives
$$
 g_j=O(r^{-2q+2j+\epsilon})\quad\text{at the hubs},\qquad
 g_j=O(r^{-2(m-j)-\epsilon})\quad\text{at infinity}.
 \tag{3}
$$
In the middle annulus the translated kernel has integral $O(r^{2j})$,
and the other two regions use the larger distance for the kernel.
In particular every $g_j$ is $o(r^{-2\lambda})$ at both hubs and
goes to zero at infinity.

Off the hubs, distributional differentiation of (2) gives
$$
 M_\lambda g_j=c_j g_{j-1},\qquad
 c_1=-1/\Gamma(\lambda),\qquad
 c_j=(q-j)(1-j)\quad (j>1).
 \tag{4}
$$
The first constant is the flux of the fundamental solution, using
sphere area $2\pi^q/\Gamma(q)$. For higher $j$ the small sphere
flux vanishes, and ordinary radial differentiation gives $c_j$.
The growth bounds justify localizing the kernels and differentiating
the tails. Interior regularity of the Laplace equation gives smoothness
off the hubs.

### One increase in weight for an entire string of primitives

For $N\ge1$ a right inverse of $\partial_z^N$ on a word expression
$\Phi$ without diagonal poles is
$$
 B_{z,N}\Phi=
 \sum_{i=0}^{N-1}
 \frac{(-1)^i z^{N-1-i}}{i!(N-1-i)!}
 \int_{\rm sv} z^i\Phi\,dz .
$$
Here the primitive is single-valued in $z,b$. The binomial identity
for $(z-z)^{N-1}$ cancels the terms from differentiating the
primitives until the last derivative. Every summand increases weight
by at most one. For a simple pole append its binary letter. For
rational polynomial terms or higher poles take the rational primitive
and integrate by parts, decreasing the differentiated word length.
The $b$ version follows by exchanging the variables. None of these
operations needs a diagonal letter.

Set $N=m+\lambda-1$. Apply $B_{b,N}B_{z,N}$ to each input $\Phi_h$,
then take its odd part, obtaining $R_N\Phi_h$. Thus $D^N R_N\Phi_h=\Phi_h$.
Use the **same** longest primitive to define
$R_u\Phi_h=D^{N-u}R_N\Phi_h$ for $0\le u<N$. This makes
$D R_u=R_{u-1}$ and $R_0\Phi_h=\Phi_h$, with weight bounded by $k+2$
uniformly in $u$. Differentiation preserves the bound and the pole set.

The identities $[D,T]=T^2$ and $M_1=w^{-1}Dw$ give
$$
 M_\lambda T^h(\Phi/w)
 =T^h((D\Phi)/w)-(\lambda-h-1)T^{h+1}(\Phi/w).
$$
Write $P_0=f$. To construct a particular solution chain $P_j$
of (4) in form (1), use coefficients $\Psi_{0,h}=\Phi_h$ and solve
$$
 D\Psi_{j,h}=c_j\Psi_{j-1,h}+(\lambda-h)\Psi_{j,h-1},
 \qquad \Psi_{j,-1}=0 .
$$
Advance $j$ first and $h$ in increasing order within each row.
Replace each $R_u\Phi_a$ on the right by $R_{u+1}\Phi_a$.
No index exceeds $j+h\le N$. All $P_j$ thus have weight at most
$k+2$ and are smooth off the two hubs.

### Restoring the physical solution

We prove inductively that the difference $g_j-P_j$ consists only
of a finite sum of rational functions times constants of weight at
most $k+2$. More precisely the terms are harmonic polynomials times
powers $r^{2t}$ about the origin, or singular multipoles times
$r^{2t}$ about either hub, with $0\le t\le j-1$. For a homogeneous
harmonic polynomial $H_l$ of degree $l$ in the centered coordinate,
the two expressions are
$$
 H_l(x)r^{2t},\qquad H_l(x)r^{2(t-\lambda-l)}.
$$
Here the variable $x$ is translated to the chosen center. All terms
are rotation invariant about the line of the hubs. Their elementary
Laplacian rule is
$$
 M_\lambda\big(H_l(x)r^{2a}\big)
 =a(a+\lambda+l)H_l(x)r^{2a-2}.
$$
Therefore the correction at the preceding step can be integrated
rationally by increasing $t$ by one. The two divisors are
$(t+1)(t+1+\lambda+l)$ and $(t+1-\lambda-l)(t+1)$.
The second is nonzero because $t+1\le j-1\le\lambda-1$.
At $j=1$ no preceding correction is present.

Subtract these particular corrections from $g_j-P_j$. The remainder
is harmonic away from the hubs with at most polynomial growth at all
three ends. Its local spherical harmonic expansion has, in each
degree $l$, just the radial powers $l$ and $-2\lambda-l$ by the
radial equation. Polynomial growth leaves only finitely many singular
terms at each finite hub. Subtract them to obtain an entire harmonic
function of polynomial growth, hence a harmonic polynomial by the
interior derivative estimates. This proves the claimed form with the
additional terms at $t=0$.

There are no unknown constants from these harmonic additions.
By (3) all radial degrees $\le-2\lambda$ at either hub and all
nonnegative degrees at infinity come entirely from the negative
of the constructed particular solution and preceding corrections.
The singular harmonic terms at a hub are read off in exactly those
degrees, and they decay at infinity. The polynomial is then read off
at infinity. All these Laurent coefficients are rational linear
combinations of the same endpoint constants with total weight at
most $k+2$. At fixed radius the angular polynomials use the longitudinal
coordinate and the squared transverse radius, both rational in
$z,b$. Thus the resulting functions are even rational hub expressions
without diagonal poles, with the indicated constants. They enter (1)
in its $h=0$ term. This completes the proof of the convolution bound.

## Last integration and constants

Start with the hub factors on the first path vertex, of weight zero.
Apply (2) for each of the three path edges in turn, with $m=q-\alpha_e$,
multiplying by the hub factors at each new vertex. The last integrand
has weight at most six. The remaining position integral is
$$
 \frac{(-1)^\lambda\lambda!}{(2\lambda)!}
 \int_{\mathbb C} w^{2\lambda} f(z,b)\,\frac{d^2z}{\pi}.
$$
In (1) the largest possible diagonal denominator is $w^{2\lambda-1}$
because $T$ raises its order by at most two. Thus the plane integrand
has no diagonal pole even term by term. A single-valued $z$ primitive
raises weight by at most one. Taking the constant terms on the three
[Stokes circles](boundary_words.md) gives the integral, since the
initial integral converges absolutely.

For clarity, the finite check of endpoint coefficients suffices for
**arbitrary rational pole orders**. In each chart the local series of
ordinary iterated integrals at zero have rational coefficients with
logarithms. The constants enter only through the single-valued tensor,
the change of chart, exchange of variables and regularized endpoints.
[check_dual.py](check_dual.py) verifies these maps, with their weights,
on all $255$ binary words through length seven by the
[exact word and multiple-zeta rules](../graphical/REPORT.md).
Their coefficient labels are $1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$.
Products of total weight at most seven stay in this list.
Increasing a pole order merely requests further rational terms of
the local series. This proves the stated upper bound.

## Exact replay

The [receipt](dual.json) records the tree tests in both orders, the
finite word calculation and an independent full replay of the
level-three tables via the two dual paths. The latter uses
[seq.py](../graphical/seq.py) with a fixed hub and path choice and
compares every coefficient against the original tables and the
value digests in the [V7_0](control66.json) and [V7_2](control68.json)
controls. The level-three replay is a finite normalization check.
The analytic bound above does not extrapolate from it.

~~~sh
SV_WMAX=7 python -B check_dual.py | diff - dual.json
~~~
