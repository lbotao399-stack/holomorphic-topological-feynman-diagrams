# What survives at a finite upper heat cutoff

Use the [paper's Fourier convention](../../../../papers/unified/sections/s04_representation.tex),
with real topological momenta $\kappa$ and Gaussian $e^{-P_\kappa}$.
For a composite graph $\Gamma$ of [Theorem A](../BV.md) with
$N=Dn+2$ ordered edges, let $\omega$ be $\Omega^\kappa_\Gamma$
times any fixed holomorphic current word. It has degree $N-2$.
Edge positions start at zero. Both sections $\min t=\varepsilon$
and $\max t=L$ of the heat box are oriented radially by
$\iota_E\bigwedge_e dt_e$, where $E$ is the Euler vector field.

## The exact box identity

For $0<\varepsilon<L<\infty$, the following uses the free
coordinates of every mixed face in increasing edge order,

$$
\begin{aligned}
\int_{\min t=\varepsilon,\ \max t\le L} d\omega
&=\sum_{\substack{j\ne f\\\mathrm{ordered\ edge\ pairs}}}
(-1)^{j+f-\mathbf 1_{j<f}}
\int_{\substack{t_j=\varepsilon,\ t_f=L\\
        \varepsilon\le t_e\le L\ (e\ne j,f)}}\omega\\
&=\int_{\max t=L,\ \min t\ge\varepsilon}d\omega .
\end{aligned}
$$

On a lower face $j$ the orientation sign is $(-1)^j$.
Its outward upper boundary in direction $f$ supplies
$(-1)^{f-\mathbf1_{j<f}}$. The double-lower faces cancel in
pairs. On the upper section the two indices exchange roles and
the outward derivative at the lower end contributes a minus sign,
giving exactly the same answer. The same argument works with a
separate positive interval on each edge.

At zero topological momentum $d\omega=0$ by the loop-current
and Euler-form identities. At nonzero momentum the two-edge tree
already distinguishes the two statements. If $u,v$ are its two
squared topological currents, $\omega=e^{-u t_0-v t_1}$ and the sum is

$$
e^{-u\varepsilon-vL}-e^{-uL-v\varepsilon}
\ \longrightarrow\ e^{-vL}-e^{-uL}.
$$

## The collapsing cluster and the outer graph

For a tight graph, write $\mathcal K_\Gamma^{\max=L}$ for the
integral of its word and Fourier form on $\max t=L$ with no
lower cutoff. The momenta at a collapsed vertex are added.
For the set $\mathcal A(\Gamma)$ of saturated clusters and the sign
$s_A$ of [Theorem A](../BV.md), the finite-scale identity is

$$
\boxed{\displaystyle
\sum_{\substack{A\in\mathcal A(\Gamma)\\\mathrm{saturated\ clusters}}}
s_A\,\mathcal K_{\Gamma/A}^{\max=L}
        (\lambda^{\Gamma/A},\kappa^{\Gamma/A})
   [\mathcal K_A(\lambda^A;0)]
 =\int_{\max t=L}d\omega .}
$$

The inner kernel has zero topological momentum. Its holomorphic
sources $\lambda^A$ include the exterior currents with the endpoint
signs of Theorem A. The square brackets distribute all current
words, including those present before collapse. The outer kernel
is evaluated on the upper section. Replacing both factors by
lower-section integrals at finite cutoffs is unjustified.

### Smoothness at all nested scales

On each ordered sector $t_{\sigma 1}\le\cdots\le t_{\sigma N}=L$
write $s_i=\sqrt{t_{\sigma i}/t_{\sigma(i+1)}}$ for $1\le i<N$.
The closed cube in these variables resolves simultaneous collapses.
The currents $y,\bar w$ are smooth up to every face. In the
spanning-tree formula divide the cotree monomials by the one
chosen by Kruskal in sector order. All resulting exponents are
nonnegative, since a prefix contains at least as many cotree edges
as its nullity, with equality for the greedy tree. The denominator
contains $1$. The holomorphic form is a wedge of differentials of
loop currents. $P_\kappa$ is smooth as well.

For the real directions let $C$ be the positive fundamental-cycle
matrix, $S=t^{1/2}C^{\mathsf T}$, $M=S^{\mathsf T}S$, and choose
an oriented orthonormal frame $F=SR$ of its columns. Here $t$ in
a matrix expression is diagonal. First divide each column of $S$
by the square root of its chord time. The entries are signed
monomials in $s_i$, since all tree edges on the path precede the
chord. The chord minor is a signed identity. Orthogonalization
therefore gives a smooth $F$ throughout the cube, with
$\det R=(\det M)^{-1/2}$ in the interior.

In one real direction $\mu$, change the cycle slots by
$R^{\mathsf T}$. This absorbs one factor of $(\det M)^{-1/2}$.
The transformed mean and covariance are

$$
\begin{aligned}
i R^{\mathsf T}C\,dt\,\bar w^\mu
 &=2i F^{\mathsf T}d\sqrt t\,\bar w^\mu,\\
-\frac{1}{2} R^{\mathsf T}dM\,M^{-1}\wedge dM\,R
 &=2\,dF^{\mathsf T}(\mathbf1-FF^{\mathsf T})\wedge dF .
\end{aligned}
$$

Indeed $dM=2\,dS^{\mathsf T}S=2S^{\mathsf T}dS$,
$dS^{\mathsf T}\wedge dS=0$, and projection annihilates $S\,dR$.
Both expressions are smooth, including at intersections of faces.
This argument treats the full Gaussian moment in every real
direction, including an odd number of unpaired slots.

### Restriction and signs

On $s_k=0$ the first $k$ edges form a subgraph $A$. A fundamental
cycle with chord in $A$ lies inside $A$. In every other rescaled
column the entries on $A$ are zero upon restriction. The orthogonal
splitting of the two blocks holds along the whole face, hence also
for tangential derivatives. The covariance splits into the two
covariances. On the inner edges $d\sqrt{t_e}$ restricts to zero,
so every inner mean vanishes. The Gaussian exponential restricts
to the outer one. Kirchhoff elimination gives the same source
transfers for $y$ and $\bar w$ as at zero external momentum.

If $h$ is the nullity of $A$, the inner form needs $Dh$ differentials
along the $|A|-1$ inner coordinates after the outer top degree is
taken. For $|A|>Dh+1$ the outer form exceeds its available degree.
Disconnected clusters lose one radial coordinate per component.
A non-induced cluster leaves a self-loop. More generally an
over-saturated subset of a piece forces the form to vanish also
at nonzero momentum. In a basis adapted to that subset every
cycle slot supported there contributes one time differential
there, in a mean, a covariance, or a holomorphic factor.
At saturation of the entire available degree, the form contains
every differential of the subset. Its contraction with $E$ is
zero, by the voltage equation and $\iota_E dM=M$. The terms
missing one differential of the subset force its coefficient to
vanish, as in [the zero-momentum argument](../V_T1.md).

The remaining faces are precisely the saturated ones, up to
zero contributions. The sign from the orientation, cycle bases
and the holomorphic block is $s_A$ by the same incidence
permutations as at zero momentum. For $T=1$ a nonzero inner
real moment has even $h$, so moving an outer real block past
the inner holomorphic forms costs no sign. For $T\ge2$ the
inner Pfaffian square makes $h>0$ vanish, leaving only $h=0$.
Applying Stokes on the closed sector cubes and cancelling ties
between adjacent sectors proves the boxed formula.

It is also the limit of the finite-box identity. For example, if
$C_\sigma$ bounds the absolute coefficient of $d\omega$ on one
upper cube and $\delta=\sqrt{\varepsilon/L}$, the error on that
cube is at most

$$
C_\sigma\operatorname{vol}
 \left\{s\in[0,1]^{N-1}:\prod_i s_i<\delta\right\}
=C_\sigma\delta
 \sum_{\substack{0\le j\le N-2\\\mathrm{integrated\ exponential\ series}}}
 \frac{\log^j(1/\delta)}{j!}.
$$

Set $x_i=-\log s_i$ and integrate the exponential in
$\sum_{i\,\mathrm{sector\ ratios}} x_i$ over the simplex slices to get this equality.
At $\kappa=0$ the tight outer form is projective. The upper
section then gives exactly the local kernel and the right side
is zero.

## Local observables and changes of regulator

For a **tight** graph consider independent lower times
$\varepsilon_e>0$ and upper times $L_e$, possibly infinite.
Take $\max_e\varepsilon_e\to0$ and $\inf_e L_e$ bounded away
from zero. On a ray $t=rq$ with $\max q=1$ the lower section is

$$
r=\max_e(\varepsilon_e/q_e),\qquad
r\le\min_e(L_e/q_e).
$$

The second condition restricts the domain. At each fixed interior
$q$ it eventually holds, and $r\to0$. Horizontality eliminates
every term containing $dr$ from the pullback. In particular
no derivative of the piecewise maximum enters. With $j$ free
real means the only radial factor is
$r^{j/2}e^{-rP_\kappa(q)}$. The [sector bound](../../../../papers/unified/sections/s04_representation.tex)
of the ultraviolet theorem is uniform in $r$, since
$r^{j/2}e^{-rP_\kappa}\prod|\bar w_e|$ is bounded by a constant
times the product of $q_e^{-1/2}$ over the unpaired slots.
In squared ratios $x_i=q_{\sigma i}/q_{\sigma(i+1)}$ the full
bound is a constant times $\prod_i x_i^{-1/2}$. In $s_i=\sqrt{x_i}$
it is bounded. Only $j=0$ survives by dominated convergence. At
zero loops the sole heat edge gives the same limit directly.

Thus every local kernel, including every holomorphic word, has
the same limit as at $\kappa=0$. The conclusion is uniform over
the displayed class with a common lower bound on the upper times
and a common vanishing upper bound on the lower times. Indeed on
any interior cube $s_i\ge\eta>0$ convergence is uniform, while
the measure of its complement tends to zero with $\eta$. This
also covers normalized smooth averages of such heat boxes with
uniformly bounded total variation. Fixed polynomial vertices
give a finite sum per order, so the same statement holds for the
curvature, supercharge and marked product.

### Changes of the interaction

For a family of reduced solutions consider an integrated generator
$X$ of parity $D+1$ with positive $\hbar$ order and a path
$\dot{\mathcal I}=\mathbf QX$. Put
$VY=(-1)^{D+1}\{X,Y\}_{\mathcal I}$, an even operator.
By the [linearized identity](product.md),

$$
\dot{\mathbf Q}Y=\{\mathbf QX,Y\}_{\mathcal I}
=(\mathbf QV-V\mathbf Q)Y,\qquad
\dot U=-VU,\quad U(0)=1
\quad\Longrightarrow\quad
\mathbf Q(t)U(t)=U(t)\mathbf Q(0).
$$

Here $t$ parametrizes the path, independently of the heat times.
Successive integrations give a well-defined filtered inverse
since $V$ has positive order. The map is the identity on the
associated graded algebra and identifies all differentials
$d_r$ of the $\hbar$-adic spectral sequence. Explicitly, any
representative with $\mathbf Q(0)Y$ divisible by $\hbar^r$ is sent
to one with the same divisibility and the transported leading
obstruction. Boundaries transform by the same identity.

Even the cohomology product is transported. Write
$\{X,Y,Z\}_{\mathcal I}$ for the three-input sum with
$k_n-2$ interaction entries, as in the defect in [product.md](product.md).
The odd operation

$$
h_X(A,B)=(-1)^{(D+1)|A|}
\left.\{X,Aa,b_{\rm aux}B\}_{\mathcal I}\right|_{\rm aux=0}
$$

satisfies

$$
\begin{aligned}
\frac{d}{dt}(A\star B)+V(A\star B)
 -(VA)\star B-A\star(VB)
={}&-\mathbf Q h_X(A,B)-h_X(\mathbf QA,B)\\
&-(-1)^{|A|}h_X(A,\mathbf QB)
\end{aligned}
$$

for fixed $A,B$. To check this, vary the two-input identity with
$\mathcal I+sX$, $s$ odd and on the left. The linear coefficients
of $\mathbf Q$, the binary operation and the curvature respectively
are $V$, $-\{X,\cdot,\cdot\}_{\mathcal I}$ and $-\mathbf QX$.
The last one in the defect gives minus the path derivative of
the binary operation, since pulling $s$ through the ternary
operation gives a minus sign. Applying the auxiliary projection
gives the displayed formula. For transported closed inputs
the derivative of the product pulled back by $U^{-1}$ is therefore
$\mathbf Q(0)$-exact.

This proves B2 for the heat profiles above and for changes of
interaction related by such a path. An arbitrary finite change of
couplings need not be generated this way.

## Exact tests

```sh
python subject/foundations/bv/marked/verify_cutoffs.py
```

[Replay](verify_cutoffs.py) and [output](cutoffs.log). For the
four-edge polygon in two holomorphic directions choose a particular
solution of current conservation with edge vectors $p_e$. The
common cycle current is
$-\big(\sum_{e\,\mathrm{edges}} t_e p_e\big)/\big(\sum_{e\,\mathrm{edges}} t_e\big)$. On a mixed
face the two free times range over a rectangle which maps
projectively to a quadrilateral. The pullback is its signed
area form times a polynomial. The code integrates the two triangles
by exact barycentric moments, checks the 3,456 signed face terms
in 288 boxes, and compares all 384 limiting triangles.
For moving momenta it expands the Gaussian by the number of means
and takes the leading rational coefficient at the cut. This checks
the limiting exponential, determinant and all selected differential
components, including nonzero inner loop clusters and $T=2,3$
outer forms which vanish at zero momentum.
