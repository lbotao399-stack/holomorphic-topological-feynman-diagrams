# The closed heat line and the two-vector Ward identity

Use the [regular heat kernels](README.md), the probability volume
$d\nu=\omega^3/\pi^3$ and the [one-vector conventions](one_eta.md).
At topology degree zero with two external regular two-forms, no
external gauge fields and any number of scalars, there are two
bubble contributions. The ordered, unshifted Ward values on
$\bar D f,Y$ in units of
$$
 E(f,Y)=\int g^{l\bar j}\partial_l(D f)(D Y)_{\bar j}\,d\nu
$$
are
$$
   \boxed{\displaystyle
   \frac1{15}\quad\text{(sphere pair)},\qquad
   -\frac{28}{120}\quad\text{(disk pair)},\qquad
   -\frac16\quad\text{(sum)}.}                                      \tag{1}
$$
Here $f$ is an ordinary vector, $Y$ a vector-valued antiholomorphic
one-form, $\bar D$ the Dolbeault differential on bundle coefficients
and $D$ the divergence for the metric volume in the holomorphic
index. The disk entry uses the
[independent open calculation](all_disks.md). The corresponding
two ordered terms with one heat mark, **added**, have the
opposite sign for either pair. The action factors are given below.
We give a simultaneous local initial value, with no assumption of
vanishing divergence, and an exact nonzero spectral test.

## The three closed radial channels

Write $x=c^2$, $y=s^2=1-x$ and take precisely the two frames
$g,gR$ of the [open radial calculation](radial.md). Work in the
tensor convention of the [character calculation](spectrum.md),
so holomorphic bundle operations commute with the antiholomorphic
exterior generators. Strip off $\rho$ on the closed line. The
kernel from $gR$ to $g$ of
$$
 P_{a,b}=\partial h\int_a^b e^{-t\Delta}\,dt
$$
maps a holomorphic one-form to a two-form, lowering antiholomorphic
degree from $q+1$ to $q$. With $e_1$ the first holomorphic
covector and $\iota_1$ contraction in the first antiholomorphic
direction, it is
$$
  -y\, (e_1\wedge)\iota_1\, B_i(x;a,b),\qquad
 B_i=x^{d_i/2}\sum_{m\ge0}
 v_i(m)P_m^{(4,d_i)}(2x-1)
 (e^{-a\nu_i(m)}-e^{-b\nu_i(m)}).                                   \tag{2}
$$
Only the transverse holomorphic input and the transverse
antiholomorphic factors after contraction figure in the table.
On the two transverse planes use the trace decomposition of
a covector times an antiholomorphic covector under the unitary
identification of the latter with a vector. The rank $r_i$
in the first row is **per exterior degree**.

| $i$ and subspace | $r_i$ | $d_i$ | $\nu_i(m)$ | $v_i(m)$ | $B_i(x;0,\infty)$ |
|---|---:|---:|---|---|---|
| $A$, $q=0,2$ | 2 | 1 | $2(m+2)(m+4)$ | $(m+3)^2(m+5)/3$ | $\sqrt{x}/y^4$ |
| $B$, $q=1$ trace | 1 | 0 | $2(m+1)(m+4)$ | $(m+2)(m+3)(2m+5)/6$ | $1/y^4$ |
| $C$, $q=1$ traceless | 3 | 0 | $2(m+2)(m+3)$ | $(m+1)(m+4)(2m+5)/6$ | $(1-2y/3)/y^4$ |

The reversed line has the **same** sign. Both first-frame factors
reverse. The last column is an off-diagonal expression. A single
uncut line is taken with its heat extension.

### Multiplicities, tensor shape and normalization

The stabilizer of the two lines acts through the full transverse
unitary group. The number of transverse holomorphic covectors
can only increase, while the number of transverse antiholomorphic
covectors can only decrease. The central phase forces equality
in both counts, so the surviving input has one transverse
holomorphic covector and the first antiholomorphic covector.
This gives exactly the table of possible intertwining spaces.

For details of the spectral restriction let $j$ be one quarter
the number of boxes of the $SU(4)$ diagram, and write it as
$(4j-v-w,v,w,0)$. The positive eigenspace in bidegree $(p,q)$
is a sum of four types generated from vectors killed by both
$\partial^\dagger,\bar D^\dagger$ by applying neither, one
or both of $\partial,\bar D$. Indeed the normalized pairs of
creation and annihilation operators each have anticommutator one
by the two equal Kähler Laplacians, and the two pairs commute in
our tensor convention. The common kernel and its three translates
give the direct sum by applying the two commuting occupation
operators. The map $\partial h/\nu$ at eigenvalue $\nu>0$ is an
isometry from $\bar D$ of the common kernel in bidegree $(1,q)$
onto $\partial$ of that kernel. It is zero on all other copies.

For a check of the counts, let $t_{p,q}$ be the number of integers
$\max(0,q-p)\le k\le\min(3-p,q)$ such that
$$
 \mu_a=j-1+\mathbf1_{a\le k}+\mathbf1_{a\le 3-p+q-k},\qquad
 4j-v-w\ge\mu_1\ge v\ge\mu_2\ge w\ge\mu_3\ge0 .
$$
This is the multiplicity by the interlacing rule of the open
calculation. Indeed tensoring the complementary holomorphic
exterior power of degree $3-p$ by the exterior power of degree
$q$ puts $k$ boxes in the second column and $3-p+q-k$ in the
first. Equivalently multiply the alternating determinant for
the first exterior power character by the elementary symmetric
function in degree $q$ and discard terms with repeated
alternant exponents. The determinant twist removes one full column.
If $n_{p,q}$ counts the common kernels, then
$t_{p,q}=n_{p,q}+n_{p-1,q}+n_{p,q-1}+n_{p-1,q-1}$ with negative
indices zero. For $j\ge1$ substitution gives
$$
\begin{array}{c|ccc}
(v-j,w-j)&n_{1,0}&n_{1,1}&n_{1,2}\\\hline
(0,-1)&1&0&0\\
(0,0)&0&1&0\\
(1,-1)&0&1&0\\
(1,0)&0&0&1
\end{array}
$$
with zeros elsewhere. Only $-1,0,1$ can occur in these columns
of the interlacing test, and the last row needs $j\ge2$.
The middle two rows are respectively trace and traceless.
Indeed the $(0,0)$ common kernel at $(v,w)=(j,j)$ gives the
trace line map by multiplication by the Kähler form. This
multiplication commutes with $\partial h$ by the Kähler identities
or by anticommuting both factors through the exterior pair,
using $\partial^2=0$. On the radial transverse spaces it
produces exactly the trace. For $(v-j,w-j)=(1,-1)$ there
is no $(0,1)$ copy to receive contraction by the adjoint
Lefschetz operator on $(1,2)$. This excludes the trace channel.
Taking $m=j-1$ in the first three rows, $m=j-2$ in the last,
the Casimir calculation gives the stated eigenvalues.

By the exterior-power matrix coefficient argument in the open
calculation, the polynomial degree in $c,s$ is at most $4j-v-w$.
Reversing $s$ preserves the coefficient. Reversing both $c,s$
has sign $(-1)^{1+q}$. At coincidence the central phase on
all three directions changes weight by two, so the kernel
vanishes at least quadratically. This proves the factor
$y x^{d_i/2}$ times a polynomial in $x$ of degree at most $m$.
Orthogonality and the probability density $3y^2$ give exactly
the shifted Jacobi system of weight $x^{d_i}y^4$.

To see the sign as well as the size, fix the input at the origin
and write the first nonzero output term as a quadratic polynomial
of $\bar z$. Apply $\partial^\dagger\bar D$ and take the fibre
trace at zero. On the spectral coefficient this gives
$\nu \dim(V_\nu)/2$ by the isometry calculation and homogeneity,
where $V_\nu$ denotes the particular representation. Locally
the differentiating operation is
$-\sum_{k,l}\iota^{\rm hol}_k\varepsilon^{\rm anti}_l
\partial_{\bar k}\partial_{\bar l}$ there. Its trace is
$-12$ times the spherical average pairing of the quadratic
coefficient against $(e_1\wedge)\iota_1$ in the corresponding
radial frame. This follows from the fourth moment
$(\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})/12$ on
the unit sphere of directions in $\mathbb C^3$.
Consequently the coefficient including its sign is
$-\nu\dim(V_\nu)/(24r_i\binom{m+4}4)$, which gives (2).
Writing $h_{i,m}$ for the squared Jacobi norm in the displayed
weight, one also gets
$$
  3r_i h_{i,m} v_i(m)^2=\dim(V_\nu),\qquad
  \nu_i(m) h_{i,m} v_i(m)=8\binom{m+4}4.                               \tag{3}
$$

### The uncut limit and the cancellation in the trace

For the last column of the table use Rodrigues' formula, which
gives for $d=d_i$ and $k=3,4$
$$
 \int_0^1 x^d y^{4-k}P_m^{(4,d)}(2x-1)\,dx
       =\binom{m+k-1}{m}\operatorname{B}(m+d+1,5-k).
$$
Thus the proposed last column divided by $x^{d/2}$ has exactly
the Jacobi moments $h_{i,m}v_i(m)$ in weight $x^d y^4$.
The moments identify the distribution against smooth tests
by the polynomial derivative bounds in the
[edge expansion](edges_uv.md), or by moving arbitrary powers of
the Jacobi operator onto the tests. In particular they identify
the off-diagonal kernel. We also need uniform short-time bounds
before taking two copies.

Set $K_i=-\partial_t B_i(x;t,\infty)$ and $x=\cos^2 r$.
The unconjugated heat operator on $x^{-d_i/2}K_i$ is
$$
 2xy\partial_x^2+2(d_i+1-(d_i+6)x)\partial_x-\nu_i(0).
$$
Conjugating and changing variables gives on $K_i$
$$
 \tfrac12\partial_r^2+\tfrac12(9\cot r-\tan r)\partial_r+V_i(r),
 \qquad
 (V_A,V_B,V_C)=(-11-\tfrac12\tan^2 r,-8,-12).
$$
The initial functional in the unconjugated weight is eight
times evaluation at $1$ by (3). Hence the expansion on a
small fixed ball begins with
$$
 t^{-5}e^{-r^2/(2t)}
 \bigg[\frac1{96}
     \left(\frac{r^9}{\sin^9r\cos r}\right)^{1/2}
       +t\big(Z(r)+V_i(0)/96+O(r^2)\big)+O(t^2)\bigg],
$$
with a common smooth even $Z$. Here
$2\int_0^\infty u^9 e^{-u^2/2}du=768$.
The remainder also allows an arbitrary power of $t$ outside the
Gaussian. For clarity the construction is the transport recurrence
of the [edge proof](edges_uv.md), replacing its leading term by
the one above and applying the new operator in each step. The
first transport integral averages the potential along the radius,
so only $V_i(0)$ depends on the channel at coincidence. After
truncating at order $M$, the unconjugated heat-equation residual
in derivative order $j$ is bounded by $C_{M,j}t^{M-5-j}$.
Intervals of length $l$ have Jacobi mass at least $c l^6$,
giving polynomial derivative bounds by the same argument there.
Moving sufficiently many Jacobi operators onto the residual and
integrating each eigenmode proves the stated arbitrary remainder
by increasing $M$. Off the small ball the kernels are smooth to
zero time, with the $x^{1/2}$ factor in the radial frame
understood as in the spectral calculation.

It follows uniformly on all heat intervals that
$$
 |B_i|\le C y^{-4},\quad |B_i-B_j|\le C y^{-3},\qquad
 |-4B_A+B_B+3B_C|\le C y^{-2}.
$$
Indeed the last combination kills both displayed common terms
and $-4V_A(0)+V_B(0)+3V_C(0)=0$. Expanding each product around
$B_B$ shows that for **independent** intervals the combination
$-4B_A B'_A+B_B B'_B+3B_C B'_C$ is bounded by $C y^{-6}$.

## The unmarked and marked traces

At the sphere, the two internal flags have Hessian
$\lambda\,\iota_U/\rho$ in external, incoming, outgoing order.
Indeed, writing the outgoing two-form as $\iota_Z\Omega$,
its contraction evaluated on an incoming vector $W$ is
$\Omega(Z,U,W)=\Omega(U,W,Z)$. The vector is
$U=G V$ as in the [leading vertices](../auxiliary/generating.md).
In holomorphic bundle notation $\iota_U$ acts on a two-form,
with exterior multiplication by the antiholomorphic part
of $U$ on the left. All string and edge factors in a closed
bubble thus give $\lambda^2$, with no residual $\rho$. The
linearized variation uses the negative Hessian in the
[marked-cycle convention](gauge_ward.md#from-a-marked-supertrace-to-an-action-coefficient),
whose two negatives multiply to one. The extra holomorphic
derivatives are already in (2), with the tail-to-head sign
of the propagator. They act in the unshifted bundle coefficient
and introduce no Dolbeault exchange sign.

Write $W$ for the unshifted ordered supertrace
$\operatorname{Str}(\iota_U P\iota_{U'}P')$ before its weight.
Through either vertex the radial factor must be replaced in
the antiholomorphic exterior algebra and removed in the
holomorphic one. Thus only exterior degrees $(1,1)$ and the
two first-first components $U^1_{\bar1},(U')^1_{\bar1}$ survive.
For these inputs set
$$
 C(x)=y^{-2}\mathbb E_g[U^1_{\bar1}(g)(U')^1_{\bar1}(gR)] .
$$
The expectation is over probability Haar measure. The numerator
is smooth and even in $s$, and vanishes through order three at
$s=0$. Indeed rotate the first direction by a phase, compensated
on a transverse direction. The two components have combined
weight of absolute value four and each angular derivative gains
at most one unit of weight. The evenness and smoothness at the
other end follow by changing the sign of both $c,s$ as well.
These bounds hold uniformly on smoothly convergent tests.

The circulating exterior degree is $q+1$ with sign $(-1)^{q+1}$.
Including the overlap density gives
$$
 W=3\int_0^1 y^6 C(x)
        (-4B_A B'_A+B_B B'_B+3B_C B'_C)\,dx .
$$
Thus the two-interval formula passes by dominated convergence
to endpoint zero, and vanishes if an interval shrinks to zero.
On the full intervals the parenthesis is $4/(3y^6)$ and
$$
                        W_*=4\int_0^1 C(x)\,dx.                         \tag{4}
$$

For the Ward evaluation take $U=\bar D f$ and $U'=Y$.
Fix the second point at zero and let $u$ denote the first,
$r=|u|$ now the affine radius. At $u$ the first unit vector is
$(1+r^2)u/r$. Its scale factor cancels between the upper and
lower index of the first-first component. As $y=r^2/(1+r^2)$,
(4) gives the following inner integral at zero with a radial
exclusion,
$$
 \frac8{\pi^3}\int
     \frac{\bar u_i\bar u_j\bar u_k\bar u_l}{r^{12}}
     (\partial_{\bar j} f^i)(u)Y^k_{\bar l}(0)\,d^6u .
$$
The summed divergence vanishes by $3+3-6=0$ away from the origin.
At infinity the components of a smooth vector grow at most
quadratically, so there is no boundary term. On the inner boundary
the complex normal gives $-u_j/(2r)$. The first surviving Taylor
term has three holomorphic derivatives. The unit sphere's area is
$\pi^3$ and its sixth moment has all six pairings with denominator
$3\cdot4\cdot5$. The result is
$$
 -\tfrac1{15}\partial_k\partial_l\partial_i f^i(0)Y^k_{\bar l}(0).
$$
All pure holomorphic connection jets vanish at the centred
origin. Covariantizing and integrating by parts in $k$ gives
$$
 W_*(\bar D f,Y)=\tfrac1{15} E(f,Y)
      =\frac{i}{10\pi^3}\int\partial(D f)\wedge (D Y)\wedge\omega^2 .
                                                                         \tag{5}
$$

For the marked sum put $K_t=\partial H_t$ and $P=P_{a,b}$.
Use the supertrace of the graded commutator with $\bar D$ on
$\iota_f P\iota_Y P$. The term differentiating $Y$ vanishes
by the exterior degree test. Thus for smooth positive cutoffs
$$
 W(a,b)=M(b;a,b)-M(a;a,b),\qquad
 M(t;a,b)=\operatorname{Str}(\iota_f K_t\iota_Y P+
                            \iota_f P\iota_Y K_t).
$$
Here $W(a,b)$ uses equal intervals and $\bar D f,Y$.
Take $b=\infty$ first and then subtract the smooth tail
$[L,\infty]$ at the lower heat mark. Against this tail the
mark tends to $\partial$ on smooth joint tests. Its contribution
is zero because both the smooth line and its first derivative
vanish on the diagonal. At a fixed smooth mark the single
propagator converges distributionally by the heat construction.
We obtain
$$
 M(L;0,L)=W(0,L)-W_*\longrightarrow -W_* .
$$
The summands agree separately by Serre transposition. In the
bundle pairing the transposes are $P^*=P$, $K_t^*=K_t$ by the
closed line identities, and $\iota_f^*=-\iota_f$,
$\iota_Y^*=-\iota_Y$ by the alternating determinant. The supertrace
of the even composition changes sign under transpose because
complementary degrees add to three. The two odd factors $P$ and
$\iota_Y$ give the other minus. This argument applies first at
positive cutoffs and then by passage to the limit.

A closed tadpole, unmarked or marked, vanishes even before testing
against the vertex. The two kernels have nonzero central
phase at coincidence, including separately in every isotypic
summand. This also follows for $P$ from (2).

## A joint local primitive

We now use (1) for the combined sphere and disk pairs. Set
$$
 \kappa_*=-\frac{i}{4\pi^3},\qquad
 T(f,Y)=\kappa_*\int \partial(D f)\wedge(DY)\wedge\omega^2 .
$$
This equals $-E(f,Y)/6$. In an affine projective chart let
$p=\partial\log(1+|z|^2)$ and take
$p_0=\partial\log Z_0$ in the local homogeneous frame. Then
$$
 \alpha_0=2(p_0-p),\qquad
 \Theta_0=\tfrac{i}{4}\alpha_0\wedge\omega,\qquad
 \bar\partial\Theta_0=\omega^2 .
$$
The choice $p_0$ fixes a reference for further terms. The formulas
also work with $p_0=\tfrac12\partial\log F$. For a vector-valued
antiholomorphic form $Y$ write
$$
 \begin{aligned}
 H_{il}(Y)&=\nabla_i\partial_l(DY)\\
 &=\partial_i\partial_l\partial_k Y^k+
 p_i\partial_l\partial_kY^k+p_l\partial_i\partial_kY^k
                  -4p_k\partial_i\partial_lY^k,\\
 H^\circ &=\tfrac13 H|_{p=p_0}+\tfrac23 H .
 \end{aligned}                                                         \tag{6}
$$
Indeed $DY=\partial_kY^k-4p_kY^k$,
$\Gamma^k_{ij}=-\delta_i^kp_j-\delta_j^kp_i$ and
$\partial_i p_j=-p_i p_j$. Expanding cancels all quadratic
and cubic terms. Substitution in (6) is **after** this
expansion. It is tensorial since the identity for $H$ under a
projective coordinate change holds as a polynomial identity
in $p$ with the affine transformation law of the connection
on $\mathcal O(-1)$. One can vary the positive Hermitian
form defining the metric, attaining an open set of values of
$p$ at a fixed point, or regard $\bar z$ as independent.
Both $p$ and $p_0$ have the same inhomogeneous transformation
law. Holomorphic derivatives in (6) act on the coefficients,
preserving the antiholomorphic factors.

For ordinary inputs $X,Y$ of antiholomorphic degrees $r,2-r$
form the bilinear expression
$$
 S(X,Y)=\kappa_*\int X^i\wedge dz_l\wedge\Theta_0
                          \wedge H^\circ_{il}(Y),\qquad
 J(X,Y)=\frac{(-1)^r}{2}
       \left[S(X,Y)+(-1)^{(r-1)(1-r)}S(Y,X)\right].                 \tag{7}
$$
Thus $J$ is shifted symmetric. Every term is regular when
$X,Y$ are physical vectors divisible by $F^2$. There are at
most two simple pole factors from $\Theta_0$ and $H^\circ$,
both absorbed by the undifferentiated $F^2$. This also holds
for $F=Z_0 Z_1$ at the intersection, and after scalar
multiplication. In particular this primitive vanishes on setting
$p=p_0$.

Here is the local identity for holomorphic vector germs $v$,
in ordinary exterior notation,
$$
 \sum_l\bar\partial(\Theta_0\wedge H^\circ_{il}(v))\wedge dz_l
        =\sum_l\omega^2 H_{il}(v)\wedge dz_l .                        \tag{8}
$$
Write $H=H_0+H_1$ in degrees zero and one in $p-p_0$.
The key contraction is
$\sum_l\partial H_{il}/\partial p_l=0$ by $1+3-4=0$.
Since $\bar\partial(p_l-(p_0)_l)=g_{l\bar j}d\bar z_j$ on
the complement of the divisors, this says
$\sum_l\omega^2\wedge\bar\partial H_{il}\wedge dz_l=0$.
In this identity replace any one antiholomorphic generator
$g_{l\bar j}d\bar z_j$ by $p_l-(p_0)_l$, by the odd
contraction rule. It kills the holomorphic generators and sends
$\omega$ to $\Theta_0$. It gives
$$
 \sum_l(2\Theta_0\wedge\bar\partial H_{il}
                       +\omega^2 H_{1,il})\wedge dz_l=0 .
$$
This proves (8) with the indicated factor $2/3$.

Integrating by parts twice gives
$$
       T(f,Y)=\kappa_*\int f^i dz_l\wedge\omega^2 H_{il}(Y).
$$
First use $\partial\omega=0$, then the divergence identity
with parallel metric volume and contraction. On interchanging
the ordinary inputs this normalized expression is symmetric
for degrees $0,1$. The minus from the same integrations cancels
the minus from moving the one-form across $dz_l$. Apply (8) to the
coefficient operator and use the exterior product rule on $Y$.
It follows that
$$
 \begin{aligned}
 S(\bar D f,Y)+S(f,\bar D Y)&=T(f,Y),\\
 S(Y,\bar D f)-S(\bar D Y,f)&=T(f,Y),\\
 J(\bar D f,Y)-J(f,\bar D Y)&=-T(f,Y).                               \tag{9}
 \end{aligned}
$$
For example the second line follows by differentiating
$Y^i\wedge dz_l\wedge\Theta_0 H^\circ_{il}(f)$ and using
symmetry of the normalized expression. The sign in (9) is
the one for the shifted differential.

## Action and scope

Let $W_{\rm tot}$ be the unmarked sum of traces in (1) on
arbitrary inputs, taking zero on degree splits $(0,2),(2,0)$.
Use the same symbol with an interval to indicate both lines
and a star subscript for the full interval. On equal total
inputs the degree-zero pure two-vector action at length $L$ is
$$
             \boxed{\displaystyle\frac{\lambda^2}{4}
                   \big[J(U,U)+W_{\rm tot}(0,L)(U,U)\big].}          \tag{10}
$$
The first term is precisely the initial value. For (7) and (10)
the polarization of ordinary degree slots uses shifted symmetry,
then extension by the auxiliary coefficients as in the
[gauge Ward identity](ward_pair.md). As there the two parallel
lines have divisor four. Both multipliers occur twice, and the
unshifted trace uses even minus odd exterior degree. The two
signs from the shifted loop and cycling one odd line cancel.
Marking one of the two edges changes the equal-input divisor
to two and gives the positive $m=2$ sign in the
[ordered convention](gauge_ward.md#from-a-marked-supertrace-to-an-action-coefficient).
Equivalently for an auxiliary odd coefficient $\epsilon$ on
the left, the free variation on $\epsilon f+Y$ has term
$-\epsilon\bar D f$. The coefficient of $\epsilon$ in the
variation of the full trace in (10) is thus
$-\lambda^2 T(f,Y)/2$, equal to that of the small-length
marked sum with this divisor. Equation (9) cancels it.

For the inventory, a degree-zero pure closed loop of leading
spheres has two vertices at this arity. A degree-zero open
loop without external open inputs consists here of two disks
or a disk tadpole joined to a sphere. Indeed every gauge cubic
would supply excess open flags over the cycle count. Closed
and open tadpoles in these diagrams vanish by the preceding
argument and the [one-vector tadpole tests](one_eta.md#which-terms-remain).
A tree on two corrected spheres as in the
[mixed construction](mixed_ward.md) needs at least four external
two-forms. Likewise a tree attaching to (10) would increase
the closed count. A single corrected sphere cannot occur in a
degree-zero pure closed loop. All scalars are spectators at
the vertices, precisely absorbed in $U=GV$. The order-zero
equations with zero or one pure two-form have zero insertions.
In particular no scalar substitution enters (9) from below.

At infinity (10) is free-closed modulo three or more two-form
inputs by (9). It has an extension to an unrestricted
free-closed datum. With scalars retained, first use just the
Dolbeault homotopy on the two two-form slots. The double harmonic
term vanishes because each possible harmonic slot has bidegree
$(2,2)$, while total antiholomorphic degree is two. Thus the
displayed cocycle is a Dolbeault differential on this quotient.
Extend a primitive by zero and take its full free differential.
The extra scalar replacement increases the two-form count.
Together with the mixed data and the negative-degree terms
one can therefore apply the same inverse transport. No higher
pure closed coefficient is fixed by this argument. Explicitly
at this arity the subtraction of the omitted double forward
graph at infinity gives $W_{\rm tot}(0,L)-W_{{\rm tot},*}$
as in the [gauge computation](ward_pair.md#matching-the-quadratic-gauge-sector).
Adding the new datum gives (10).

## A nonzero spectral test

Let $p_i=|Z_i|^2/\sum |Z_j|^2$, and let $f$ be $(p_0p_1)^2$
times the projective vector field induced by
$\operatorname{diag}(1,-1,0,0)$. Here $p_i$ denote real
coordinate ratios, unrelated to the connection in (6). This
is a smooth physical vector divisible by $F^2$. With
$U=U'=\bar D f$, the **closed** trace alone gives
$$
 \begin{aligned}
 C(x)&=(3176 x^3-1602x^2+2636x-178)/23648625,\\
 W_*&=32/135135,\\
 [e^{-16L}]W(L,\infty)&=2/33075,\qquad
 [e^{-16L}]W(0,L)=18454/15049125 .
 \end{aligned}
$$
For a unit pair of columns $Z,Y$ the first-first component is
$2p_0p_1(p_1 Z_0\bar Y_0+p_0 Z_1\bar Y_1)
                (Z_0\bar Y_0-Z_1\bar Y_1)$.
Use the rotated pair $cZ+sY,cY-sZ$ for the second copy.
The [exact calculation](closed_pair.py) averages these by
the conditional spherical moments in the
[gauge calculation](ward_pair.md#crossed-coefficients-by-a-second-integration).
It independently checks (5) using
$D f=-8(p_0-p_1)(p_0p_1)^2$ and
$E(f,\bar D f)=\int (|\bar D D f|^2-4(D f)^2)\,d\nu$,
since $D\bar D f=\bar D D f+4 g_{k\bar j}f^k d\bar z_j$.
The [receipt](closed_pair.json) also checks 55 interlacing
channels and normalizations, (6), and the exponential
coefficients through exponent 90. The three entries for each
exponent refer to the double tail, the mixed full and tail
lines, and the forward bubble. For the marked sum on $f,\bar D f$
the last entries are unchanged and the constant is removed.

~~~sh
python3 -B closed_pair.py | cmp - closed_pair.json
~~~
