# The first two transverse Wilson couplings

Take the two lines of [Ashwinkumar, §3.1](https://arxiv.org/abs/2408.15732)
at $w=0,\tilde w$, both at $z=0$, with $\tilde w\ne0$.
Use the [five-dimensional heat kernel and defining trace](../../../notes/5d-cs-all-orders/sections/setting.tex)
with $z_1=z,z_2=w$, so that the Moyal commutator is $[z,w]=e$.
The time coordinate orders the Wilson insertions, later times on
the left. Each line couples linearly to the jets
$\partial_z^m\partial_w^n A_t/(m!n!)$ as in (2.13).
Use the unmarked propagator and the polarized cubic interactions.
Keep one external field $X z^l dt$ with a time test, where $X$ is
a colour matrix. The coefficient below multiplies the integral of
that time test. Only the part touching both lines is computed.

## Transverse selection

Rotate $z$ alone. Each bulk edge has weight $-1$, each volume
$dz\wedge dw$ has weight $+1$, each $\partial_z$ has weight $-1$.
This is true with independent finite heat cutoffs. In particular,
with $E$ propagators including line edges and $V$ bulk vertices,
$$
 l=E-V+\sum_{\substack{v\\\mathrm{bulk\ vertices}}}d_v
       +\sum_{\substack{s\\\mathrm{line\ insertions}}}m_s .         \tag{1}
$$
Here $d_v$ is the holomorphic bidegree $(d_v,d_v)$ index of
the cubic. Rotation also applies when a derivative hits the test.
Time ordering has zero weight. A heat kernel replacing a propagator
has the same rotational weight. Equation (1) alone does not fix
the form degree of a marked integral.

A connected bulk graph with $L$ line insertions, treated as leaves,
has internal cycle number $E-L-V+1$. Thus $E-V\ge L-1$.
Any separate component with line insertions and no external field
has $E-V=(V+L)/2>0$, from cubic valency. This includes a direct
line-to-line edge, also zero by pullback. Such a component
vanishes even in a joint time ordering. Vacuum components drop out
of the normalized product. With the external field attached
directly to a line, no mixed term survives.

For the connected response, $2E=3V+L-1$. Hence the complete list
at $l\le2$ is

| $l$ | $E-V$ | $V$ | $L$ | Additional derivatives in $z$ |
|---:|---:|---:|---:|---|
| 0 | | | | no mixed graph |
| 1 | 1 | 1 | 2 | none |
| 2 | 1 | 1 | 2 | one at a line or in the vertex |
| 2 | 2 | 2 | 3 | none |
| 2 | 2 | 3 | 2 | none, graph vanishes |

The last graph has a self-edge, a double edge or a triangle.
A self-edge pulls back to zero. The other products vanish in the
full differential form kernel. A double edge puts four forms in
three relative directions. On a triangle the six forms would be
top degree in six relative directions, but every factor
annihilates the same vector. In coordinates on the two relative
copies it has components $(t,2\bar z,2\bar w)$ on each copy.
Away from their common origin it is nonzero. At the origin use
continuity at positive cutoffs. In particular no assumption on
the vanishing of longer cycles enters the one-loop exactness at
$l=1$. For higher $l$ the first two short-cycle identities alone
would be insufficient.

The counting is for these Wilson sources and the holomorphic cubic
bulk sector. A separate line contact or a change of line generators
would have to be specified to change the dictionary. In the homogeneous
commutative quantization the total loop order is
$E-V+\sum_{\mathrm{bulk\ vertices}\ v}d_v$. In a Laurent expansion
at fixed nonzero $e$ a cubic of low bidegree can itself have many
loop coefficients. Equation (1) still counts its derivatives.

## Normalization and a single vertex

The scalar heat kernel relative to $dz\wedge dw$ is
$\exp(-r^2/(4s))/(4(4\pi s)^{5/2})$ at time $s$, where
$r^2=t^2+|w|^2+|z|^2$. Integrating its gauge-fixing derivative gives
$$
 P=\frac{3}{32\pi^2 r^5}
 (t\,d\bar z\wedge d\bar w+2\bar z\,d\bar w\wedge dt+
                         2\bar w\,dt\wedge d\bar z).
$$
Indeed the integrated scalar is $1/(32\pi^2 r^3)$.
Exchanging the two coordinates changes the sign of the propagator
and the volume. In the order $w,z$ of (2.7) the displayed propagator
there equals $-4\pi P$. The cubic rule (3.3) is
$dz\wedge dw/(4\pi)$ times the polarized Lie tensor. Consequently
the ratio of the two single-vertex integrals, in the order
of factors of (3.4), is $4\pi$ before the loop parameter.
This compares the displayed graph rules directly.

At a vertex with incoming colours $x,y$, use the cyclic order
$\operatorname{tr}(X[x,y])$. After taking the two line times
first, $dz\wedge dw\wedge d\bar z\wedge d\bar w$ integrates
as $4\,d^4x$ in the real orientation. Throughout, $d^4x$
is ordinary Lebesgue measure. The time integral on either
line uses
$$
 \int_{\mathbb R}\frac{dt}{(t^2+R^2)^{5/2}}=\frac4{3R^4}.
$$
The two endpoint factors have numerators
$\bar z\,d\bar w-\bar w\,d\bar z$ and
$\bar z\,d\bar w-(\bar w-\overline{\tilde w})\,d\bar z$,
with scalar $1/(4\pi^2 R^4)$ for the respective distance $R$.
Their wedge in the order $d\bar z,d\bar w$ gives
$-\overline{\tilde w}\bar z$. Moving the second endpoint time
past the first remaining one-form gives the other minus sign.
The spatial density on the output time component is
$$
 \frac{\hbar}{4\pi^4}\,
 \frac{\overline{\tilde w}\bar z\,d^4x}
 {(|w|^2+|z|^2)^2(|w-\tilde w|^2+|z|^2)^2}.                       \tag{2}
$$
The cubic $1/3!$ cancels the permutations of the three flags.
The comparison with the algebra will use
$\epsilon_1=\hbar/(4\pi^2)$, the coefficient computed below.
In (3.5) the same coefficient is $\hbar_{\text{(3.5)}}/\pi$.

Give the first and second endpoints formal **holomorphic** displacements
$(\zeta,u)$ and $(\eta,v)$ in $(z,w)$, leaving the barred
coordinates fixed. Taylor coefficients implement the factorials
in (2.13). In (2) write each $R^{-4}$ as
$\int_0^\infty s\exp(-sR^2)\,ds$. With the two precisions
$(1-p)S,pS$, the external $z$ has mean $(1-p)\zeta+p\eta$
and covariance $1/S$ with $\bar z$. The barred mean is zero.
The spatial Gaussian contributes $\pi^2/S^2$. After the Wick
pair the remaining measure is $p(1-p)\,dS\,dp$. Therefore the
single-vertex scalar for $l\ge1$ is
$$
 \begin{aligned}
 &\epsilon_1\overline{\tilde w}
 \int_0^1\!dp\int_0^\infty\!d\lambda\,
 e^{-\lambda\overline{\tilde w}(\tilde w+v-u)}
 l((1-p)\zeta+p\eta)^{l-1}\\
 &\qquad=\frac{\epsilon_1}{\tilde w+v-u}
 \sum_{\substack{r+s=l-1\\\mathrm{transverse\ jets}}}
 \zeta^r\eta^s,\qquad \lambda=p(1-p)S .                            \tag{3}
 \end{aligned}
$$
In particular the first jet gives
$\epsilon_1(-1)^n\binom{m+n}{m}/\tilde w^{m+n+1}$ on $u^m v^n$.
The second gives the same coefficient on each placement of one
transverse derivative.

For a cubic with determinant $[p_1p_2]^d$ put both momenta on the
incoming flags by momentum conservation. Each derivative at the
bulk point is minus an endpoint derivative. The determinant acts as
$(\partial_\zeta\partial_v-\partial_u\partial_\eta)^d$.
For $l>d$ the result of acting on (3) is
$$
 \frac{(-1)^d d!\,\epsilon_1\,l!}
      {(l-d)!(\tilde w+v-u)^{d+1}}
 \sum_{\substack{r+s=l-d-1\\\mathrm{transverse\ jets}}}\zeta^r\eta^s .
                                                                    \tag{4}
$$
For $l\le d$ it is zero. This follows by differentiating the
integral in $p$. Each determinant differentiates the mean once with
$\partial_\zeta+\partial_\eta$. In particular the derivative cubic
at $l=2$ multiplies its symmetric colour tensor by
$-2\epsilon_1/(\tilde w+v-u)^2$.

## Two ordered vertices

Write the child position as $(w,z)$ and the output position as
$(w',z')$. The child has two leaves, one on each line. Two leaves
on the same line have proportional forms at every pair of heat
times, including arbitrary $w$ derivatives. Take the outer leaf
on the first line. Denote its displacement by $u'$.

At the child only the time slot is left by the two line forms.
It produces the time current (2), now paired with the propagator
to the output. In the exterior product take the two child endpoint
times, the child volume, the outer endpoint time, then the output
volume. Collecting the three endpoint times first instead requires
one minus sign from the odd child volume.
The two bulk-vertex labelings cancel $1/2!$ and
all flags are distinguished. Use the order
$\operatorname{tr}(X[[x,y],x'])$ for child colours $x,y$ and
outer colour $x'$. The second determinant is
$-\bar w\bar z'+\bar w'\bar z$. The numerator of the product
including the test is
$$
 \overline{\tilde w}\,(z')^2\bar z
       (-\bar w\bar z'+\bar w'\bar z).                            \tag{5}
$$
There is no time numerator on any edge. Reflecting all integration
times about the external time exchanges the two Wilson orders
without changing any scalar integrand. Each gets exactly one half.
For the sum over orders use the symmetrized product on the
repeated line. This is valid for each choice of the two jet indices,
including equal indices.

Use the [grounded Gaussian](../README.md) with positive precisions
$\alpha,\beta,\gamma,\delta$ from the first leaf to the child, the
second leaf to the child, the child to the output, and the last
leaf to the output. Its determinant and inverse are
$$
 D=(\alpha+\beta)(\gamma+\delta)+\gamma\delta,\qquad
 \frac1D\begin{pmatrix}\gamma+\delta&\gamma\\
                         \gamma&\alpha+\beta+\gamma\end{pmatrix}.
$$
The inverse gives the covariances in either complex coordinate.
For $\bar w,\bar w'$ the means are its first column times
$\beta\overline{\tilde w}$. The mean of (5) is thus
$$
 \frac{2\beta\overline{\tilde w}^{\,2}}{D^3}
 \left[-(\gamma+\delta)\gamma(\alpha+\beta+\gamma)+\gamma^3\right]
 =-\frac{2\gamma\beta\overline{\tilde w}^{\,2}}{D^2}.
$$
The two spatial integrations give $\pi^4/D^2$ before the exponential.
Set
$$
 \rho=\frac{\gamma}{\gamma+\delta},\quad
 \sigma=\frac{\gamma\delta}{\gamma+\delta},\quad
 \theta=\frac{\alpha}{\alpha+\sigma},\quad
 p=\frac{\beta}{\alpha+\sigma+\beta},\quad
 \lambda=\beta(1-p).
$$
Then
$$
 \frac{2\alpha\beta^2\gamma^2\delta}{D^4}
 d\alpha\,d\beta\,d\gamma\,d\delta
 =2\rho\theta\lambda\,d\rho\,d\theta\,dp\,d\lambda
$$
as positive measures. The three fractions are independent in
$(0,1)$, and $\lambda>0$. The exponential is
$\exp[-\lambda\overline{\tilde w}(\tilde w+v-\theta u-(1-\theta)u')]$.
Doing the scale and the two elementary integrations gives
$$
 -\epsilon_1^2\int_0^1
 \frac{\theta\,d\theta}{(\tilde w+v-\theta u-(1-\theta)u')^2}.        \tag{6}
$$
For the coefficient of $u^i(u')^j v^k$ use the beta integral
$\int_0^1\theta^{i+1}(1-\theta)^j\,d\theta=(i+1)!j!/(i+j+2)!$.
This yields
$$
 -\frac{\epsilon_1^2(-1)^k}{\tilde w^{i+j+k+2}}
 \binom{i+j+k+1}{k}\frac{i+1}{i+j+2}.                              \tag{7}
$$
Putting the last leaf on the second line gives the exchanged
formula, swapping the two lines and sending $\tilde w$ to $-\tilde w$.
The test $z^2$ is unchanged by the $w$ translation.

Here the jet integrals use the **heat prescription**. At finite
cutoffs perform the spatial moments before removing the windows.
Each window is a restriction on the corresponding edge precision.
For (6) after extraction the absolute moment integrand is a constant
times
$$
 \rho\,\theta^{i+1}(1-\theta)^j
 \lambda^{i+j+k+1}e^{-\lambda|\tilde w|^2}.
$$
This is integrable on the full product. In (3) the scale power
for the $w$ jets is $m+n$. Additional determinants in (4)
only add nonnegative powers and bounded factors in $p$. These
bounds prove existence and cutoff independence under the stated
prescription. Taking absolute values before the spatial moments
would fail already for a derivative of the tree at a repeated
endpoint.

[Comparison with the coproduct](coproduct.md) ·
[Gaussian and time-order checks](kernels.py) · [replay](kernels.log).
