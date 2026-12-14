# Four powers of cancellation in the open edge

This gives uniform estimates for [open polygons](polygons_uv.md),
including differentiated lines on partial diagonals. We work in
the affine holomorphic frames $[1:z],[1:w]$ for the line
$\mathcal O(-2)$ and use the exterior bases $d\bar z,d\bar w$.
Scalar integration is still relative to probability volume.
Keep the endpoint variables of the [radial calculation](radial.md)
implicit. Put
$$
 N_z=1+|z|^2,\quad C=1+\bar z\cdot w,\quad x=\frac{|C|^2}{N_zN_w},
 \quad Q_b=x^{b/2} B_b,\quad R=\frac C{N_w\sqrt x}.
$$
Here $R$ is a scalar. For nonorthogonal lines the degrees
$q+1\to q$ of the kernel, in the order $q=0,1,2$, are exactly
$$
 \boxed{\displaystyle
   P(z,w)=-\left(\frac{N_w}{N_z}\right)^2
            (R Q_1,\ Q_0,\ R^{-1}Q_1)_q\,\iota_{\bar w-\bar z}.}          \tag{1}
$$
The contraction on the right uses **the same affine components**
for input and output. No further matrix identifying transverse
frames occurs. In particular pure holomorphic derivatives of
arbitrary order at either end still have the identical contraction.

To verify (1) use unit columns $\alpha(1,z),\beta(1,w)$ of
overlap $\sqrt x$ real positive, so $\alpha=N_z^{-1/2}$ and
$\alpha/\beta=C/(N_z\sqrt x)$. In the moving frame at the input
the first holomorphic tangent in affine coordinates is
$(\alpha/\beta)(w-z)/\sqrt{1-x}$. A transverse unit column
$(h_0,h)$ common to the frames gives tangents
$(h-zh_0)/\alpha$ and $(h-wh_0)/\beta$ in the two charts.
Modulo $w-z$ their ratio, input over output, is $\alpha/\beta$.
A contracted form vanishes on that direction, so on the remaining
$q$ places exactly this ratio enters after complex conjugation.
The kernel also vanishes on the first output direction. Including
the line factors gives a multiplier
$(\alpha/\beta)^2(\bar\alpha/\bar\beta)^{q+1}$ on the radial
$-Q_b$, which simplifies to (1).

## The two scalar heat equations

Uniformly over all $0<A<B\le\infty$, near $x=1$ we have
for every nonnegative $j$
$$
 \begin{aligned}
 |\partial_x^j Q_b|&\le C_j (1-x)^{-3-j},\\
 |\partial_x^j(Q_1-Q_0)|&\le C_j (1-x)^{-1-j}.                           \tag{2}
 \end{aligned}
$$
All kernel derivatives converge off coincidence as the endpoints
converge, including when they both go to zero. The last assertion
includes orthogonal lines.

Write $K_b=-\partial_t Q_b(x;t,\infty)$, so $Q_b$ is its
integral over the interval. Before multiplication by $x^{b/2}$
the Jacobi series for $K_b$ solves the heat equation with generator
$$
 \mathcal L_b=2x(1-x)\partial_x^2
     +2\big(b+1-(b+5)x\big)\partial_x-8-4b.
$$
Indeed the polynomial part follows from Rodrigues' identity,
and the eigenvalues are $-\nu_b(m)$. The initial functional
with respect to $w_b=x^b(1-x)^3$ is twice evaluation at $1$,
since $\nu_b(m)v_b(m)h_{b,m}=2J_{b,m}(1)$ for the squared
norms in the radial calculation. These moment identities will
suffice to justify the short-time expansion.

Conjugating by $x^{b/2}$ and changing to $x=\cos^2 r$ gives
$$
 L_b=\tfrac12\partial_r^2+\tfrac12(7\cot r-\tan r)\partial_r
                      -8-\tfrac b2\tan^2 r .
$$
Thus the two potentials first differ **quadratically** in $r$.
Take a smooth cutoff $\chi$ equal to one near zero, supported
in $0\le r<\pi/4$. For a large integer $M$ form
$$
 Z_b(t,r)=\chi(r)t^{-4} e^{-r^2/(2t)}
                  \sum_{i=0}^{M} t^i U_{b,i}(r)
$$
with coefficients
$$
 \begin{aligned}
 U_{b,0}(r)&=\frac1{48}\left(\frac{r^7}{\sin^7r\cos r}\right)^{1/2},\\
 U_{b,i}(r)&=U_{b,0}(r)\int_0^1 v^{i-1}
                \frac{(L_b U_{b,i-1})(vr)}{U_{b,0}(vr)}\,dv
                  \qquad(i\ge1).
 \end{aligned}                                                         \tag{3}
$$
They are smooth and even at zero. The common first coefficient
has normalization $1/48$ because
$2\int_0^\infty y^7 e^{-y^2/2}dy=96$ and
$w_0|dx|=2\sin^7 r\cos r\,dr$. Substitution into
$\partial_t-L_b$ gives the transport operator
$r\partial_r+i+\tfrac r2(7\cot r-\tan r)-7/2$
on the $i$th coefficient. Equations (3) solve the resulting
recurrences. In particular $U_{1,1}-U_{0,1}=O(r^2)$.

### Remainder with arbitrary derivatives

For clarity, return to the unconjugated variable on $[0,1]$,
and set $Y_b=x^{-b/2} Z_b$, zero where the cutoff vanishes.
For $0<t\le1$ each derivative of order $j$ in $x$ of
$E_b=(\partial_t-\mathcal L_b)Y_b$ is bounded by
$C_{M,j} t^{M-4-j}$. This uses smoothness of $r^2$ in $x$
near $1$, the recurrence cancelling all but the last term,
and exponential decay at every cutoff derivative. Also
$\int w_b Y_b J_{b,m}\to 2 J_{b,m}(1)$ by rescaling
$r=\sqrt t\,y$.

Here are bounds proving that these residual estimates control
the actual kernel. A polynomial of degree $m$ on $[0,1]$
has derivative bounded in supremum by $C(m+1)^3$ times its
supremum. Expand in $\cos(k\theta)$ for
$2x-1=\cos\theta$ and use the bound twice the supremum on
each coefficient and $|\sin(k\theta)|\le k|\sin\theta|$.
Consequently on an interval of length at least $c(m+1)^{-3}$
the polynomial has magnitude at least half its maximum.
The $w_b$ mass of an interval of length $l$ is at least
$c'l^5$ by restricting to its middle half. Iterating the
derivative bound gives
$$
        \|\partial_x^j J_{b,m}\|_\infty
                 \le C_j (m+1)^{8+3j}\sqrt{h_{b,m}} .
$$
The operator $\mathcal L_b$ is symmetric for $w_b$ on smooth
functions by integration by parts with vanishing endpoint flux.
Pair $Y_b$ with a polynomial eigenfunction and solve the resulting
scalar inhomogeneous equation from its initial moment. The
coefficient of $x^{-b/2}K_b-Y_b$ on $J_{b,m}$ is
$$
 -\frac1{h_{b,m}}\int_0^t e^{-(t-u)\nu_b(m)}
                       \int_0^1 w_b E_b(u,x) J_{b,m}(x)\,dx\,du .
$$
Moving $k$ powers of $\mathcal L_b$ to the error and using
Cauchy–Schwarz bounds this by
$C\nu_b(m)^{-k} h_{b,m}^{-1/2}t^{M-3-2k}$
for $M>3+2k$. Choose $2k>9+3j$, then $M$ sufficiently large.
The series converges in the indicated derivative norm with an
arbitrarily large prescribed positive power of $t$ as error.
It represents the difference by completeness of polynomials
for the weight. In particular all derivatives of the unconjugated
density are rapidly decreasing at zero time off the cutoff
centre, even at $x=0$. For (1) there the combinations
$R Q_1=(C/N_w)B_1$ and $R^{-1}Q_1=(\bar C/N_z)B_1$
have no singular denominator. An affine chart of this type
can be chosen around any two given lines.

Finally each $x$ derivative on the Gaussian in (3) costs at most
$t^{-1}$ up to a constant. For the difference, the common term
vanishes and the term $t(U_{1,1}-U_{0,1})$ gains a second power
of $t$ after absorbing the quadratic zero into the Gaussian.
If a derivative hits that zero it uses up at most its own
$t^{-1}$ allowance. Thus for short times the two bounds on the
densities are a constant times $t^{-4-j} e^{-r^2/(4t)}$ and
$t^{-2-j} e^{-r^2/(4t)}$, respectively, plus bounded remainders.
Integration in $t$ gives (2) since $r^2$ and $1-x$ have bounded
positive ratio near coincidence. The large-time tails are
smooth by the positive [spectrum](spectrum.md). This also proves
all the stated off-diagonal convergence assertions.
