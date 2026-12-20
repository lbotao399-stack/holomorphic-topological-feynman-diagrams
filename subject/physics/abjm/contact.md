# Relative arrow charge from the massive IIA vector

**[P+C]** In the AJTZ two-derivative dictionary and the
electric boundary frame specified below, the [bulk Maxwell
mode](vector.md) gives the same charge susceptibility as the
[continued matrix branch](response.md). Its magnetic period
also gives the phase in the Page frame. The direct arrow tilt
and the topological source differ by a calculable local term.

## Charge and kinetic term

Use unscaled ranks $N,N$, levels $(k+h,-k)$ and the
[unshifted periods](free_energy.md) $n_0=h>0,n_2=k,n_4=0,n_6=N$.
Take the crossover with $h$ fixed and $k/N^{1/3}$ tending
to a finite positive value. Retain the leading homogeneous
terms. Replacing $k$ by $k+h$ in a product changes that product
by a relative $h/k$ in the factors below.

The relative tilt $v$ of [the paired determinant](response.md)
has charge $-1/2$ on $A$, $+1/2$ on $B$. The first-node
electric charges are $+1,-1$ respectively. For a gauge-invariant
monopole of topological charges $T_1,T_2$, the two Gauss laws
therefore give

$$
 Q_v=\frac{k+h}{2}T_1=\frac{k}{2}T_2 .
$$

The net bare matter charge vanishes by pairing opposite arrows.
In the [wrapped charge basis](page.md) this monopole has
$T_1-T_2$ units of D2 and $T_1$ units of D0 charge.
For $g=\gcd(k,h)$, $(T_1,T_2)=(k/g,(k+h)/g)$ corresponds
to $-h/g$ D2 and $k/g$ D0 units. The [mode](vector.md)
has zero Page zero-form, hence the D0 coupling vanishes.
The required D2 coupling is $-k(k+h)/(2h)$, whose leading
term is $-k^2/(2h)$. This charge-lattice calculation does
not require a [smooth static representative](massive.md).

Multiply the mode of (2) in [the bulk calculation](vector.md)
by a real amplitude $d$. With $\alpha=g_s\sqrt{1+p^2}$,
$p=\psi_1<0$, $s=p^2/3$, its physical degree-four Page
perturbation has coefficient $L^3d/\alpha$ on $f\Omega_2$
in the electric period. The Wess–Zumino charge of a D2 gives

$$
 \frac{L^3 d}{(2\pi)^2 l_s^3\alpha}\,8\pi
 =-\frac{k^2}{2h},\qquad
 d=\frac{1-s}{2p}.
$$

For the second equality use [the period relations](periods.md)
$h=-p/(\alpha l)$ and
$l^4=p^2 k^2/(16\pi^2 h^2(1-s))$ with $l=L/(2\pi l_s)$.

In four dimensions let $1/g_4^2$ be the coefficient in front
of $-f\wedge *_4 f/2$. The stress tensor of
$a f+b *_4 f$ is $(a^2+b^2)$ times that of $f$ for real
coefficients $a,b$. The external warp cancels on two-forms.
The ten-dimensional normalization and the [norm integral](vector.md)
therefore give

$$
 \frac1{g_4^2}=
 \frac{(L/l_s)^8 d^2}{(2\pi)^7\alpha^2}
 \frac{512\pi^3p^2}{3(1+p^2)} .
$$

For Dirichlet data the transverse Euclidean Maxwell solution
of momentum $q$ decays as $e^{-|q|z}$ at Poincaré depth $z$.
The quadratic boundary kernel is $|q|/g_4^2$ on transverse
sources. In [Closset et al. (1.8)](https://arxiv.org/abs/1205.4142)
the separated-point coefficient is $\tau_{vv}$. Fourier
transformation of $1/|x|^2$ gives $2\pi^2/|q|$ and the two
derivatives give the transverse kernel of magnitude
$\tau_{vv}|q|/8$. Thus $\tau_{vv}=8/g_4^2$.
Using their (1.7) and the [sphere Einstein term](free_energy.md),

$$
 \boxed{\displaystyle
 \frac{\pi^2\tau_{vv}}{2 F_{\rm grav}}
 =\frac{4\pi^2}{g_4^2 F_{\rm grav}}
 =\frac{10(1-s)^2}{(1+3s)(5-s)} .}
 \tag{1}
$$

This equals the negative real Hessian divided by the real
free energy in [the matrix calculation](response.md).

## Magnetic response

Use the zero-flux D4 as the classical magnetic complement
in the unshifted $n_4=0$ frame. The closed two-form $\beta$
of AJTZ (5.21) has period $-k/h$ in string units. Changing
from $B_0=F_2/F_0$ to $B_0+\beta$ leaves $\Omega_2$ unchanged
and changes $\Omega_4$ by $-(\beta/L^2)\Omega_2$. Let $\Pi$
be the resulting dimensionless four-cycle period. Then

$$
 \Pi=4\pi^2 i\frac{8(2(ip)^2+3ip+3)}{3ip(1+ip)}
        -8\pi\frac{4\pi\sqrt{1-s}}{p},
 \qquad
 \frac{\operatorname{Re}\Pi}{\operatorname{Im}\Pi}
 =\frac{3+p^2-3\sqrt{1-s}(1+p^2)}{2p^3}.
 \tag{2}
$$

Indeed $\int\beta/L^2=-k/(h l^2)=4\pi\sqrt{1-s}/p$.
The product of the D2 electric coefficient and the D4
coefficient on $*_4 f$ is

$$
 \frac{8\pi L^3d}{(2\pi)^2 l_s^3\alpha}
 \frac{L^5d\,\operatorname{Im}\Pi}{(2\pi)^4 l_s^5\alpha}
 =\frac{2\pi}{g_4^2}.
$$

Thus the magnetic displacement in this frame is proportional
to $*_4 f+t f$ with $t=\operatorname{Re}\Pi/\operatorname{Im}\Pi$.
The Lorentzian action is $-\int(f *_4 f+t f f)/(2g_4^2)$
in this orientation. Its Euclidean boundary term is
$i t\int A\,dA/(2g_4^2)$ for $f=dA$. By
[Closset et al. (2.8), (4.8)](https://arxiv.org/abs/1205.4142)
this gives the complex response
$4\pi^2(1-it)/g_4^2$. The imaginary term is frame dependent.
The half-unit D4 flux in [the shifted lattice](page.md)
changes the real magnetic period by a term of order $1/l^2$
in these dimensionless units. We keep only the classical
leading term.

## Removing the arrow source

In the paired integral at $w=0$ the matter difference is
$\lambda_i-\widetilde\lambda_j-i\pi v$. To turn this into a
pure Fayet–Iliopoulos source change the eigenvalues to

$$
 \lambda_i=\lambda_i'-i\pi v\,\frac{k}{h},\qquad
 \widetilde\lambda_i=\widetilde\lambda_i'
                     -i\pi v\,\frac{k+h}{h}.
$$

The two shifts differ by $i\pi v$, preserving both Vandermondes.
The exact change in the Chern–Simons exponent is

$$
 \frac{v k(k+h)}{2h}
 \sum_{\substack{1\le j\le N\\\mathrm{colours}}}
       (\lambda_j'-\widetilde\lambda_j')
 +\frac{i\pi N k(k+h)}{4h}v^2 .
 \tag{3}
$$

This is a source identity near zero, with the translated
contours. With Gaussian regulation one can move the contours
back together for $|v|<1$ since only the relative displacement
enters the matter poles. Include the shifted regulator in
that manipulation. The displayed contact is the contribution
of the Chern–Simons action itself.

For the comparison at leading order let $Y>k$ solve
$4Y^3-3k^2Y=k^3+3h^2N$ and $A_*=\sqrt{3(Y^2-k^2)}$.
The [continued negative Hessian](response.md) in unscaled
variables is

$$
 J_{vv}=\frac{k^2 z_*^3}{12\pi^2}
       \left(1+\frac{3k}{Y-i A_*}\right),\qquad
 z_*=\frac{\pi}{h}(A_*+i(Y-k)).
$$

Substitute $p=-A_*/Y$ and $\sqrt{1-s}=k/Y$ in (2).
Separating the two parts gives

$$
\begin{aligned}
 \operatorname{Re}J_{vv}
  &=\frac{\pi k^4 A_*(Y^2-k^2)}{h^3(4Y^2-3k^2)}
   =\frac{4\pi^2}{g_4^2},\\
 \operatorname{Im}J_{vv}+t\operatorname{Re}J_{vv}
  &=\frac{\pi k^2(Y-k)(2Y+k)^2}{6h^3}
   =\frac{\pi N k^2}{2h}.
\end{aligned}
$$

The last term is precisely the leading second derivative of
the constant phase in (3). In the same Page and source frame,

$$
 \boxed{\displaystyle
 J_{vv}-\frac{i\pi N k^2}{2h}
       =\frac{4\pi^2}{g_4^2}(1-it).}
$$

Both equalities compare leading homogeneous functions. The
bulk computation uses a linearized solution with electric
boundary conditions. The matrix side uses the analytic
continuation of [the positive gas](fermi.md). Dominance and
exchange of the physical rank limit with the two charge
derivatives remain separate questions.

Run `python subject/physics/abjm/vector.py` with SymPy.
[Replay](vector.py) · [Results](vector.log)
