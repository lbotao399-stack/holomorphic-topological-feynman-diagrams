# Two charge responses across the crossover

**[P+C]** In [the positive Fermi gas](fermi.md) the leading
sphere free energy has a simple Hessian identity. It also
holds for the analytic continuation of that answer. Let
$\alpha_L=(w+v)/2$, $\alpha_R=(w-v)/2$ in the two hyperbolic
cosines. In the arrow order $A_1,A_2,B_1,B_2$ the trial charges
are

$$
 \left(\frac{1+w-v}{2},\frac{1-w-v}{2},
       \frac{1-w+v}{2},\frac{1+w+v}{2}\right).
$$

Thus $w$ moves both flavour doublets and $v$ moves the two
arrow orientations oppositely. Use $\mathcal F$ for the limiting
coefficient of $-\log Z_N$ after division by the factor $NR$
in [the limit theorem](fermi.md). At $w=v=0$,

$$
 \boxed{\displaystyle
   -3\partial_w^2\mathcal F+\partial_v^2\mathcal F=4\mathcal F,
 \qquad \partial_w\partial_v\mathcal F=0 .}
 \tag{1}
$$

The derivatives are taken **after** the rank limit. Already at
$N=1,h=0$ the Fresnel kernel has constant squared modulus $1/k$
and (1) of [the gas calculation](fermi.md) gives

$$
 Z_1=\frac{1}{4k\cos(\pi\alpha_L)\cos(\pi\alpha_R)} .
$$

Both negative Hessian entries of $-\log Z_1$ equal $\pi^2/2$,
so (1) is not a finite-rank identity.

## Exact phase volume for nonzero tilts

Take $\mu>0$ and the limiting scaled levels $\kappa,\lambda$
of [the operator bounds](fermi.md). For $t>0$ let $z_t$ be
the positive solution of

$$
 M(z_t)=\frac{\kappa t z_t}{2},\qquad
 M(Q)=\mu-\frac{\lambda Q^2}{4\pi}.
$$

Define the elementary integral

$$
 I(t)=\int_0^{z_t}\left(M(Q)-\frac{\kappa t Q}{2}\right)^2 dQ .
$$

At $Q>0$ the two changes of slope in the momentum integral
are $P=-\kappa Q,0$. The values of the energy less its
quadratic term at these points are
$\kappa Q(1-w+v)/2,\kappa Q(1+w+v)/2$. The three slopes
from left to right are $w-1,w,w+1$. Write $X_-,X_+$ for
the positive parts of $M(Q)$ minus these respective two
values. The three areas under the positive integrand are

$$
 \frac{X_-^2}{2(1-w)},\qquad
 \frac{X_-^2-X_+^2}{2w},\qquad
 \frac{X_+^2}{2(1+w)}.
$$

For $Q<0$ reflect both coordinates and send $w,v$ to $-w,-v$.
Integration, including the phase-space measure, gives

$$
 J(\mu,w,v)=\frac{1}{8\pi^2 w}
 \left[\frac{I(1-w+v)+I(1-w-v)}{1-w}
      -\frac{I(1+w+v)+I(1+w-v)}{1+w}\right].
 \tag{2}
$$

Use the continuous divided difference at $w=0$. This is even
in $w$ and $v$ separately. The whole open range
$|w|+|v|<1$ is covered. In particular there is an interval
between **two** distinct endpoints when the two slopes split.
Differentiating just the central part would miss its contribution.

At $\lambda=0$, $I(t)=2\mu^3/(3\kappa t)$.
At $\kappa=0$, $I(t)=8\mu^2\sqrt{4\pi\mu/\lambda}/15$.
Solving $J_\mu=1$ and taking $\mu-J$ yields

$$
\begin{aligned}
 \mathcal F|_{\lambda=0}
 &=\frac{\pi\sqrt{2\kappa}}{3}
       \sqrt{(1-(w+v)^2)(1-(w-v)^2)},\\
 \mathcal F|_{\kappa=0}
 &=\frac{3\pi}{5}\left(\frac34\right)^{2/3}
       \lambda^{1/3}(1-w^2)^{2/3}.
\end{aligned}
$$

The first formula applies directly to physical ABJM with
$R=S=\sqrt N$ and $\kappa=k$. The second is on the positive
continuation before rotating the level sum.

## The Hessian

Set $z=z_1$ in this section and put $u=\kappa+\lambda z/\pi$.
At zero tilts,

$$
\begin{aligned}
 J&=\frac{1}{2\pi^2}\int_0^z
      \left(M^2-\frac{\kappa^2 Q^2}4\right)dQ,\\
 1=J_\mu&=\frac{\mu z}{\pi^2}-\frac{\lambda z^3}{12\pi^3},
 \qquad J_{\mu\mu}=\frac{z}{\pi^2}+\frac{2M(z)}{\pi^2 u}.
\end{aligned}
$$

In particular the Legendre transform is regular.
The first derivatives of $J$ in $w,v$ vanish identically
at zero tilts for every $\mu$, so $-\mathcal F_{ww}=J_{ww}$
and $-\mathcal F_{vv}=J_{vv}$. To differentiate (2), use

$$
 \partial_t z_t=-\frac{\kappa z_t}{\kappa t+\lambda z_t/\pi},
 \qquad I''(t)=\frac{\kappa^2 z_t^3}{6},\qquad
 \frac{d^2}{dt^2}\frac{I(t)}t
   =\frac{2}{t^3}\int_0^{z_t} M^2\,dQ .
$$

With $B=\kappa^2 z^3/(12\pi^2)$ this gives

$$
\begin{aligned}
 J_{ww}&=-\frac1{6\pi^2}
     \left.\frac{d^3}{dt^3}\frac{I(t)}t\right|_{t=1}
     =2J+B(1+\kappa/u),\\
 J_{vv}&=-\frac1{2\pi^2}
     \left.\frac{d}{dt}\frac{I''(t)}t\right|_{t=1}
     =B(1+3\kappa/u).
\end{aligned}
$$

Under $\mu\mapsto c^2\mu,\kappa\mapsto c\kappa$ at fixed
$\lambda$, $J$ scales by $c^5$. At zero tilts
$\kappa J_\kappa=-B$. Euler's identity at $J_\mu=1$ gives
$2\mu=5J+B$, whence $3J_{ww}-J_{vv}=6J+2B=4(\mu-J)$.

## Real level sum as an analytic continuation

Take $R=N^{2/3}$, $S=N^{1/3}$. At physical signed levels
$(k+n_0,-k)$ the mean magnitude $k+n_0/2$ divided by $N^{1/3}$
has the same limit $\kappa$ as $k/N^{1/3}$. Continue $\lambda$
from positive real values to $-i n_0$ with $n_0>0$.
At zero tilts the endpoint equation is

$$
 6=3\kappa(z/\pi)^2+\lambda(z/\pi)^3 .
$$

The branch positive at $\lambda=0$ for $\kappa>0$ continues
along the negative imaginary axis. A double root there would
require $z/\pi=-2\kappa/\lambda$ and $\lambda^2=2\kappa^3/3$,
impossible away from zero. At positive real $\lambda$ the
positive root is simple even when the two negative roots meet.
At $\kappa=0$ use the continued cube root.

As in the [complex saddle](saddle.md), let $Y>\kappa$ satisfy
$4Y^3-3\kappa^2Y=\kappa^3+3n_0^2$ in scaled units, and
$A=\sqrt{3(Y^2-\kappa^2)}$. Then

$$
 z=\frac{\pi}{n_0}(A+i(Y-\kappa)),\quad u=Y-i A,\quad
 \mu=\frac{\pi}{n_0}(AY/2-i A^2/6).
$$

Neither $u$ nor $u+\kappa$ vanishes, so the tilted germ
also continues by the implicit function theorem. The zero-tilt
Legendre transform gives precisely the complex saddle action,
with real part $\pi A^3(4Y^2+\kappa^2)/(30n_0^3)$.

Using the [gravitational relation](free_energy.md)
$s=x_+^4=1-\kappa^2/Y^2$, the continued Hessian reads

$$
\begin{aligned}
 -\frac{\partial_w^2\operatorname{Re}\mathcal F}
        {\operatorname{Re}\mathcal F}
 &=\frac{2(15+18s-s^2)}{3(1+3s)(5-s)},\\
 -\frac{\partial_v^2\operatorname{Re}\mathcal F}
        {\operatorname{Re}\mathcal F}
 &=\frac{10(1-s)^2}{(1+3s)(5-s)} .
\end{aligned}
$$

The first runs from $2$ to $4/3$, the second from $2$ to zero.
This is a prediction for the physical tilt response conditional
on continuing the leading branch and interchanging the rank
limit with derivatives. A current two-point interpretation
also requires the physical background-current assignment.
In particular the relative arrow charge mixes with gauge and
topological charges. For a specified conserved current with
mixing parameter $t$ the conversion is
$\partial_t^2\operatorname{Re} F=-\pi^2\tau_{tt}/2$
in [Closset et al. (1.7)–(1.8)](https://arxiv.org/abs/1205.4142).
The positive operator proof alone does not supply these extra
physical inputs.

The [relative mode](contact.md) and [sphere rotations](flavour_norm.md)
give both real responses independently in massive IIA.

Run `python subject/physics/abjm/fermi.py` with SymPy.
[Algebra](fermi.py) · [Results](fermi.log)
