# A regular universal Bethe orbit at every ABJM rank

**[P+C]** At $U(N)_k\times U(N)_{-k}$, $k$ a fixed positive
integer, take all four matter fugacities equal to $i$. Use
[the doublet signs](complement.md) and $\xi_1=\xi_2=1$.
Let $m=g-1>0$ and use any [allowed centre shift](twist.md).
There is an orbit of $k$ regular solutions, with equal
contributions including their signs. Its contribution $Z_{\rm orbit}$
satisfies

$$
 \boxed{\displaystyle
 (-1)^{Nm/2}Z_{\rm orbit}>0,\qquad
 \lim_{N\to\infty}\frac{\log |Z_{\rm orbit}|}{N^{3/2}}
 =m\frac{\pi\sqrt{2k}}{3}.}
\tag{1}
$$

The limit uses admissible ranks. Odd $m$ requires even $N,k$.
The coefficient is that of the [magnetic horizon](horizon.md).
The large-rank distribution and coefficient for this twist
are familiar from [Benini, Hristov and Zaffaroni §§2.3–2.4](https://arxiv.org/abs/1511.04085)
and [Benini and Zaffaroni §6](https://arxiv.org/abs/1605.06120).
Here existence, regularity, the local spacing limit and the
Jacobian estimate follow from the finite equations. Dominance
over other vacua and cancellations **between** orbits remain open.

## The chosen logarithms

For the proof also allow levels $k+i h/2,-k+i h/2$ with
real $k,h\ge0$ and $k+h>0$. The $h>0$ case is an analytic
problem on logarithms, as in the [positive sphere gas](fermi.md).
First take $\xi_1=\xi_2=-1$. Write $u_j,\widetilde u_j$ for
the logarithms of the two sets of holonomies, and set

$$
 u_j=t_j+i y_j,\qquad \widetilde u_j=\overline{u_j},\qquad
 t_1<\cdots<t_N,\quad |y_j|<\pi/4 .
$$

For a difference $d=u_j-\widetilde u_l$ the matter ratio is

$$
 \left(\frac{1+i e^d}{1-i e^d}\right)^2
 =-e^{i\theta(d)},\qquad
 \theta(0)=0,\qquad \theta'(d)=2/\cosh d .
$$

On $|\operatorname{Im}d|<\pi/2$, for real $a,b$,

$$
 \theta(a+i b)=2\arctan\frac{\sinh a}{\cos b}
       +2i\,\operatorname{artanh}\frac{\sin b}{\cosh a}.
\tag{2}
$$

Differentiation in $a$ and the value at $a=0$ give the
identity. Take the following lift of the first-node equations,

$$
 (h/2-i k)u_j+
 \sum_{\substack{1\le l\le N\\\mathrm{second\ node}}}
      \theta(u_j-\widetilde u_l)
 =\pi(2j-N-1).
\tag{3}
$$

Exponentiating after multiplication by $i$ gives the
required sign $(-1)^{N+1}$. Conjugation gives the second
node since its matter ratio is inverted. At $h=0$, adding
$i(2p+1)\pi/k$ to **both** sets of logarithms with
$p=0,\ldots,k-1$ gives the orbit at $\xi_1=\xi_2=1$.
These are inequivalent even modulo permutations by the
strict ordering of moduli. This recovers (6.6) of
[Benini and Zaffaroni](https://arxiv.org/abs/1605.06120)
with the second equation inverted.

## Existence and uniqueness for (3)

For $a\ge0$, $|b|\le\pi/2$, take the real kernel

$$
 U(a,b)=4\sum_{\substack{q\ge0\\\mathrm{odd\ harmonics}}}
 \frac{(-1)^q e^{-(2q+1)a}\cos((2q+1)b)}{(2q+1)^2}.
$$

It is continuous up to the wall. For $|b|<\pi/2$ its
one-sided derivatives at zero are obtained from the right.
Summing the arctangent series gives

$$
\begin{aligned}
 U_a&=\operatorname{Re}\theta(a+i b)-\pi,\qquad
 U_b=-\operatorname{Im}\theta(a+i b),\\
 U_{aa}&=-U_{bb}=\frac{2\cosh a\cos b}{\sinh^2 a+\cos^2 b}>0 .
\end{aligned}
\tag{4}
$$

Thus $U$ is nonnegative, bounded by $C e^{-a}$ for a fixed
constant $C$, and zero at the two walls. Minimize in the
ordered $t$ variables, initially allowing equalities, after
maximizing in the closed $y$ box, the function

$$
 W(t,y)=
 \sum_{\substack{1\le j\le N\\\mathrm{colours}}}
 \left[\frac h2(t_j^2-y_j^2)+2k t_j y_j\right]
 +\sum_{\substack{1\le j,l\le N\\\mathrm{ordered\ colour\ pairs}}}
 U(|t_j-t_l|,y_j+y_l).
\tag{5}
$$

The maximum is unique by strict concavity from the diagonal.
It is interior since the diagonal derivative points strictly
inward with divergent magnitude at each wall. The other
singular derivatives there point the same way.
The maximum grows to infinity with $\max_j|t_j|$ by taking
$y_j=(\pi/8)\operatorname{sgn}t_j$, so a minimum exists.
At a tie the maximizing $y$ values coincide by permutation
symmetry. Splitting the outer two members of the tie by
opposite displacements decreases $W$ to first order,
since $U_a(0,b)=-\pi$ and all terms outside the tie
cancel to first order. This is also the one-sided derivative
of the maximum by compactness and uniqueness of the maximizer.

At the minimum both gradients vanish, precisely (3) by (4).
Conversely a stationary pair is a saddle by separate convexity
and concavity. Two saddles would share the maximizing $y$
by the saddle inequalities and strict concavity. Convexity
in ordered $t$ is strict for $h>0$ and strict modulo a common
translation for $h=0$. In the latter case the $y$ gradient
fixes that translation since $k>0$. This proves uniqueness.
Reflection and reversal therefore give
$u_{N+1-j}=-u_j$ before the common rotation.

## Regularity and phase

Let $D$ be $-i$ times the **raw** matrix of logarithmic
derivatives of the two Bethe operators. In node order,

$$
 D=\operatorname{diag}((h/2-i k)\mathbf1_N,(h/2+i k)\mathbf1_N)
     +L,\qquad
 L:\quad w_{jl}=\frac{2}{\cosh(u_j-\widetilde u_l)} .
\tag{6}
$$

Here $L$ is the bipartite Laplacian, with off-diagonal
entries $-w_{jl}$ and incident weight sums on the diagonal.
All real weights $\operatorname{Re}w_{jl}$ are positive.
The Hermitian part of $D$ is positive definite for $h>0$.
For $h=0$ its only null direction is the common constant,
which $D$ sends to a nonzero vector. Thus $D$ is nonsingular.
Node interchange takes $D$ to $\overline D$, so its
determinant is real and positive by the right half-plane
spectrum and conjugate pairing. Distinct moduli and the open
strip exclude vector zeros and matter poles.

In [the twist formula](twist.md) the vector product is
positive by conjugation. The raw determinant has sign
$(-1)^N$. For one colour pair the two doublet factors are

$$
 -\frac{1}{2(1-i\sinh d)},\qquad
 \frac{1}{2(1+i\sinh d)} .
$$

Interchanging $j,l$ takes $d$ to $-\bar d$. The first
product $A_*$ has sign $(-1)^N$ and the second is positive,
including the diagonal. Thus $J/A_*>0$ in the notation of
the twist calculation. At $h=0$ the remaining monomial in
the sector with shifts $\eta,\eta+m/2$ is

$$
 e^{i(2p+1)\pi N(\eta-\eta-m/2)}=(-1)^{Nm/2}.
$$

Here $Nm/2$ is integral by the determinant-flux tests.
This proves the sign in (1).

## Two scalings of the same orbit

Put $N=RS$ with the two choices of scales from
[the sphere gas](fermi.md),

$$
\begin{array}{c|c|c|c|c}
 &S&R&\kappa=\lim kS/R&\lambda=h S^2/R\\ \hline
 h=0,\ k>0\ \text{fixed}&\sqrt N&\sqrt N&k&0\\
 h>0\ \text{fixed}&N^{1/3}&N^{2/3}&
       \lim k/N^{1/3}\ \text{finite}&h
\end{array}
$$

For $h>0$ there is no flux interpretation assumed for complex
levels. Use the modulus from the algebraic squared handle
in [the twist calculation](twist.md), denoted $|\mathcal H|$
in both rows. Explicitly, for $d_{jl}=u_j-\widetilde u_l$,

$$
\begin{aligned}
 \log|\mathcal H|={}&\log\det D+
 \sum_{\substack{1\le j,l\le N\\\mathrm{colour\ pairs}}}
 \log|2\cosh d_{jl}|\\
 &-2\sum_{\substack{1\le j,l\le N,\ j\ne l\\
                         \mathrm{ordered\ colours}}}
       \log|2\sinh((u_j-u_l)/2)|.
\end{aligned}
\tag{7}
$$

Before taking logs the conjugate same-node products are
equal in modulus. The factor two in the last line counts
both nodes. Write $\mathcal F$ for the limiting sphere
coefficient at zero tilts in [the phase volume](response.md).
Then at the **finite** roots of (3),

$$
 \boxed{\displaystyle
 \lim_{N\to\infty}\frac{2W}{\pi NR}=
 \lim_{N\to\infty}\frac{\log|\mathcal H|}{NR}
 =\mathcal F .}
\tag{8}
$$

For the first row, $\mathcal F=\pi\sqrt{2k}/3$.
For the second row, continuing $\lambda$ to $-i n_0$ in
this limiting answer gives the [complex saddle](saddle.md)
with real part equal to the [massive IIA action](free_energy.md).
A limit of real-sum Bethe roots requires its own proof.

## Evaluating the limit

Use the positive endpoint $z$ and chemical potential $\mu$
of the sphere gas,

$$
 6=3\kappa(z/\pi)^2+\lambda(z/\pi)^3,\qquad
 \mu=\kappa z/2+\lambda z^2/(4\pi).
$$

For the scaled position $s=t/S$ use the density $r$ and
imaginary part $Y$ given on $|s|<z/2$ by

$$
 r(s)=\frac{\mu-\lambda s^2/\pi}{\pi^2},\qquad
 Y(s)=\frac{\kappa s}{4\pi r(s)} .
\tag{9}
$$

The cubic gives $\int r\,ds=1$ with zero density outside.
Extend $Y$ continuously by its endpoint values, equal to
$\pm\pi/4$ for $\kappa>0$ and zero for $\kappa=0$.

The [finite spacing estimates](spacing.md) prove that the
ordered pair measure divided by $NR$, in variables
$(t_j/S,t_j-t_l,y_j,y_l)$, converges locally to
$r(s)^2\,ds\,da$ with both angles $Y(s)$. They also prove
convergence of the moments in (5), integrability of the
singular logarithms in (7) in the limit and
$\log\det D/(NR)\to0$. The two local integrals needed are

$$
\begin{aligned}
 A(b)&=\int_{\mathbb R} U(|a|,b)\,da
 =8\sum_{\substack{q\ge0\\\mathrm{odd\ harmonics}}}
 \frac{(-1)^q\cos((2q+1)b)}{(2q+1)^3}
 =\frac{\pi^3}{4}-\pi b^2,\\
 \int_{\mathbb R}\left(
 \log|2\cosh(a+i b)|-2\log|2\sinh(a/2)|\right)da
 &=\sum_{\substack{q\ge1\\\mathrm{logarithm\ series}}}
 \frac{(-1)^{q+1}\cos(2q b)+4}{q^2}
 =\frac{3\pi^2}{4}-b^2.
\end{aligned}
\tag{10}
$$

For the first integral (4) gives $A''=-2\pi$ from the
derivative at $a=0$, and $A(\pm\pi/2)=0$. For the second
the linear terms in $|a|$ cancel. Expand the two logarithms
and use the Fourier series of $b^2$ on $[-\pi/2,\pi/2]$.

In the limit of $W/(NR)$ the three terms are

$$
 C_0=\frac{\lambda}{2}\int s^2 r\,ds,\qquad
 C_1=2\kappa\int s rY\,ds,\qquad
 U_*=\int r^2 A(2Y)\,ds .
$$

Write $V=C_0+C_1+U_*$. On the support of $r$, (9) gives

$$
 2\kappa s=8\pi rY,\qquad
 \lambda s^2/2+2\kappa sY+2rA(2Y)=\pi\mu/2.
\tag{11}
$$

Consequently $C_1=8\pi\int r^2Y^2\,ds$ and
$V=\pi\mu/2-U_*$. In the sphere integral of
[the response calculation](response.md) change variable
$Q=2s$ to obtain

$$
 \frac{2U_*}{\pi}=\frac1{2\pi^2}\int_0^z
 \left[\left(\mu-\frac{\lambda Q^2}{4\pi}\right)^2
                   -\frac{\kappa^2Q^2}{4}\right]dQ
 =J(\mu,0,0),\qquad \frac{2V}{\pi}=\mathcal F .
$$

Here $J(\mu,0,0)$ is the sphere grand potential.
Integrate the derivative of $s r^2 A(2Y)$ on the support.
Its endpoint values vanish. Using (11) gives
$U_*=2C_0+C_1$. Thus (10) gives the same answer for (7),

$$
 \int r^2\left(3\pi^2/4-4Y^2\right)ds
 =\frac{3U_*+C_1}{\pi}=\frac{2V}{\pi}.
$$

This proves (8). At physical ABJM levels
$|Z_{\rm orbit}|=k|\mathcal H|^m$, giving (1).

[Proof of the local limits](spacing.md) ·
[Finite checks](universal.py) · [Results](universal.log)

## Finite roots and the two Page prescriptions

The [replay](universal.py) uses NumPy only for starting
values. It refines them in 192-bit complex balls against
the exponentiated Bethe operators with both sources $-1$.
In local logarithms $F=\log\Pi$ near $\Pi=1$ write $B$
for the inverse of the raw Jacobian at the refined centre.
For the complex sup ball of radius $\delta=2^{-90}$ it checks

$$
 \|B\|_\infty\|F\|_\infty<\delta/2,\qquad
 4N\delta\|B\|_\infty
 \max_{\substack{j,l\\\mathrm{cross\ pairs}}}
 \sup_{\mathrm{box}}
 \left|\frac{2\sinh d_{jl}}{\cosh^2 d_{jl}}\right|<1/2 .
$$

The factor four counts movement of both arguments and
both entries in a Laplacian row. Thus the map subtracting
$BF$ is a contraction into the ball. The enclosing square
boxes exclude every matter and vector divisor, and enclose
the determinant and (7). For conjugate levels the centres
are conjugate, so uniqueness in the ball fixes conjugacy
of the solution by node interchange. The real parts of (3)
are checked within $\pi$, fixing the lift uniquely.
At small ranks the products in [the squared handle](twist.md)
are evaluated independently before cancellation.

For integers $k,h>0$ the two level pairs used in the last
six tests are

$$
 (k+h/2+i h/2,-k-h/2+i h/2),\qquad (k+h,-k).
$$

The former uses the sphere coefficient with the actual
half-difference $k+h/2$ in the homogeneous expression.
The latter compares to [the gravitational action](free_energy.md)
using the quadratic and cubic [Page invariants](periods.md),

$$
\begin{array}{c|cc}
 & n_2^2-2h n_4 & n_2^3+3h^2 n_6-3h n_2 n_4\\ \hline
 \text{unshifted} & k^2 & k^3+3h^2N\\
 \text{probe frame} & k^2+kh+h^2/6
 & k^3+kh(3k+h)/2+3h^2 N .
\end{array}
$$

The second line uses the [wrapped-brane charges](page.md).
Both have the same leading scaled invariants. At $N=128$
and levels $(3,-2)$ the individual real-sum solution obeys

$$
 99922253<10^8\,\frac{\log|\mathcal H|}
                     {F_{\rm grav}^{\rm probe}}<99922254,\qquad
 101484407<10^8\,\frac{\log|\mathcal H|}
                       {F_{\rm grav}^{\rm unshifted}}<101484408.
$$

The floating level rotation finds starting values. The
enclosures certify individual endpoints only. No choice of
quantum corrections to gravity follows from these finite ratios.

Run `python subject/physics/abjm/universal.py` with NumPy and
python-flint. [All enclosures](universal.log).
