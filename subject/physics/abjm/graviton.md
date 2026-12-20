# Spin two on the massive $\mathbb{CP}^3$ branch

**[P+C]** Use the two-derivative solution of [AJTZ](https://arxiv.org/abs/1007.2451)
in [PPT coordinates](periods.md). Write $y=x/x_+$ for the radial
coordinate and $s=x_+^4$ for the deformation. For $0<s<1$ the
first positive squared mass in unit AdS radius is **4 with
multiplicity nine**. The next value has multiplicity six and
increases strictly from $4$ to $16/3$. Thus the first fifteen
massive spin-two modes of the massless IIA limit split as $9+6$.

## Separation

For a transverse traceless perturbation along $\mathrm{AdS}_4$,
[Bachas and Estes (2.19), (2.20), (2.25)](https://arxiv.org/abs/1103.2800)
give the quadratic form of the scalar gradient in the internal
metric divided by the AdS warp. Passing from string to Einstein
frame multiplies both metric blocks by $e^{-\Phi/2}$. The norm
uses the internal volume times one external warp, hence
$e^{-2\Phi}(e^{2A}/4)\,\mathrm{vol}_{6,\mathrm{str}}$.
By the [Einstein term calculation](free_energy.md) its radial
density, up to a constant, is

$$
 \mu_s=(1-y^2)(1-sy^2).
$$

In the divided metric the two unit sphere metrics have
coefficients $w_1/4,w_2/4$, where

$$
 \frac4{w_1}=\frac{2}{1+y}+\frac{2s y(1+y)}{1-s y^2},
 \qquad w_2(y)=w_1(-y).
$$

For the fibre one-form $da+A_2-A_1$ of AJTZ (5.4), with
$a$ of period $4\pi$, the coefficient is $-C_{t,\psi}/4$.
The radial inverse metric and the fibre coefficient read

$$
\begin{aligned}
 P_s&=\mu_s g^{yy}=\frac{(1-y^2)^2}{3}(3-s-2s y^2),
 &P_s'&=-4y\mu_s,\\
 -C_{t,\psi}&=\frac{(1-y^2)(3-s-2s y^2)}
                      {3-s(1+y^2+y^4)} .
\end{aligned}
$$

A Fourier factor $e^{i m a/2}$, $m\in\mathbb Z$, fixes opposite
right weights $\pm m/2$ on the two Hopf spheres. Indeed horizontal
differentiation subtracts $(A_2-A_1)\partial_a$. On each $SU(2)$
the horizontal Casimir is the full Casimir minus the square of
the fixed right weight. With $r=|m|$, the left spins are
$j_i=r/2,r/2+1,\ldots$, each occurring once on its sphere.
In the $\mathcal N=2$ algebra $|R|=r$. Under $a\mapsto a+\alpha$
the two real Killing-spinor solutions rotate. Their bilinears
contain a nonzero first harmonic $o\mapsto e^{-i\alpha}o$ by
AJTZ (A.11) and the end of Appendix A. A rotating doublet has
bilinear frequencies zero and twice its frequency, so the
supercharge has circle frequency $1/2$.

For squared mass $\lambda$ and radial function $f$ the equation is

$$
 -\frac{(P_s f')'}{\mu_s}+
 \left[\frac{4j_1(j_1+1)-m^2}{w_1}
      +\frac{4j_2(j_2+1)-m^2}{w_2}
      -\frac{m^2}{C_{t,\psi}}\right] f=\lambda f . \tag{1}
$$

At $y=-1$ the indicial powers are $j_1,-j_1-1$, at $y=1$
they are $j_2,-j_2-1$. Only the first in each pair has finite
norm. Both conditions agree with smoothness at a collapsing
three-sphere.

## Two lowest masses at each charge

For $j_1=j_2=r/2$ put $F_r=[3P_s]^{r/4}$. The first two
radial eigenfunctions and the spin-two dimensions determined
by $\lambda=\Delta(\Delta-3)$ are

| $f$ | $\lambda$ | $\Delta$ | multiplicity at fixed $m$ |
|---|---|---|---|
| $F_r$ | $r(r+3)$ | $r+3$ | $(r+1)^2$ |
| $yF_r$ | $(r+1)(r+4)$ | $r+4$ | $(r+1)^2$ |

In fact $g^{yy}(\log F_r)'=-ry$. On writing $f=F_r u$
and subtracting $r(r+3)$ the operator becomes

$$
 -g^{yy}u''+2(r+2)y u'
 +\left[\frac{4j_1(j_1+1)-r(r+2)}{w_1}
       +\frac{4j_2(j_2+1)-r(r+2)}{w_2}\right]u .
 \tag{2}
$$

The weight is $\mu_s F_r^2$. At minimal spins the constant
and $y$ have zero and one interior node. The oscillation theorem
orders them first and second.

Increasing the first spin costs at least $4(r+2)/w_1$.
At this first increase, apply (2) minus $2(r+2)$ to
$\phi=1+(1-s)y$. The result is

$$
 2(r+2)s y^2
 \frac{(3-s)(1+y)+(1-s)y^2}{(1+y)(1-sy^2)} .
$$

This is positive almost everywhere and $\phi>0$. For any
operator $L$ of (2) with its specified potential, integration
by parts gives

$$
 \langle u,Lu\rangle
 =\int_{-1}^1\mu_s F_r^2
 \left[g^{yy}\phi^2 |(u/\phi)'|^2+
              \frac{L\phi}{\phi}|u|^2\right]dy .
$$

The endpoint terms vanish by the indicial powers. Reflect $y$
for the other spin. Thus any angular excitation is strictly
above the second row at that charge. At $\lambda=4$ this leaves
one neutral state $y$ and the two charged $(\mathbf2,\mathbf2)$
at $m=\pm1$.

## The next six

For $m=0$, spins $(1,0)$, write $E_s$ for the numerator in
the variational principle and $M_s$ for the norm squared. They are given by

$$
\begin{aligned}
 E_s(f)&=\int_{-1}^1\!
 \left[P_s|f'|^2+4(1-y)(1+s(y+y^2+y^3))|f|^2\right]dy,\\
 M_s(f)&=\int_{-1}^1\mu_s |f|^2dy .
\end{aligned}
$$

Both are affine in $s$. At $s=1$, $1-y^2$ is a positive
eigenfunction with eigenvalue $16/3$, so the same square
completion gives $E_1\ge(16/3)M_1$. The endpoint term still
vanishes for every regular $s<1$ eigenfunction. Direct integration
gives $E_s(1-y^2)/M_s(1-y^2)=16/3$ for every $s$. This trial
function is in the form domain but fails the regular eigenfunction
condition at $y=1$ for $s<1$. The minimum $\lambda(s)$ is
therefore strictly lower. For $0\le s_1<s_2<1$, interpolate the
forms at $s_1$ and $1$ on a minimizer at $s_2$:

$$
 E_{s_2}-\lambda(s_1) M_{s_2}
 \ \ge\ \frac{s_2-s_1}{1-s_1}
       \big(16/3-\lambda(s_1)\big)M_1>0 .
$$

At zero the positive eigenfunction is $1+y$. Simplicity and
stationarity give

$$
 \lambda(0)=4,\qquad
 \lambda'(0)=
 \left.\frac{d}{ds}\frac{E_s(1+y)}{M_s(1+y)}\right|_{s=0}
 =\frac{16}{7}.
$$

Reflection gives the $(0,1)$ triplet. No other channel meets
this interval. For $r\ge2$ the lowest value is at least ten,
and the next at $r=1$ is ten. For $r=0$, $4/w_i\ge1$
(by minimizing in $s$), and $8/w_1+8/w_2\ge8$. A spin at
least two thus costs at least six, and two nonzero spins cost
at least eight. In the neutral singlet channel the third
eigenfunction is even with two nodes. Its derivative $v$ is
odd and satisfies

$$
 -g^{yy}v''+(4y-(g^{yy})')v'+4v=\lambda v
$$

with weight $P_s$. Apply the square completion on $(0,1)$ with
$\phi=y$. The test ratio is $8-(g^{yy})'/y>8$, since

$$
 -\frac{(g^{yy})'}{y}=
 \frac43+\frac{2(1-s)^2}{3(1-s y^2)^2}.
$$

At zero the boundary term vanishes by oddness. This excludes
all higher singlet modes.

## Both limiting spectra

Let $n\ge0$ count radial nodes. At $s=0$ the regular solutions
are Jacobi polynomials times the polar powers,

$$
\begin{aligned}
 f&=(1+y)^{j_1}(1-y)^{j_2}
 P_n^{(2j_2+1,\,2j_1+1)}(y),\\
 \lambda&=(n+j_1+j_2)(n+j_1+j_2+3).
\end{aligned}
$$

At the singular endpoint $s=1$ write $J=j_1(j_1+1)+j_2(j_2+1)$.
The common nonnegative indicial power at both poles is $b/2$
with $b=\sqrt{4+6J-3m^2/4}-2$. The other power $-2-b/2$
has infinite norm. The solutions are Gegenbauer polynomials,

$$
\begin{aligned}
 f&=(1-y^2)^{b/2} C_n^{b+5/2}(y),\\
 \lambda&=\frac23(n+b)(n+b+5)-2J+\frac{m^2}{2}.
\end{aligned}
$$

Substitution in (1) after removing the displayed powers gives
the polynomial equations. The orthogonality weights are exactly
$\mu_s$ times those powers squared, giving completeness.

To verify convergence to the singular spectrum at fixed spins,
use $E_s$ now for the form in (1) in that sector. All potential
terms are nonnegative. Integrating
$(y(1-y^2)^2)'=5\mu_1-4\mu_0$ gives

$$
 4M_0\le5M_1+
 2\sqrt{M_1\int_{-1}^1 P_0|f'|^2dy}.
$$

For $M_s=1$ and bounded $E_s$, $P_s\ge(1-s)P_0$ implies
$(1-s)M_0\to0$, hence $M_1\to1$. Also $P_s\ge s P_1$.
Bounded $M_1$ and bounded kinetic energy at $s=1$ give compactness
in the $M_1$ norm by expansion in the singular singlet Gegenbauer
basis, whose eigenvalues tend to infinity. Take any fixed number
of lowest orthonormal eigenfunctions along a subsequence. Their
limits remain orthonormal by polarization. On each compact
interior interval the coefficients converge uniformly and weak
lower semicontinuity applies to each linear combination.
Exhaustion and the min–max principle give the lower bound by
the corresponding limiting eigenvalue. For the upper bound cut
off the limiting basis functions within distance $\epsilon$ of
each pole. The extra derivative energy is bounded by a constant
times $\epsilon^{2+b}$ since $P_1$ vanishes cubically. First
send $s$ to one on this finite trial space, then $\epsilon$ to
zero. In particular the six triplet states tend to $16/3$.
At $s=0$ convergence follows directly by uniform relative
comparison of the forms and weights.

Run `python subject/physics/abjm/graviton.py` with SymPy.

[Signed index and interactions](overlap.md) ·
[Symbolic replay](graviton.py) · [Results](graviton.log)
