# A large-rank limit of the tilted two-node Fermi gas

**[P+C]** There is a positive continuation of the localized
integral for which the leading free energy can be proved
without a saddle assumption. It includes physical ABJM at
fixed positive level. In the crossover it uses **imaginary
level sum**. [Continuing the answer](response.md) to real
Romans mass and taking the large-rank limit there are different
operations.

## The exact operator

Start with [Hong and Liu (1.3)](https://arxiv.org/abs/2103.17033)
at equal ranks $N$ with levels $k+i h/2,-k+i h/2$,
$k,h\ge0$ and $k+h>0$. For each difference
$x=\lambda_i-\widetilde\lambda_j$, replace the two inverse
cosh factors by $c_R(x)c_L(-x)$ where

$$
 c_j(x)=\frac{1}{2\cosh(x/2+i\pi\alpha_j)},\qquad
 -1/2<\alpha_j<1/2,\qquad j=L,R .
$$

These are paired trial charges. A forward and reverse chiral
with charges $1/2+\alpha,1/2-\alpha$ give $c_\alpha(x)$ by
[Jafferis](https://arxiv.org/abs/1012.3210). Indeed the two
arguments of $\ell$ are $z=1/2-\alpha+i x/(2\pi)$ and $1-z$.
Use $\ell'(z)=-\pi z\cot(\pi z)$ and
$2\ell(1/2)=-\log 2$ to get
$\exp(\ell(z)+\ell(1-z))=1/(2\sin\pi z)$.

Using the Cauchy identity (3.1) of
[Mariño and Putrov](https://arxiv.org/abs/1110.4066) and the
Fourier kernel $e^{ipq/(2\pi)}$ with measures $dq/(2\pi)$ and
$dp/(2\pi)$, take $[\hat q,\hat p]=2\pi i$. The multiplier
$C_j$ with convolution kernel $c_j$ is

$$
 C_j(p)=\frac{e^{-\alpha_j p}}{2\cosh(p/2)}.
$$

This follows by the substitution $u=e^p$ in the Fourier
integral. The hyperbolic Cauchy determinant for each $c_j$
supplies the two Vandermondes, since a common shift drops
out of the differences. Put

$$
 D(q)=\exp\left(\frac{ikq^2}{4\pi}-\frac{h q^2}{8\pi}\right),
 \qquad K=C_L^{1/2}D C_R^{1/2}.
$$

Integrating one determinant against the other, the $N!$
terms from the first permutation are equal by relabelling.
The remaining Fredholm coefficient is

$$
 Z_N=[z^N]\,\det(1+zD C_R D^\dagger C_L)
     =[z^N]\,\det(1+zK^\dagger K).
 \tag{1}
$$

For $h>0$ the integral is absolutely convergent by the two
bounded kernel determinants and Gaussian damping. The first
determinant can equivalently be read by its cyclic kernel
integrals. At $h=0$, $k>0$ use the limit from $h>0$ in the
second determinant. Indeed the momentum kernel of $D$ is
a Gaussian with modulus bounded by
$|h/2-ik|^{-1/2}$, tending to the Fresnel kernel. The
multipliers on the two sides give Hilbert–Schmidt convergence
of $K$ and hence trace norm convergence of $K^\dagger K$.
The multipliers have no zeros, so all coefficients are positive.

## Joint scaling

Take momentum scale $R\to\infty$, position scale $S=N/R\to\infty$
and suppose

$$
 \frac{kS}{R}\to\kappa,\qquad
 \frac{hS^2}{R}\to\lambda,\qquad
 \sup_N (h+k^2/R)<\infty,\qquad \kappa+\lambda>0 .
$$

Here $R,S$ are scales, distinct from the multiplier labels.
For fixed $k>0,h=0$ take $R=S=\sqrt N$. For $k/N^{1/3}$
convergent and $h>0$ fixed take $R=N^{2/3},S=N^{1/3}$.
At $Q=q/S$, $P=p/R$ the limiting energy is

$$
 \mathcal E(Q,P)=
 \frac{\lambda Q^2}{4\pi}
 +\frac{|P|}{2}+\alpha_R P
 +\frac{|P+\kappa Q|}{2}+\alpha_L(P+\kappa Q).
$$

For real $\mu$ write $[x]_+=\max(x,0)$. The two limits are

$$
\begin{aligned}
 \lim_{N\to\infty}\frac{\log\det(1+e^{R\mu}K^\dagger K)}{NR}
 &=J(\mu)=\int_{\mathbb R^2}\frac{dQ\,dP}{4\pi^2}
                    [\mu-\mathcal E(Q,P)]_+,\\
 \lim_{N\to\infty}\frac{-\log Z_N}{NR}
 &=\mu_*-J(\mu_*),\qquad J'(\mu_*)=1 .
\end{aligned}
\tag{2}
$$

Both tilts are fixed in the open interval. The proof below
bounds the operator itself, including near the two changes
of slope of the absolute values.

## Two Gaussian bounds

Use normalized minimum uncertainty Gaussian packets $g$ centred
at $(q,p)$ with momentum variance $W=\log R$ and position
variance $\pi^2/W$. Integrating their rank-one operators in
$dq\,dp/(4\pi^2)$ gives the identity, directly by Fourier
inversion. Set $\sigma=\operatorname{sign} p$ (choose plus
at zero) and modify the packet in momentum space by

$$
 g_\pm=(1+e^{-\sigma\hat p})^{\pm1/2}g,\qquad n_\pm=\|g_\pm\|^2 .
$$

Their integrated rank-one operators bound the identity from
above and below respectively. To see this integrate in $q$
first. The result is diagonal in momentum. For each packet
centre the extra diagonal multiplier is at least one for $+$
and at most one for $-$. In particular

$$
 n_+=1+e^{-|p|+W/2},\qquad
 0\le1-n_-\le e^{-|p|+W/2}.
$$

For $z=e^{R\mu}$ integrate the following bounds with the
same phase-space measure:

$$
\begin{aligned}
 \log\det(1+zK^\dagger K)
 &\le \int\frac{dq\,dp}{4\pi^2}\,
       n_+\log\left(1+z\,\frac{\|K g_+\|^2}{n_+}\right),\\
 \log\det(1+zK^\dagger K)
 &\ge \int\frac{dq\,dp}{4\pi^2}\,
       n_-\log\left(1+z\,\frac{n_-}{\|(K^\dagger)^{-1} g_-\|^2}\right).
\end{aligned}
$$

The first inequality uses concavity of $\log(1+z x)$ in the
spectral measure of $K^\dagger K$. The second uses convexity
of $\log(1+z/x)$ in the inverse spectral measure, with
$\langle g_-,(K^\dagger K)^{-1}g_-\rangle$ understood as a
quadratic form. The inverse packet is in its domain for
large $R$ by the following explicit Gaussian integral.

Write $\varepsilon=-1$ for the upper estimate and $+1$ for
the lower. The rightmost factor of $K$ on $g_+$ or of
$(K^\dagger)^{-1}$ on $g_-$ leaves exactly
$e^{\varepsilon r\hat p/2}g$ with $r=\alpha_R+\sigma/2$.
The middle multiplier in either case is
$\exp(ik\hat q^2/(4\pi)+\varepsilon h\hat q^2/(8\pi))$.
After these two steps the log squared norm $B$, momentum
mean $m$ and variance $V$ are

$$
\begin{aligned}
 d&=1-\varepsilon\pi h/(2W),\\
 B&=\varepsilon r p+\frac{r^2 W}{2}
       -\frac12\log d+\frac{\varepsilon h q^2}{4\pi d},\\
 m&=p+\varepsilon r W+\frac{kq}{d},\qquad
 V=W d+\frac{k^2\pi^2}{W d}.
\end{aligned}
$$

The linear momentum tilt shifts the mean by $\varepsilon rW$.
The real Gaussian in position moves its mean to $q/d$ and
divides its position variance by $d$. The chirp adds $k\hat q$
to momentum. In particular $d>0$ eventually, and all exponential
moments of the resulting momentum exist.

For the two linear slopes $l=\alpha_L\pm1/2$, the left inverse
multiplier squared is exactly the sum of $e^{l\hat p}$, and
the direct multiplier squared is bounded above by each
$e^{-l\hat p}$. Consequently

$$
\begin{aligned}
 \log\|K g_+\|^2&\le B+\min_l(-l m+l^2 V/2)
             &&(\varepsilon=-1),\\
 \log\|(K^\dagger)^{-1}g_-\|^2
 &=B+\log\left(e^{(\alpha_L+1/2)m+(\alpha_L+1/2)^2V/2}
              +e^{(\alpha_L-1/2)m+(\alpha_L-1/2)^2V/2}\right)
             &&(\varepsilon=1).
\end{aligned}
$$

Since $W/R,V/R\to0$ and $d\to1$, the two right sides divided
by $R$ tend to $-\mathcal E$ and $+\mathcal E$, respectively.
For $P\ne0$ the packet norms tend to one. Fatou's lemma gives
the lower limit.

For the upper limit both positive slope gaps
$1/2-|\alpha_j|$ are fixed. The negative terms in the upper
exponent control $|P|$, $|P+kSQ/(Rd)|$ and $h S^2 Q^2/R$.
Since either $\lambda$ or $\kappa$ is positive, the log squared
norm divided by $R$ is bounded above by
$C-c(|P|+|Q|)$ with uniform $c>0$. Thus the logarithm in
the upper integral divided by $R$ is bounded on compact sets
and has a uniform exponential tail outside a fixed diamond.
The excess $n_+-1=R^{1/2}e^{-R|P|}$ gives at most a constant
times $R^{-1/2}$ after integration. This proves the first limit
including the slope changes.

## Fixed particle number

The area of $\mathcal E<\mu$ divided by $4\pi^2$ is continuous,
strictly increasing from zero to infinity for $\mu>0$. This
gives the unique $\mu_*$ in (2). Evaluating the determinant
at $\mu_*$ and retaining just term $N$ gives the lower bound
on $-\log Z_N$.

For the reverse inequality keep the levels and scales for
rank $N$ fixed while varying the coefficient number $j$.
Under the probability weights
$Z_j e^{R\mu j}/\det(1+e^{R\mu}K^\dagger K)$ the ratio $j/N$
concentrates at $J'(\mu)$. Indeed for any $\delta>0$ the upper
tail at $J'(\mu)+\delta$ has log probability divided by $NR$
bounded above in the limit by
$J(\mu+t)-J(\mu)-t(J'(\mu)+\delta)<0$ for sufficiently small
$t>0$. Use $t<0$ for the lower tail. Some coefficient in the
resulting interval thus has probability at least
$1/(4\delta N+4)$ for all large $N$.

Take two positive values of $\mu$ bracketing $\mu_*$ and choose
$\delta$ small enough that the two intervals straddle rank $N$
without containing it. At either selected coefficient,

$$
 \frac{\log Z_j}{NR}
 \ge \frac{\log\det(1+e^{R\mu}K^\dagger K)}{NR}
       -\mu\,j/N-\frac{\log(4\delta N+4)}{NR}.
$$

The coefficients are log concave by Newton's inequalities on
finite eigenvalue products and passage to the trace norm limit.
Interpolate the two lower bounds at $j=N$, shrink the two
intervals and let the chemical potentials approach $\mu_*$.
This gives the second limit.

[Evaluation and response](response.md) ·
[Replay](fermi.py) · [Checks](fermi.log)
