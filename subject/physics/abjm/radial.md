# Two first radial modes couple to every even radial level

**[P+C]** In the [spin-two equation](graviton.md) keep
$j_1=j_2=r/2$, $r=|m|$, and divide out $F_r=(3P_s)^{r/4}$.
For $0<s<1$ the two modes $y$ and $yF_rY$ have a nonzero
Einstein overlap with **every** even radial excitation at the
same angular harmonic $Y$ (conjugated on the third leg).
This includes the neutral product $y^2$. At either endpoint
of the parameter interval the product has support only on
radial levels zero and two.

## A strict spectral bound

Let $u_n$ be the real radial solution after division, with
$n$ interior nodes and unit norm for
$W_s=\mu_s F_r^2$. Subtract $r(r+3)$ from the squared mass,
calling the remaining eigenvalue $\lambda_n(s)$ in this calculation.
The operator and its endpoint spectra are

$$
\begin{aligned}
 L_s&=-\frac{(1-y^2)(3-s-2sy^2)}{3(1-sy^2)}
                \frac{d^2}{dy^2}+2(r+2)y\frac{d}{dy},\\
 \lambda_n(0)&=2(r+2)n+n(n-1),\\
 \lambda_n(1)&=2(r+2)n+\frac23 n(n-1).
\end{aligned}
$$

For **all** $n\ge2$,

$$
 \lambda_n(s)>\lambda_n(1) \qquad (0\le s<1). \tag{1}
$$

To exclude equality at an interior $s$, use the operator

$$
 K=(1-sy^2)(L_s-\lambda_n(1)).
$$

On $y^j$ the coefficient of $y^{j+2}$ in $K y^j$ is
$s(\lambda_n(1)-\lambda_j(1))$. Thus $K$ preserves polynomials
of degree at most $n$. It is a symmetric Sturm–Liouville
operator with weight $W_s/(1-sy^2)$, positive leading form
coefficient $P_s F_r^2$ in the interior and the same regular
endpoint conditions. Its invariant space has an orthogonal
eigenbasis of $n+1$ polynomials. By simplicity and node count
they are precisely its first $n+1$ eigenfunctions.

If equality held, $u_n$ would be the polynomial with $n$
interior zeros. Evaluate $K u_n=0$ at $y=1/\sqrt{s}$ as
a polynomial identity. Only the second derivative survives,
with coefficient $(1-s)^2/(3s)\ne0$. All zeros of $u_n''$
lie in $(-1,1)$ by Rolle's theorem, a contradiction. Since the
eigenvalues are continuous and (1) holds at $s=0$, (1) follows.

## Cubic selection

For even $n\ge2$ write $\lambda=\lambda_n(s)$ and take moments

$$
 D_j=\int_{-1}^1\frac{W_s}{1-sy^2}\,u_n y^j\,dy .
$$

The cubic before normalizing the first two legs is
$D_2-sD_4$. Orthogonality to the ground state gives $D_0=sD_2$.
Pair $(1-sy^2)(L_s-\lambda)y^j$ with $u_n$ using the divided
weight. For $j\ge2$,

$$
\begin{aligned}
 0={}&-(1-s/3)j(j-1)D_{j-2}\\
 &+\left[\lambda_j(0)-\lambda+s j(j-1)/3\right]D_j\\
 &+s\left[\lambda-\lambda_j(1)\right]D_{j+2}.
\end{aligned}
$$

At $j=2$ this gives the exact identity

$$
 \boxed{\displaystyle
 D_2-sD_4=\frac{2(1-s)^2}{3(\lambda-\lambda_2(1))}\,D_2 .}
 \tag{2}
$$

If $D_2$ vanished, the recurrence and (1) would force every
even moment through $D_n$ to vanish. Odd moments vanish by
parity. The degree-$n$ product of the linear factors at the
nodes of $u_n$ has strictly signed pairing with $u_n$, a
contradiction. The zero mode has positive overlap directly.
Consequently no finite linear span of radial eigenmodes
containing $1,y$ is closed under pointwise multiplication.
This by itself does not exclude a nonlinear consistent truncation.

## Orders at both ends

Take the eigenfunction positive near $y=1$. For even $n\ge4$,
the amplitude vanishes to order $n/2-1$ at the massless end and
order two at the singular end. Explicitly,

$$
 \lim_{s\to0^+}\frac{D_2}{s^{n/2-1}}=
 D_n(0)
 \prod_{\substack{2\le j\le n-2\\ j\ \mathrm{even}}}
 \frac{\lambda_n(0)-\lambda_j(1)}
      {\lambda_n(0)-\lambda_j(0)} .
$$

Indeed, starting from $D_0=sD_2$, the recurrence gives
$D_j=s\,c_j(s)D_{j+2}$ successively, with the finite positive
limiting factors displayed. The Jacobi leading coefficient
gives $D_n(0)>0$. Apply (2) to obtain the order of the overlap.

At the other end,

$$
 \lim_{s\to1^-}\frac{D_2-sD_4}{(1-s)^2}
 =\frac{2 D_2(1)}{3(\lambda_n(1)-\lambda_2(1))}>0 .
$$

The [spectral convergence proof](graviton.md) gives convergence
of normalized modes on compact interior intervals. The sign
can be fixed there since all $n$ limiting nodes are interior
and simple. The polar tails of $D_j$ are uniformly small by
Cauchy–Schwarz since $W_s/(1-sy^2)^2$ is uniformly bounded.
In $D_2(1)$ the factor $y^2/(1-y^2)$ against the limiting
Gegenbauer weight expands in positive even powers. Each pairing
below degree $n$ vanishes and every higher even pairing is
positive by the Rodrigues formula and $n$ integrations by parts.
Absolute integrability permits the expansion. At both endpoints
the polynomial basis itself gives the finite selection rule.

[Other cubic overlaps](overlap.md) ·
[Symbolic replay](graviton.py) · [Results](graviton.log)
