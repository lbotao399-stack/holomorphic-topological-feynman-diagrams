# The two exceptional walls on K3 at every Fourier level

Use the [ten-dimensional index](README.md#what-is-counted) for $E_8\oplus E_8$ and the physical orientation of the [K3 wall calculation](../../sugra-11d-qme/walls/k3.md). For external anti-Hermitian curvatures including $1/(2\pi)$ insert $X_i=\mathrm iF_i$ at wall $i$. Then
$$
 a_i=(X_i,X_i)=-2x_i,\qquad x_i=\frac{\operatorname{Tr}_{248} F_i^2}{120},
 \qquad a=a_1+a_2 .
$$
Use the three pairs of external tangent roots $\pm y_i$ of the complexified real bundle $T$, so that
$$
 p=p_1(T)=\sum_{\substack{1\le i\le3\\\mathrm{root\ pairs}}}y_i^2,\qquad
 z=p_2(T),\qquad u=p^2-2z=\sum_{\substack{1\le i\le3\\\mathrm{root\ pairs}}}y_i^4 .
$$
Keep the external gauge arguments orthogonal to the internal $SU(2)$ root $\alpha=e_7-e_8$ in each copy. On a trivial wall one can also take an arbitrary $E_8$ argument. Write $\Theta_i=\Theta_{E_8}(\tau,X_i)$ and
$$
 B_i=\left.\frac14\frac{\partial^2}{\partial t^2}
             \Theta_{E_8}(\tau,X_i+t\alpha)\right|_{t=0}.
$$
The internal doublet has Chern roots $\pm t$, with $\int_{K3}t^2=-k_i$ at instanton number $k_i$. For the tangent doublet with roots $\pm v$ one has $\int_{K3}v^2=-24$ and $\Phi(v)\Phi(-v)=1-E_2v^2/12$ through degree two. The negative self-paired divisor gives the six-dimensional hypermultiplet sign, as checked below. Thus the integrated series is
$$
 \boxed{\displaystyle
 W=-\frac12\int_{K3} Z_{E_8\oplus E_8}
 =\prod_{i=1}^3\Phi(y_i)
 \frac{k_1B_1\Theta_2+k_2\Theta_1 B_2-E_2\Theta_1\Theta_2}{\Delta}.}       \tag{1}
$$
In the rest of the calculation $Z$ denotes the unintegrated series with just the external arguments. The separated five-brane number is $N=24-k_1-k_2$. Equation (1) contains the two perturbative walls and the universal fields. At $N>0$ the separated five-brane states are excluded from $W$.

## The massless term from the wheels

The $E_8$ adjoint branches under $SU(2)\times E_7$ as $(3,1)+(1,133)+(2,56)$. The two nonzero triplet charges $\pm2$ and the doublet charges $\pm1$ give
$$
 [q]B_i=2+\tfrac12\operatorname{ch}_{56}X_i,\qquad
 [q]\Theta_i=\operatorname{ch}_{248}X_i-8 .
$$
Here $\operatorname{ch}_\rho X=\operatorname{tr}_\rho e^X$. The constant of $B_i$ is zero. The internal tangent term uses $[q]E_2=-24$ and the oscillator pole uses $[q^0]\Delta^{-1}=24$. They cancel. The external oscillator term is $\operatorname{ch}(T_{\mathbb C})-6$. Hence
$$
 [q^0]W=\widehat A(T)\left(
 \sum_{\substack{i\in\{1,2\}\\\mathrm{walls}}}
 \left[k_i\left(2+\tfrac12\operatorname{ch}_{56}X_i\right)
                 -\operatorname{ch}_{248}X_i\right]
 +22-\operatorname{ch}(T_{\mathbb C})\right).
$$
On a nontrivial wall the expression inside the sum equals
$(2k_i-3)+(k_i-4)\operatorname{ch}_{56}X_i/2-\operatorname{ch}_{133}X_i$.
This fixes the sign and the half-hyper multiplicity independently by K3 Riemann–Roch.

Write $[\,\cdot\,]_j$ for external degree $j$ in the curvature roots. With $\operatorname{tr}_{56}X_i^2=12a_i$ and $\operatorname{tr}_{56}X_i^4=6a_i^2$, expansion gives
$$
 \begin{aligned}
 [q^0][W]_0&=240-30N,\\
 [q^0][W]_2&=3(k_1a_1+k_2a_2)-30a-\left(11-\frac{5N}4\right)p,\\
 [q^0][W]_4&=\frac{8-N}{32}p^2-N\frac{p^2-4z}{192}
 +\sum_{\substack{i\in\{1,2\}\\\mathrm{walls}}}
   \left(\frac{k_i-12}{8}a_i^2-\frac{k_i-10}{8}p a_i\right)\\
 &=J_8(k_1,x_1)+J_8(k_2,x_2).
 \end{aligned}                                                      \tag{2}
$$
The last equality uses the [two independent heat wheels](../../sugra-11d-qme/walls/k3.md#separate-gauge-and-gravitational-tests). Each separated tensor and neutral hyper adds $(p^2-4z)/192$, cancelling exactly the term $-N(p^2-4z)/192$.

## Completing the index

Put $w=(k_1+k_2)/24=1-N/24$. The completed expression is
$$
 \widehat W=e^{-(a-p)E_2/24}\left(W+\frac{N}{24}E_2 Z\right).
$$
Indeed (1) then contains $B_i-E_2\Theta_i/24$ in place of each $B_i$ and no further tangent insertion. The [theta Hessian](primitive.md#why-two-shells-suffice) and $E_2/24$ have identical additive anomalies. The exponential removes the external gauge and tangent anomalies. Multiplying $[\widehat W]_j$ by $\Delta$ gives a holomorphic modular form of weight $10+j$. For $j=0,2,4$ the pole coefficients of $[\widehat W]_j$ are
$$
 -w,\qquad \frac{wa}{24},\qquad
 -w\left(\frac{a^2}{1152}+\frac u{2880}\right).
$$
They follow from $-w$ times $e^{-a/24}\prod_i e^{y_i^2/24}\,y_i/(2\sinh(y_i/2))$. The weights ten and fourteen have dimension one. In weight twelve the pole fixes the $E_6^2$ coefficient and the constant term determines the multiple of $\Delta$. In fact
$$
 [q^0][\widehat W]_2
 =3(k_1a_1+k_2a_2)-41wa,\qquad [q^0]\frac{E_6^2}{\Delta}=-984 .
$$
Use (2), $[q^0][Z]_2=30a-20p$ and $[q^0][Z]_0=504$ to obtain the first equality. Therefore
$$
 \boxed{\begin{aligned}
 [\widehat W]_0&=-w\frac{E_4 E_6}{\Delta},\\
 [\widehat W]_2&=\frac{wa}{24}\frac{E_6^2}{\Delta}+3(k_1a_1+k_2a_2),\\
 [\widehat W]_4&=-w\left(\frac{a^2}{1152}+\frac u{2880}\right)
                     \frac{E_4^2 E_6}{\Delta}.
 \end{aligned}}                                                    \tag{3}
$$
At $N=0$ the scalar begins $-q^{-1}+240+141444q+8529280q^2+238758390q^3$. The added $N E_2 Z/24$ is a modular correction. It does not compute a five-brane character.

## Moving one instanton

Keep $N$ fixed and take $\delta W=W(k_1+1,k_2-1)-W(k_1,k_2)$ on the common external algebra. Use the two cosets of the $E_7$ root lattice in its dual, with theta sums $\Theta_{7,0},\Theta_{7,1}$ in the root and nontrivial coset respectively. Orthogonal projection along $\alpha$ decomposes $E_8$ into the two matching cosets of $E_7\oplus A_1$. For the $A_1$ sums and the Fourier derivative put
$$
 \theta_j=\sum_{\substack{n\in\mathbb Z,\ n\equiv j\ (2)\\ A_1\ \mathrm{charges}}}
 q^{n^2/4},\qquad D=q\frac{d}{dq}.
$$
In $\Theta_{E_8}(X+t\alpha)$ the $n$th summand has an additional $e^{nt}$. Thus
$$
 \Theta(X)=\Theta_{7,0}(X)\theta_0+\Theta_{7,1}(X)\theta_1,\qquad
 B(X)=\Theta_{7,0}(X)D\theta_0+\Theta_{7,1}(X)D\theta_1.
$$
With $\eta=q^{1/24}\prod_{n\ge1}(1-q^n)$ one has
$$
 \theta_0D\theta_1-\theta_1D\theta_0=\eta^6/2.
$$
Under $\tau\mapsto\tau+1$ the determinant gains $\mathrm i$. Under $\tau\mapsto-1/\tau$, Poisson summation gives the theta column the matrix $\sqrt{-\mathrm i\tau/2}\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)$. The differentiated square-root term drops from the determinant and the chain rule supplies $\tau^2$. The total factor is $\mathrm i\tau^3$, equal to that of $\eta^6$. The quotient is holomorphic, with cusp limit $1/2$ from $\theta_1=2q^{1/4}+\cdots$, hence constant. Inserting this identity in (1) gives the full transfer
$$
 \boxed{\displaystyle
 \delta W=\prod_{i=1}^3\Phi(y_i)\,
 \frac{\Theta_{7,1}(X_1)\Theta_{7,0}(X_2)
       -\Theta_{7,0}(X_1)\Theta_{7,1}(X_2)}{2\eta^{18}}.}             \tag{4}
$$

The completed transfer in (3) has only the quadratic entry through degree four. Undoing the exponential gives
$$
 [\delta W]_0=0,\qquad
 [\delta W]_2=3(a_1-a_2),\qquad
 [\delta W]_4=\frac{(a_1-a_2)(a_1+a_2-p)}8E_2.
$$
Thus the degree-two transfer is confined to the massless term and every positive level $n$ has degree-four transfer $-3(a_1-a_2)(a_1+a_2-p)\sigma_1(n)$, where $\sigma_1$ sums the positive divisors. The [primitive moments](primitive.md) distinguish the two $E_7$ factors through degree eighteen.

On a further two-torus the [separate gauge and gravity thresholds](threshold.md) use these same scalar and quadratic coefficients at every instanton split.

[Direct insertions](compact.py) · [Output](compact.log). The calculation inserts each internal curvature separately into the lattice and oscillator series. Six external tests give 1,260 exact comparisons from $q^{-1}$ through $q^{12}$ and 1,176 massless checks, including all 196 allowed charge choices for each test.
