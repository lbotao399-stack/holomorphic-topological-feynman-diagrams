# A membrane period equals a local current

Take $N=Q_5\ge2$ sheets on the separated branch. For the incoming [M2 charge](M2_CHARGE.md) $c=-2\lambda_0y$ use the [line level](M5_LINE.md) $\kappa=-4\lambda_0^2xy$ and the [fractional order](fractional.md)
$$
 C=\frac{c}{\kappa},\qquad a=\frac{c^2}{\kappa}-1=-1-\frac yx,\qquad d=c-\frac{\kappa}{c}=\frac{a}{C}.
$$
The other boundary plane exchanges $x,y$. Let $\ell=Na+1$ be an integer at least two. In the first calculation $a$ is nonintegral.

Place one oriented endpoint of charge $c(e_i-e_{i+1})$ on each adjacent pair in increasing order. Act on the ground state of charge $-c(e_1-e_N)$. The [compact period](PERIOD.md) gives a neutral state $|\chi\rangle$ after extracting the outer residue and dividing by the oriented constant gap integral. Write $\operatorname{res}_\partial$ for the coefficient of $\partial^{-1}$ with derivatives on the right, $(v)_r$ for the rising factorial, and $|0\rangle$ for the vacuum. Then
$$
 \boxed{\displaystyle
 |\chi\rangle=
 \frac{1}{(-(N-1)a)_\ell}
 \left(\operatorname{res}_\partial
 :\!\prod_{\substack{1\le j\le N\\\mathrm{sheet\ order}}}
       \left(e^{-C\varphi_j}\partial^a e^{C\varphi_j}\right)\!:\right)(0)
       |0\rangle .}
$$
The equality uses only the charged Heisenberg factor of the segment. It is an equality of states before any simple quotient. In particular the current mode $J_{1,\ell}$ on sheet one gives $c|0\rangle$ on the right. This detects a nonzero state even though its vacuum pairing with every ordinary Miura word is zero.

## Proof by translation of the symbol

Work inside elementary Wick ordering. Between consecutive derivatives the scalar multipliers are
$$
 g_j=e^{C(\varphi_j-\varphi_{j+1})}\quad(1\le j<N),
 \qquad g_N=e^{C\varphi_N}.
$$
Keep the left multiplier $e^{-C\varphi_1}$ fixed at the output. At any fixed drop in differential order the operator is multilinear in finite jets of all the $g_j$. Test $g_j(z)=e^{p_j z}$ with independent scalar momenta $p_j$. This determines every jet coefficient by comparing powers of each $p_j$. Write $P_0=0$ and $P_j=p_1+\cdots+p_j$. For a formal variable $u$, the Leibniz rule gives the residue multiplier
$$
 [u^\ell]\prod_{\substack{1\le i\le N\\\mathrm{derivative\ factors}}}
  (1+u(P_N-P_{i-1}))^a .
$$
Adding a common shift $h$ to all arguments $P_N-P_{i-1}$ multiplies the series by $(1+uh)^{Na}$ and replaces $u$ inside it by $u/(1+uh)$. The coefficient multiplying its old coefficient of order $j<\ell$ is $\binom{Na-j}{\ell-j}h^{\ell-j}=0$, since $Na=\ell-1$. Take $h=-P_N$. The answer is therefore
$$
 [u^\ell]\prod_{\substack{1\le j<N\\\mathrm{gaps}}}(1-uP_j)^a.
$$
No momentum conservation was used.

On the contour side put $z_i=z(t_i+\cdots+t_{N-1})$ with unit total gap. The incoming field contributes the multiplier $e^{-C\varphi_1(0)}g_N(0)$. The screening fields contribute the other $g_i(z_i)$. On the same tests their product is the exponential of $z\sum_{\substack{1\le j<N\\\mathrm{gaps}}}t_jP_j$. With $\theta=-a$ the [gap moments](PERIOD.md#compact-cycle-on-the-domain-of-the-bare-integrand) give
$$
 \begin{aligned}
 [z^\ell]\left\langle
   \exp\!\left(z\sum_{\substack{1\le j<N\\\mathrm{gaps}}}t_jP_j\right)
            \right\rangle
 &=\frac{1}{((N-1)\theta)_\ell}
   \sum_{\substack{m_1+\cdots+m_{N-1}=\ell\\\mathrm{gap\ powers}}}
   \prod_{\substack{1\le j<N\\\mathrm{gaps}}}
       \frac{(\theta)_{m_j} P_j^{m_j}}{m_j!}\\
 &=\frac{[u^\ell]\prod_{j=1}^{N-1}(1-uP_j)^a}{(-(N-1)a)_\ell}.
 \end{aligned}
$$
The divisor has no zero because $-(N-1)a=1-\ell+a$ is nonintegral. This proves the equality, including its sign. The original wedge integral with only the outer $1/(2\pi i)$ equals the boxed state times $(-1)^{N-2}\Gamma(-a)^{N-1}/\Gamma(-(N-1)a)$, in the indicated contour orientation.

## Vacuum singular vector

Each fractional coefficient belongs to the ordinary vacuum algebra by the [regular-family argument](radical.md#which-form-detects-a-singular-field). The [transport calculation](PERIOD.md#singular-modes) kills the positive modes of every Miura coefficient $U_s$ and gives the zero modes by its indicial polynomial. Here the difference from the vacuum polynomial in the indicial variable $\lambda$ is
$$
 \begin{aligned}
 &\big[(\lambda-c-(N-1)d)(\lambda+c)-(\lambda-(N-1)d)\lambda\big]
   \prod_{j=1}^{N-2}(\lambda-jd)\\
 &\hspace{15mm}=-\kappa\ell \prod_{j=1}^{N-2}(\lambda-jd).
 \end{aligned}
$$
Expand the product by the falling-factorial binomial formula, shifting $\lambda$ by $-d$. For $2\le s\le N$ this gives
$$
 U_{s,0}|\chi\rangle=
 -\kappa\ell(-d)^{s-2}\frac{(N-2)!}{(N-s)!}|\chi\rangle .
$$
The centre annihilates the state in nonnegative modes. The residual stress tensor has charge
$$
 c_L=(N-1)\left(1-\frac{N(N+1)a^2}{1+a}\right).
$$
The [adjoint calculation](radical.md#which-form-detects-a-singular-field) therefore places $|\chi\rangle$ in the radical. When $\gcd(N,\ell-1)>1$, the proof of the positive-mode equations needs the varying input in [the contour calculation](PERIOD.md#singular-modes). A contour avoiding every additional collision gives zero there.

## Levels two through four

Remove the free centre. Write $U_s^0$ for the ordered coefficients on $J_i-U_1/N$ with elementary Wick ordering. The stress tensor is $T=-U_2^0/\kappa$. For $N\ge3$ use $W=U_3^0-d(N-2)\partial U_2^0/2$. At levels two and three the top symbols of the residue are $a C^\ell$ times the corresponding elementary symmetric polynomial. This follows by taking the coefficient of $t^\ell$ in the $a$th power of the characteristic product $\prod_i(1+tC(J_i-U_1/N))$. There is no independent lower term at level two. At level three the only correction is a multiple of $\partial U_2^0$, fixed by $L_1 U_3^0=2d(N-2)U_2^0$ and $L_1\partial U_2^0=4U_2^0$. Consequently, in the field-state correspondence,
$$
 \begin{array}{c|c|c|c}
 \ell & a & c_L & \text{field for }|\chi\rangle\\ \hline
 2 & 1/N & 0 & \displaystyle\frac{N+1}{N-1}\,T\\[4pt]
 3 & 2/N & \displaystyle-\frac{(N-1)(3N+2)}{N+2}
   & \displaystyle\frac{N^2C^3}{2(N-1)(N-2)}\,W
 \end{array}
$$
At $N=3$ these read $2T$ and $9C^3W/4$. The two ordered periods thus produce the degenerate generators of the [three-sheet products](spin3.md). At $\ell=4$, $a=3/N$, $N\ne3$ the field is $aC^4 W_4/(-(N-1)a)_4$ with the finite-product correction in [the quartic calculation](radical.md#level-four).

## Integer order

For $a=m$ a positive integer, the product is differential and the divisor in the boxed expression vanishes. The [ordinary contours](INTEGER.md) give exactly $N-1$ independent states. All are killed by the opposite-plane residues. In the basis of successive differences the same-plane residues give the type-$A_{N-1}$ Cartan matrix, with determinant $N$. No nonzero vector of this span is in the ordinary Miura vacuum algebra. Taking a limit at fixed $\ell$ of the normalized period changes the incoming momentum away from the special point. That limit cannot be computed by dividing the differential operator's zero residue by zero.

The [rank exchange](rank.md) identifies the vacuum ideal generated by this field with the image of the ordinary truncation at rank $\ell-1$.

## Replay

Run `python3 -IB chain.py | cmp - chain.log` with `period.py` beside it. The [test](chain.py) builds the fractional coefficients independently by differentiating the one-sheet exponential recursively and composing the right-ordered powers. It compares every oscillator monomial with the compact period, acts by all nonnegative Miura modes, tests absence of centre oscillators and compares with the ordinary fields at levels two and three. [Exact values](chain.log).
