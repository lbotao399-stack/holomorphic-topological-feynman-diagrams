# Primitive $E_7$ moments of the K3 index

Use the [heterotic theta normalization](README.md) and the [integrated K3 index](compact.md). Set the external tangent and the second gauge argument to zero. For the $SU(2)$ root $\alpha=e_7-e_8$ and the orthogonal $E_7$ argument $X=(x_1,\ldots,x_6,x_7,x_7)$ put
$$
 \Theta(\tau,X)=\Theta_{E_8}(\tau,X),\qquad
 B(\tau,X)=\left.\frac14\partial_u^2\Theta_{E_8}(\tau,X+u\alpha)\right|_{u=0}.
$$
The internal doublet has roots $\pm u$ with $\int_{K3}u^2=-k$. Thus $B$ is the coefficient per instanton in $-\tfrac12\int_{K3}\Theta_{E_8}$. At $X=0$, Weyl symmetry averages $(w,\alpha)^2/4$ over each lattice shell to $(w,w)/16$. Hence
$$
 \Theta(\tau,0)=E_4,\qquad B(\tau,0)=\frac18 q\frac{dE_4}{dq}
 =\frac{E_2E_4-E_6}{24}.
$$
Increasing the first charge by one and decreasing the second by one gives the transfer series
$$
 \frac{E_4B(\tau,X)-B(\tau,0)\Theta(\tau,X)}{\Delta}.
$$
Let $F_m$ be the coefficient of $\operatorname{tr}_{56}X^m/(2m!)$ in this series, modulo products of positive-degree gauge invariants. Let $T_m$ be the coefficient of $\operatorname{tr}_{56}X^m/m!$ in $\Theta(\tau,X)$ in the same quotient.

| $m$ | $F_m$ | $T_m$ |
|---:|---|---|
| 2 | $1$ | $(E_2E_4-E_6)/144$ |
| 6 | $E_4$ | $0$ |
| 8 | $E_6$ | $12\Delta$ |
| 10 | $E_4^2$ | $0$ |
| 12 | $E_4 E_6$ | $-28E_4\Delta$ |
| 14 | $E_4^3-\frac{86400}{29}\Delta$ | $\frac{600}{29}E_6\Delta$ |
| 18 | $E_4^4+\frac{101260800}{1229}E_4\Delta$ | $-\frac{109200}{1229}E_4E_6\Delta$ |

For the first instanton number $k_1$ and $N=24-k_1-k_2$, the full wall coefficient relative to $\operatorname{tr}_{56}X^m/(2m!)$ is
$$
 \boxed{\displaystyle k_1 F_m-2\big(E_6+N B(\tau,0)\big)\frac{T_m}{\Delta}.}
$$
Indeed the numerator of the wall series is
$k_1E_4 B(\tau,X)+(k_2 B(\tau,0)-E_2E_4)\Theta(\tau,X)$.
Exchanging the two walls replaces $k_1$ by $k_2$. The two terms with $m=6,10$ depend only on the instanton number of the selected wall.

## Why two shells suffice

For a modular transformation with bottom row $(c,d)$ and $j=c\tau+d$, differentiate the theta transformation twice in $u$. The extra norm is $2u^2$. Thus $B$ evaluated at the transformed modulus and $X/j$ equals
$$
 j^6 e^{c(X,X)/(4\pi i j)}
 \left(B(\tau,X)+\frac{c}{4\pi i j}\Theta(\tau,X)\right).
$$
The inhomogeneous terms cancel in the transfer. Its numerator has no constant Fourier term, and the transfer vanishes at $X=0$. Multiplying by $e^{-(X,X)E_2/24}$ therefore leaves all its primitive coefficients unchanged. They are holomorphic modular forms of weights $m-2$. The same argument for $\Theta$ gives cusp forms $T_m$ of weights $m+4$ for $m>2$. In degree two use $\operatorname{tr}_{56}X^2=12(X,X)$ and the shell average.

Let $r_m$ be the ratio to $\operatorname{tr}_{56}X^m$ of the sum of $m$th powers on the $126$ roots of $E_7$, modulo products. Use $s_m$ for the analogous ratio on the $576$ weights of squared norm $7/2$ in the nontrivial dual coset. They are obtained by projecting $E_8$ charges with $(w,\alpha)=0$, $(w,w)=2$ and $(w,\alpha)=1$, $(w,w)=4$, respectively. The $56$ weights have $(w,\alpha)=1$, $(w,w)=2$ before projection.

The Jacobian of the seven traces on the $56$ at $(x_1,\ldots,x_7)=(1,2,4,8,16,32,64)$ has determinant $340$ modulo $1009$. Their degrees are the fundamental degrees of $E_7$, so the traces freely generate the invariant ring. Replacing row $m$ of this Jacobian by the gradient of a shell moment and dividing determinants extracts its primitive coefficient. The gradient of each product lies in the span of lower rows.

| $m$ | $r_m$ | $s_m$ | $[q]F_m$ |
|---:|---:|---:|---:|
| 2 | 3 | 24 | 0 |
| 6 | $-2$ | $-16$ | 240 |
| 8 | 10 | $-88$ | $-504$ |
| 10 | $-2$ | 224 | 480 |
| 12 | $-30$ | $-2088$ | $-264$ |
| 14 | $542/29$ | $-39344/29$ | $-65520/29$ |
| 18 | $-111658/1229$ | $96010816/1229$ | $102440640/1229$ |

The charge pairs $\pm1,\pm2$ in $B$ give primitive coefficients $1/2$ at $q$ and $s_m/2+2r_m$ at $q^2$, in units of $\operatorname{tr}_{56}X^m/m!$. Since $[q]B(\tau,0)=30$,
$$
 \begin{aligned}
 [q]T_m&=r_m+2,& [q^0]F_m&=1,\\
 [q]F_m&=s_m+4r_m+240-60(r_m+2)+24
       =s_m+144-56r_m .
 \end{aligned}
$$
In $\mathbb C[E_4,E_6]$ the only two-dimensional transfer spaces here have weights $12,16$. Subtracting $[q]E_4^3=720$ and $[q]E_4^4=960$ gives the displayed coefficients of $\Delta$ and $E_4\Delta$.

[Independent replay](primitive.py) · [Output](primitive.log). A separate parity sum over doubled $D_8^+$ coordinates computes the gradients of the theta series and its $SU(2)$ Hessian through $q^{11}$, testing the transfer through $q^{10}$.
