# Absolute four-dimensional gauge triangle

Use the [LLC](../../../sources/LLC_main.tex) spinors at lines 143–149, cubic interactions at 1275–1281, pairing at 1565–1575, heat kernel at 1600–1606 and propagator at 1932–1937. The computation fixes the sign in the zero-form ghost expression (6.10) directly from these data. It does not require the component BV identification examined [separately](../../verification/v12twist/diagnostic.md).

## Three heat faces

Put vertex 3 at zero. In edge order $12,13,23$ use times $a,b,c$ respectively, with one equal to $\varepsilon$. Write $u_v$ for the two **lower** dotted components of $x_v^-$. In the order $dx_1^{-\dot+},dx_1^{-\dot-},dx_2^{-\dot+},dx_2^{-\dot-}$ the three propagator numerators have rows
$$
(u_1-u_2,-u_1+u_2),\qquad(u_1,0),\qquad(0,u_2).
$$
Replacing one row by the two heat rows for that difference gives the three determinants
$$
\det(u_1,u_2),\qquad-\det(u_1,u_2),\qquad\det(u_1,u_2).
$$
The cut signs are $+,-,+$. Each integrated vertex contributes $-8$ from $\Omega\wedge d^2x^-$. For the two holomorphic waves with lower dotted momenta $\lambda_1,\lambda_2$ the Gaussian matrix on vertex labels is
$$
M=\begin{pmatrix}
1/a+1/b&-1/a\\
-1/a&1/a+1/c
\end{pmatrix},\qquad
\det M=\frac{a+b+c}{abc}.
$$
The mean of the two lower rows is $2M^{-1}(\lambda_1,\lambda_2)^{\rm T}$ by completing the square. The covariance of two antiholomorphic entries vanishes by simultaneous phase rotation. Hence for the cut time $t_j$ the coefficient of $\lambda_{1,+\dot a}\lambda_{2,+}{}^{\dot a}$ is
$$
(-8)^2\left(-\frac1{32\pi^2}\right)^3
\frac{t_j}{(abc)^3}
\frac{(2\pi)^4}{(\det M)^2}\frac{4}{\det M}
=-\frac{t_j}{8\pi^2(a+b+c)^3}.
$$
Writing $R=L/\varepsilon$ and dividing both uncut times by $\varepsilon$ gives
$$
\int_1^R dx\int_1^R dy\,\frac1{(1+x+y)^3}
=\frac16-\frac1{2+R}+\frac1{2+4R}.
$$
The sum of three faces at fixed $L>0$ tends to $-1/(16\pi^2)$ including the prefactor. The same change of spinor variables gives the descendant factor in LLC (6.37), row B27. Indeed $\bar\theta^{\dot a}=dx^{-\dot a}/4$ in the inhomogeneous field, so its linear part is
$$
A^{(1)}(x)[L]=\frac{dx^{-\dot a}}4
\left.\frac{\partial_L A(x,\bar\theta)[L]}{\partial\bar\theta^{\dot a}}\right|_{\bar\theta=0}.
$$
A differential of odd total degree passes this exterior coordinate with a minus. This accounts for the relative sign in the component descent equation, assuming the stated inhomogeneous descent.

## B7, B9, B10 · Ordered contractions

In the triangle on three interaction vertices every one must supply an antifield. Orient an edge from its antifield. The out-degree is one, so the orientation is a three-cycle. A matter vertex must point to another matter vertex, since $\beta$ contracts with $\gamma$. Only the pure gauge and pure matter cycles remain. In the gauge cycle each vertex's two ghost choices remove the $1/2$ of the cubic, since interchanging them reverses both the structure tensor and the odd derivative. Both orientations give the symmetrized adjoint trace. Transposition of three antisymmetric adjoint matrices annihilates it.

After omitting even letters, write the matter word as $c_1\beta_1 c_2\beta_2 c_3\beta_3$ in vertex order. The indices on this word label copies. The Wick derivatives act in order $23,13,12$. With the last three minus signs in each computation coming from the three inverse matter pairings, the two signs are
$$
\begin{array}{c|c|c}
\text{removed }\beta\text{ copies}&\text{successive left signs}&\text{total}\\ \hline
2,3,1&-,+,-&-1\\
3,1,2&-,-,+&-1
\end{array}
$$
The cycles give $\operatorname{Tr}_R(t_Bt_Ct_A)$ and $\operatorname{Tr}_R(t_Ct_Bt_A)$, now with $R$ the matter representation. The rooted ghost crosses two ghosts. Restoring the two output derivatives $\lambda_{v,+\dot a}\mapsto-\partial_{v,+\dot a}/2$, one gets
$$
\begin{aligned}
Q_1\mathcal I
&=\frac1{2!}(-ig)^3(-1)
\left(-\frac1{16\pi^2}\right)\left(-\frac12\right)^2
\operatorname{Tr}_R(t_A\{t_B,t_C\})
c^A(\partial_{+\dot a}c^B)(\partial_+{}^{\dot a}c^C)\\
&=\frac{ig^3}{128\pi^2}
\operatorname{Tr}_R(t_A\{t_B,t_C\})
c^A(\partial_{+\dot a}c^B)(\partial_+{}^{\dot a}c^C).
\end{aligned}
$$
For a single $U(1)$ with charges $1,1,1,-3$ the trace is $2(3-27)=-48$. The coefficient is $-3ig^3/(8\pi^2)$ despite the vanishing linear charge sum.

At tree level the $bcc$ square vanishes by Jacobi, and the $c\gamma\beta$ terms reduce to $[t_A,t_B]-iC^D{}_{AB}t_D=0$. The square of $\bar W$ has no pairing. The cross term is twice the variation of $\bar W$ under
$$
Q_0\gamma_i=-igc^A(t_A)^j{}_i\gamma_j,\qquad
Q_0 w^B_{\dot a}=-gc^A C^B{}_{AC}w^C_{\dot a}
$$
by differentiating $Q_0c^B=-gC^B{}_{AC}c^Ac^C/2$. Thus it vanishes for invariant $\bar W$. The Dolbeault term is an integrated total derivative. At $n\ge2$ even $n+2$ interaction vertices cannot supply the $2n+1$ required antifields since $n+2-(2n+1)=1-n<0$. Under the cubic trace condition the master equation follows at every order.

Run `python3 -B triangle.py | cmp - triangle.log`. The [replay](triangle.log) checks all heat determinants, the two integrations, all edge orders of both cycles and 793 colour triples. The [selection proof](selection.md) also applies to polynomial input jets.
