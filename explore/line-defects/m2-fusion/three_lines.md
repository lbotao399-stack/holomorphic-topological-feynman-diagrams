# Three distinct lines at the second transverse mode

For $z^2 h(w)X$ with polynomial $h$, the [transverse count](kernels.md#transverse-selection) forces exactly two vertices, three probes and no vertex derivatives in the term meeting all three lines. Write $p_i=w_i+u_i$ for the three holomorphic displacements with barred positions fixed. Use matrix symbols $H_i$ at the probes as in [the two-line comparison](coproduct.md). The coefficient of $u_i^{n_i}$ selects the jet $w^{n_i}$ on line $i$. Write the result as
$$
 \epsilon_1^2\sum_{\substack{(i,j,k)\\\text{cyclic orders of }(1,2,3)}}
 I_{ij,k}\operatorname{tr}(X[[H_i,H_j],H_k]).
$$
Jacobi makes the following difference and its rotations sufficient. On the simplex $\xi_i\ge0$, $\xi_1=1-\xi_2-\xi_3\ge0$, put $s=\xi_1p_1+\xi_2p_2+\xi_3p_3$. Then
$$
 \boxed{I_{12,3}-I_{23,1}
 =\frac{2\int h(s)\,d\xi_2\,d\xi_3}{(p_2-p_1)(p_3-p_2)}} .
$$
For $h(w)=w^n$ the numerator is
$$
 \frac{2}{(n+1)(n+2)}
 \sum_{\substack{i+j+k=n\\\text{nonnegative profile powers}}}p_1^i p_2^j p_3^k
$$
by the simplex beta integral.

## Heat integral

Use [the separated currents](separated.md). Direct the edges from the child vertex to probes 1 and 2, then to the output vertex, and from there to probe 3. Use the triples (third tail, first tail, second tail) and (input, third head, fourth tail). Take
$$
 C=\begin{pmatrix}-1&1&0&0\\-1&0&1&1\end{pmatrix}.
$$
For order $1,2,3$ the two signs $P,\chi$ are positive. Changing the order changes $P$ by the same sign as the real Gaussian coordinates relative to the gaps. The six chambers integrate to one. Put $A=p_2-p_1$, $B=p_3-p_1$, $\bar A_0=\bar w_2-\bar w_1$, $\bar B_0=\bar w_3-\bar w_1$ in this calculation. With edge times $t_i$ and $U=\det(C\operatorname{diag}(t)C^{\mathsf T})$, the two holomorphic blocks at unit transverse momentum have determinant
$$
 \frac{\bar A_0 t_4(\bar A_0 t_1-\bar B_0(t_1+t_2))}{16U^2}.
$$
The signed density multiplies this by $-2/U^2$, including the $z^2$ derivative. Take [precisions](kernels.md#two-ordered-vertices) $\alpha,\beta,\gamma,\delta=1/(4t_i)$ in edge order, $\rho=\gamma/(\gamma+\delta)$ and $\sigma=\gamma\delta/(\gamma+\delta)$. Set $(\alpha,\beta,\sigma)=S(\xi_1,\xi_2,\xi_3)$. The signed density becomes
$$
 2\rho S \bar A_0^2 \xi_1\xi_2((\xi_1+\xi_2)\bar B_0/\bar A_0-\xi_2)
 \,d\rho\,dS\,d\xi_2\,d\xi_3 .
$$
The output mean is $p_3+\rho(s-p_3)$. Put $r=B/A$, $b=\bar B_0/\bar A_0$. The exponential is $\exp(-SA\bar A_0 D)$ with
$$
 D=\xi_1\xi_2+rb\xi_1\xi_3+(1-r)(1-b)\xi_2\xi_3 .
$$
Before displacement $A\bar A_0 D$ is the sum of the three squared distances weighted by the corresponding products of simplex coordinates. Thus small complex displacements retain a uniform positive lower bound on its real part times the reciprocal of the sum of these products. The integrated absolute density grows at most inversely with distance to any corner, an integrable bound.

For each output probe $i$ put $h_i(s)=2\int_0^1\rho h(p_i+\rho(s-p_i))\,d\rho$. Integrating $S$ and rotating the labels gives, with $y=\xi_2$, $v=\xi_3$,
$$
 A^2(I_{12,3}-I_{23,1})=
 \int\frac{\xi_1 y((\xi_1+y)b-y)h_3(s)-yv(1-b)(y+vb)h_1(s)}{D^2}\,dy\,dv .
$$
Since $(s-p_i)h_i'(s)=2(h(s)-h_i(s))$, the integrand is the divergence in $(y,v)$ of
$$
 \frac{y(y+bv-1)}{rD}
 \left[\begin{pmatrix}-y\\1-v\end{pmatrix}h_3(s)+\begin{pmatrix}y\\v\end{pmatrix} h_1(s)\right].
$$
This vector is bounded at all corners. The flux at $y=0$ vanishes. At $v=0$ and $v=1-y$ the outward densities in $dy$ are $h_3(s)/r$ and $h_1(s)/(r(r-1))$. Each profile integrates to $2\int h(s)\,d\xi_2\,d\xi_3$ by coning the edge to the opposite vertex with Jacobian $\rho$. Adding gives the displayed difference.

## Independent algebra calculation

Take $g''=h$. In [the raising commutator](profiles.md#algebraic-coproduct) with primitive $g'$, the only contributions on three distinct lines pair the inverse square with the first transverse mode on a different pair. Its scalar factor after removing $\epsilon_1$ is
$$
 F_{ij}=\frac{g(p_j)-g(p_i)}{(p_j-p_i)^2}.
$$
Sharing line 1 gives $\operatorname{tr}(H_1[H_2,[H_3,X]])=\operatorname{tr}(X[[H_1,H_2],H_3])$. Sharing line 2 reverses the sign. The inverse square has coefficient $-2\epsilon_1$ and the commutator carries $1/2$. Thus the algebra gives
$$
 \frac{F_{23}-F_{13}}{(p_2-p_1)^2}
 -\frac{F_{31}-F_{21}}{(p_3-p_2)^2}
 =
 \frac{2}{(p_2-p_1)(p_3-p_2)(p_3-p_1)}
 \left(\frac{g(p_3)-g(p_2)}{p_3-p_2}
 -\frac{g(p_2)-g(p_1)}{p_2-p_1}\right).
$$
Integrating $g''(s)$ over the simplex gives the same expression after inserting the two edge denominators.

[Exact checks](three_lines.py) · [Replay](three_lines.log). Run with SymPy.

~~~sh
python3 -IB three_lines.py | cmp - three_lines.log
~~~
