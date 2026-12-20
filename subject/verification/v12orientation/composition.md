# Direct evaluations of Wang (4.7)

[Wang v4](README.md), `main.tex` 210–227, 459–500, 1782–1804, 2170–2209. All decorations vanish. Differences are head minus tail, edges numbered from one in the order displayed. Use $P_t=\pi^{-d}e^{-z\cdot y}d^dy$, $y=\bar z/(2t)$, with the [positive projective orientation](orientation.md#cube-and-projective-faces). The composition $C_A$ includes Wang's $(-1)^{(r-1)s}$ for $r$ inner and $s$ outer edges. Both dimensions are odd, so every printed coefficient $(-1)^{(d+1)\sigma}$ equals one.

Multiply each test below by a smooth compact bump equal to one near the relative origin and a smooth compact root density $g(Z)d^dZ\wedge d^d\bar Z$ of integral one. The derivative $\bar\partial\Phi$ is supported off the total diagonal. The whole-collapse integral is zero by the Gaussian limit. The iterated front integrals use only the indicated finite jets, by [Gaussian integration by parts](extension.md#complex-variables). In particular, all tests are compactly supported.

## A parallel pair in complex dimension one

Use vertex order $(0,1,2)$. Take $Z=z_2$, $x=z_0-Z$, $y=z_1-Z$, edges $(x-y,x-y,x,y)$, test $\frac12 x^2\,dx\wedge dy$. In this example $y$ is a relative coordinate. A tight inner graph has two vertices. Choosing just one of the parallel edges leaves the other with zero difference in the quotient. Its antiholomorphic differential is already occupied, and its time coefficient vanishes. The remaining candidates are $\{1,2\},\{3\},\{4\}$.

For $r$ parallel edges of difference $u$, put $S=\sum_{\substack{j=1,\ldots,r\\\mathrm{edges}}}t_j^{-1}$ and $\omega=\iota_E\bigwedge_jdt_j$. Selecting exactly one $d\bar u$ gives

$$
\begin{aligned}
\bigwedge_{j=1}^r P_{t_j}(u)
&=\frac{(-1)^{r-1}}{(2\pi)^r}
e^{-S|u|^2/2}\bar u^{r-1}d\bar u\wedge\omega\prod_jt_j^{-2},\\
\int_{\mathbb C}e^{-S|u|^2/2}\bar u^j u^k\,dA(u)
&=\mathbf{1}_{j=k}\,\pi j!(2/S)^{j+1},\\
\int_{P_r} S^{-r}\prod_j t_j^{-2}\,\omega&=\frac1{(r-1)!}.
\end{aligned}
$$

Here $P_r$ is the positive projective simplex. For the last equality substitute $X_j=1/(S t_j)$, whose absolute simplex Jacobian is $S^{-r}\prod_jt_j^{-2}$. Equivalently take $t_1=1$, differentiate the normalized inverse times and use the rank-one determinant formula. The image is the unit simplex with the first coordinate eliminated.

For $A=\{1,2\}$ put $u=x-y,\ v=y$. The outer differences are $u+v,v$. With $d\bar u$ occupied and at $\bar u=0$ their exterior contribution is that of two parallel $v$ edges. The inner derivative acts on both the test and the first outer exponential,

$$
\left.\partial_u\left[\frac{(u+v)^2}{2}e^{-u\bar v/(2t_3)}\right]\right|_{u=0}
=v-\frac{v^2\bar v}{4t_3}.
$$

The remaining $v$ moment gives $1-X_3$. Reordering $d\bar u\,\omega_A\,d\bar v\,\omega_B\,du\,dv$ to $d\bar u\,du\,d\bar v\,dv\,\omega_A\,\omega_B$ is even, the composition sign is positive and $(2\mathrm i)^2=-4$. Thus

$$
C_{\{1,2\}}=-\frac4{\pi^2}\int_0^1(1-X_3)\,dX_3=-\frac2{\pi^2}.
$$

For $A=\{3\}$ one sets $x=0$, giving zero. For $A=\{4\}$ take $u=y,\ v=x$. The three outer differences all reduce to $v$. The odd permutation moving $du$ past $d\bar v$ cancels $dx\,dy=-du\,dv$. The second derivative of $v^2/2$ is one. Therefore

$$
C_{\{4\}}=-\frac4{\pi^2}\frac1{2!}=-\frac2{\pi^2},
\qquad
\text{printed RHS}=-\frac4{\pi^2},\qquad
\text{LHS}=0 .
$$

## A simple graph in complex dimension three

Use vertex order $(0,1,2,4,5,6,3)$. Take $Z=z_3$ and use vector differences

$$
\begin{aligned}
(u_1,u_2,u_3)&=(z_0-z_3,z_1-z_0,z_2-z_1),\\
(v_1,v_2,v_3)&=(z_4-z_3,z_5-z_4,z_6-z_5),\\
\text{edges}&=(u_1,u_2,u_3,-u_1-u_2-u_3,\ v_1,v_2,v_3,u_1-v_1-v_2-v_3),\\
\Phi_{\rm rel}&=u_1^1 u_2^2 u_3^3 v_1^1 v_2^2 v_3^3\,d^9u\wedge d^9v .
\end{aligned}
$$

Superscripts denote components. This is the simple theta graph of path lengths $1,3,4$. Proper tight pieces have one, four or seven edges. Removing one edge still leaves seven incident vertices, excluding a tight seven-edge piece. The four-cycle is unique. Contracting one of its edges leaves a triangle, whose nine edge differentials have rank at most $3(3-1)+3-1=8$. Contracting edge $5,6$ or $7$ kills the corresponding test factor. Only the four-cycle and edge $8$ remain.

### Four-cycle

For ordered differences $(u_1,u_2,u_3,-u_1-u_2-u_3)$ write $y_j$ for the Schwinger edge coordinate and $\xi_i=y_i-y_4$ for $i=1,2,3$. At fixed $\xi$, with $\alpha_j=t_j/\sum_{\substack{k=1,\ldots,4\\\mathrm{edges}}}t_k$,

$$
y_4=-\sum_{\substack{i=1,2,3\\\mathrm{first\ three\ edges}}}\alpha_i\xi_i,
\qquad
\bigwedge_{j=1}^4 d^3y_j=
d^9\xi\wedge\det(\xi_1,\xi_2,\xi_3)\,d\alpha_2\,d\alpha_3\,d\alpha_4 .
$$

The determinant of derivatives gives one on $u_1^1u_2^2u_3^3$. All three derivatives must hit this monomial, leaving a second identical four-cycle on $v$. Each simplex contributes $1/6$. The order $d^9\bar u\,\omega_A\,d^9\bar v\,\omega_B\,d^9u\,d^9v$ moves to the two spatial blocks followed by $\omega_A\,\omega_B$ with even parity. The two complex orientations give $(-1)^{2\binom92}=1$ and Wang's composition sign is $(-1)^{3\cdot4}=1$. Hence

$$
C_{\{1,2,3,4\}}=(2\mathrm i)^{18}\pi^{-6}\left(\frac16\right)^2
=-\frac{2^{18}}{36\pi^6}.
$$

### Edge eight

Take $h=u_1-v_1-v_2-v_3$, $w=(u_1,u_2,u_3,v_1,v_2)$. The change $d^9u\,d^9v=d^3h\,d^{15}w$ has positive sign. The one-edge front sets $h=0$. The remaining test polynomial and the seven edge differences are

$$
\begin{aligned}
f&=u_1^1u_2^2u_3^3v_1^1v_2^2(u_1^3-v_1^3-v_2^3),\\
z_e&=(u_1,u_2,u_3,-u_1-u_2-u_3,v_1,v_2,u_1-v_1-v_2)_e .
\end{aligned}
$$

Set $t_1=1$, with positive measure $dt_2\cdots dt_7$. Let $\xi$ be the five coefficients of $w$ in the edge pairing $\sum_{\substack{e=1,\ldots,7\\\mathrm{edges}}} z_e\cdot y_e$. With $a=y_4$, $b=y_7$ the map of edge variables has determinant $+1$,

$$
(y_1,\ldots,y_7)=(\xi_1+a-b,\xi_2+a,\xi_3+a,a,\xi_4+b,\xi_5+b,b).
$$

Use $p=t_2+t_3+t_4$, $q=t_5+t_6+t_7$, $\Delta=p+q+pq$. The two weighted cycle equations and their fixed-$\xi$ differential are

$$
\begin{aligned}
\begin{pmatrix}1+p&-1\\-1&1+q\end{pmatrix}\binom ab
&=\binom{-\xi_1-t_2\xi_2-t_3\xi_3}{\xi_1-t_5\xi_4-t_6\xi_5},\\
\begin{pmatrix}1+p&-1\\-1&1+q\end{pmatrix}\binom {da}{db}
&=-\binom{y_2dt_2+y_3dt_3+y_4dt_4}{y_5dt_5+y_6dt_6+y_7dt_7},\\
d^3a\wedge d^3b\big|_\xi
&=\frac{\det(\xi_2,\xi_3,a)\det(\xi_4,\xi_5,b)}{\Delta^3}\,dt_2\cdots dt_7 .
\end{aligned}
$$

Let $D_{ijk}=\det(\partial_{w_i},\partial_{w_j},\partial_{w_k})$, with each column ordered by complex direction. In the numerator times $\Delta^2$, replace $\xi$ by holomorphic derivatives to obtain

$$
(-qD_{231}-t_5D_{234}-t_6D_{235})
(pD_{451}-t_2D_{452}-t_3D_{453})f
=-p(q+t_5).
$$

Indeed $D_{231}D_{451}f=D_{234}D_{451}f=1$. Every other product vanishes. At fixed $p,q$ the two simplex volumes are $p^2/2,q^2/2$ and the mean of $t_5$ is $q/3$. The remaining integral follows from $q=pz/(1+p)$,

$$
\begin{aligned}
-\frac13\int_0^\infty\int_0^\infty\frac{p^3q^3\,dq\,dp}{(p+q+pq)^5}
&=-\frac13\int_0^\infty\frac{p^2\,dp}{(1+p)^4}
\int_0^\infty\frac{z^3\,dz}{(1+z)^5}
=-\frac1{36}.
\end{aligned}
$$

Moving $d^3h$ across $d^{15}\bar w$ and the six projective times has odd parity. The two complex orientations contribute $(-1)^{\binom32+\binom{15}2}=1$. Thus

$$
C_{\{8\}}=-(2\mathrm i)^{18}\pi^{-6}\left(-\frac1{36}\right)
=-\frac{2^{18}}{36\pi^6},
\qquad
\text{printed RHS}=-\frac{131072}{9\pi^6},
\qquad \text{LHS}=0 .
$$

The extra $(-1)^{drs}$ changes the singleton sign alone in each test with a nonzero summand. Both corrected sums vanish. [Replay](composition.py) · [log](composition.log).
