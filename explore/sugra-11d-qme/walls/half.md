# The closed hexagon at each end of the slab

Use the product heat gauge on $\mathbb C^5\times I$, $I=[0,1]$. Test the one-loop hexagon on six tangential divergence-free vector inputs, of real form degree zero, with arbitrary smooth interval profiles. In the same complex orientation at both ends its local anomaly is one half of the Type I closed hexagon at each end.

## The bulk fields in the loop

In [Raghavendran, Saberi and Williams, (4), (7), (9), (13), §5.5](https://arxiv.org/pdf/2111.03049) the quadratic action contains
$$
 \int^\Omega \left[
 \beta(\bar\partial+d_I)\nu+
 \gamma(\bar\partial+d_I)\mu+\beta\partial_\Omega\mu\right].
$$
Use their nonpolynomial presentation (7). The interactions are
$$
 \frac12\int^\Omega \frac{\mu^2\vee\partial\gamma}{1-\nu}
 \quad\text{and}\quad
 \frac g6\int\gamma\wedge\partial\gamma\wedge\partial\gamma .
$$
Here $\partial_\Omega$ is the holomorphic divergence. The two additional linear arrows $\mu\to\nu$ and $\beta\to\gamma$ preserve the respective absolute and relative interval complexes. They anticommute with the product gauge fixing $\bar\partial^*+d_I^*$ by the tensor signs and commutation of constant derivatives. The resulting heat operator is the sum of the Dolbeault and interval Laplacians, diagonal in the field species. On the interval use the absolute heat kernels for $(\mu,\nu)$ and relative heat kernels for $(\gamma,\beta)$, as required by $\gamma|_{\partial I}=\beta|_{\partial I}=0$. In real degrees zero and one respectively these are Neumann and Dirichlet on the absolute side, Dirichlet and Neumann on the relative side. The wedge pairing matches each absolute mode with its complementary relative mode.

An internal edge consumes one potential from the pair $(\gamma,\beta)$. For a one-loop graph the numbers of edges and vertices agree. The first interaction supplies one potential per vertex, the second three. No potential is external, so the second cannot occur. No interaction supplies a $\beta$, hence no $\nu$ can be internal, and no $\nu$ is external. Only $\mu^2\vee\partial\gamma/2$ remains. The bilinear $\beta\partial_\Omega\mu$ was already included in the free differential. This argument does not apply unaltered to presentation (6), which has a second cubic.

On the six-cycle with one heat edge and five propagators, every interval heat kernel paired by the inverse wedge pairing supplies one real leg. Choosing $d_I^*$ instead of $\bar\partial^*$ loses one. All six vertex integrations require a real leg, so only the tangential adjoints survive. The holomorphic multiplier at a vertex with vector $v_i$, momentum $p_i$ and outgoing current $y_i=y_{i-1}+p_i$ is, up to the common choice of direction,
$$
 w\longmapsto\iota_{y_i}(v_i\wedge w)
       =y_i(v_i)w-y_i(w)v_i .
$$
It lands in $\ker y_i$. On $\ker y_{i-1}$ it is $y_i(v_i)1-v_i\otimes p_i$. The cyclic trace is therefore the constrained trace. In particular the scalar quotient is already removed in the bulk calculation.

## Interval supertrace

Follow the $\mu$ line, using the dual $\gamma$ endpoint of each edge. Relative to its real degree-zero contribution, real degree one reverses its parity, giving the minus sign of the loop supertrace. Equivalently, pair the cosine modes of $\mu$ with cosine modes of $\gamma\,dt$ and the sine modes of $\mu\,dt$ with sine modes of $\gamma$. The latter pair is parity reversed. The tangential interaction and pairing use the same wedge multiplication. With constant profiles, the positive modes cancel in pairs. The cosine zero mode pairs with $dt$ of integral one, giving precisely the kernel and interaction of (82). This also fixes the overall sign. Writing the already directed trace backwards does not add another loop.

Write $N_u,D_u$ for the scalar Neumann and Dirichlet kernels of the interval at heat time $u$. For edge times $u_j>0$ of sum $U$ and cyclic positions $s_7=s_1$, the interval factor is integration of the product of the six profiles against
$$
 \left(\prod_{j=1}^6 N_{u_j}(s_j,s_{j+1})
       -\prod_{j=1}^6 D_{u_j}(s_j,s_{j+1})\right)\,ds_1\cdots ds_6 .
$$
The relative sign can also be read off before integration. In one cyclic direction the interval edge factor, up to its uniform pairing convention, is $N_{u_j}\,ds_{j+1}-D_{u_j}\,ds_j$. Any mixed choice in the sixfold wedge repeats a differential. The two remaining determinants have signs $(-1)^5$ and $(-1)^6$. Dividing by the sign of the zero-mode term leaves the displayed difference.

This is a positive measure since $0\le D_u\le N_u$. Its mass is $\operatorname{Tr}N_U-\operatorname{Tr}D_U=1$ by the common positive spectrum. Each marginal is the same by the semigroup law. For $h_u(x)=e^{-x^2/(4u)}/\sqrt{4\pi u}$ the image formula gives
$$
 (N_U(s,s)-D_U(s,s))\,ds
 =2\sum_{m\in\mathbb Z}h_U(2s+2m)\,ds
 \ \longrightarrow\ \tfrac12(\delta_0+\delta_1).
$$
For any adjacent pair the image formula also gives
$$
 |s-t|^2 N_u(s,t)\le 5u N_{2u}(s,t).
$$
Indeed each image distance $|s\pm t+2m|$ is at least $|s-t|$, and $x^2 h_u(x)/h_{2u}(x)$ has maximum $8\sqrt2 u/e<5u$. Thus the expected squared separation is bounded by
$$
 5u_j\operatorname{Tr}N_{U+u_j}
 \le 5U\left(1+\frac1{2\sqrt{\pi U}}\right).
$$
The bound forces every limit onto the full diagonal, uniformly in the time fractions. The measure therefore tends to equal half masses at the two constant endpoint configurations. The tangential six-wheel integral has bounded current polynomials on the time simplex. With one marked time $\epsilon$, rescaling the other five by $\epsilon$ leaves the integrable density $(1+\sum x_j)^{-6}$ on $[1,\infty)^5$, so the limit passes through the time integral.

The half is a local endpoint coefficient in this projection. It uses the free boundary conditions of §5.5. The construction of a coupled gauge boundary condition does not follow from the classical slab equivalence.
