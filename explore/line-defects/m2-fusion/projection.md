# The scalar cubic from the weight-four graphs

Use [the two-parameter calculation](../../five-d-cs-costello/costello_branch.tex),
with $K$ in place of $N$. Write $[p_i p_j]$ for the determinant
of the two holomorphic momenta. Include $[p_0p_1]^3$ in each of
the symmetric colour tensors $D_3,S_{1,3},S_{0,3}$, whose traces
are respectively the trace of $X_0\{X_1,X_2\}$, the three
products of a single trace and a pair trace, and the product
of three single traces. With $\pi$ the traceless projection,
$$
 \pi^*D_3=D_3-\frac2K S_{1,3}+\frac4{K^2}S_{0,3}.
$$
In the projected expression
$$
\begin{aligned}
 J_3={}&\alpha\left(\frac{e^2}{24}
        +\frac{(2K^2+5)\hbar^2}{1920\pi^4}\right)\pi^*D_3\\
 &+\frac e6\left(\frac{e^2}8
        +\frac{(3K^2+10)\hbar^2}{1280\pi^4}\right)
                         (D_3-\pi^*D_3)+z'S_{0,3},\\
 &\boxed{\displaystyle z'=-\frac{e\hbar^2}{1280\pi^4}.}
\end{aligned}
$$
This corrects the assignment of the Laurent coefficient to $z'$
in part (iv) of the linked corollary. The branch equation and
the first two cubics are unchanged. The [single-line calculation](colours.md#bulk-coefficients)
recovers this scalar coefficient from ordered Wilson graphs.

## Direct test with two scalar inputs

Take colours $H,H,1,1$ with $H=\operatorname{diag}(1,-1,0,\ldots)$.
Every vertex on a scalar external leg needs a positive weight.
At four loops no such weights remain. At two loops only two
vertices of weight one contribute. If a vertex carries two
scalar leaves its only remaining flag is scalar and forces a
second positive vertex. In a nonzero two-loop core the scalar
leaves are at distinct vertices. In either case both couplings
agree with the ones in the ordinary Moyal cubic $eD/2$, where
$D$ has determinant power one. In the theta graphs only
the two stated shapes survive the heat and colour tests of
[the two-loop calculation](../../../deepen/moyal/theta_moyal.py).

The tree term $\{J_2,J_2\}$ has no scalar legs.
In $\{J_1,J_3\}$ the traceless tensors drop out. Indeed a
traceless vertex would require the other vertex to have two
scalar leaves and a traceless internal flag. The part with
$D_3-\pi^*D_3$ therefore vanishes by the classical Moyal Jacobi
identity at this weight. For the remaining term
$$
 \{D/2,S_{0,3}\}(H,H,1,1)=2K^2[p_0p_1][p_2p_3]^3.
$$

For a direct trace test keep just ribbons with both copies of
$H$ in one trace. Replace that trace by $2$ and every empty
or identity trace by $K$. Before canonicalizing cochains the
[exact coefficients](projection.log), divided by $K^2$ and
the common graph factor, are as follows. The triple of powers
refers to $[p_0p_1],[p_0p_2],[p_1p_2]$ in that order.

| shape | $(1,0,3)$ | $(1,1,2)$ | $(1,2,1)$ | $(1,3,0)$ | $(2,0,2)$ | $(2,2,0)$ |
|---|---:|---:|---:|---:|---:|---:|
| $(1,3,3)$ | $-73/945$ | $-31/135$ | $-31/135$ | $-73/945$ | $1/945$ | $-1/945$ |
| $(2,2,3)$ | $-43/1890$ | $-19/270$ | $-19/270$ | $-43/1890$ | $-1/945$ | $1/945$ |
| total | $-1/10$ | $-3/10$ | $-3/10$ | $-1/10$ | $0$ | $0$ |

Momentum conservation gives $[p_2p_3]=[p_0p_2]+[p_1p_2]$.
The ratio to the displayed tree tensor is $-1/20$.
The heat factor $\varepsilon\pi\nu=-1/(64\pi^4)$ gives
$$
 e z'+\frac{e^2\hbar^2}{1280\pi^4}=0.
$$
Cancel $e$ in the [polynomial ring](bulk.md) before specialization.
At $K=2$ with momenta $(1,0),(0,1),(1,0),(-2,-1)$ the full
residual in units of $e^2\hbar^2/\pi^4$ is $-3/320$ with
$+1/2560$ and zero with $-1/1280$.

## Independent change of basis

On the root with $\alpha=e/2$ at $\hbar=0$, the
[Laurent solver](../../../deepen/moyal/solve_laurent.py)
gives $(-1/40)(-1/64)=1/2560$ for the coefficient of
$e\hbar^2S_{0,3}/\pi^4$ in the unprojected basis. The two
projected terms already contribute
$$
 \frac4{K^2}\left(\frac{K^2}{6144}
   +\frac{2K^2+5}{3840}-\frac{3K^2+10}{7680}\right)
 =\frac3{2560}.
$$
The remaining coefficient is $(1-3)/2560=-1/1280$.
By [homogeneity and the two involutions](bulk.md) only $e^3$
and $e\hbar^2$ could occur in $z'$. The classical coefficient
of $e^3$ vanishes. Thus the subtraction determines the exact
coefficient on both branches. For real parameters the root
selected by $\alpha(e,0)=e/2$ is analytic separately on $e>0$
and $e<0$. At nonzero $\hbar$ its one-sided limits are
$\pm K|\hbar|/(16\pi^2)$.

[Graph replay](projection.py) · [Laurent table](../../../deepen/moyal/README.md).
