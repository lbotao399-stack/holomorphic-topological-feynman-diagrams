# The two-loop insertion of the one-loop holomorphic Chern–Simons anomaly

For pure holomorphic Chern–Simons theory on $\mathbb C^3$, all five rooted two-loop graphs give $Q_2O_1$ at arbitrary conserved external momenta. The direct contraction gives $Q_2O_1+Q_0O_3=0$ coefficientwise in the formal $\mathfrak{gl}_N$ and $\mathfrak{so}_N$ trace tensors. In particular it applies to $\mathfrak{sl}_N$ with the fundamental trace form, since its orthogonal central complement in $\mathfrak{gl}_N$ decouples.

For the ordered five plane waves $x_i e^{p_i\cdot z}$, $i=0,\ldots,4$, let $x_i$ be their Lie-algebra elements and let the five holomorphic covectors $p_i$ sum to zero. The result in the normalization of the [anomaly calculation](../REPORT.md) is

$$
(Q_2 O_1)(x_0e^{p_0\cdot z},\ldots,x_4e^{p_4\cdot z})=
\frac{3}{64\pi^9}
\sum_{\substack{0\le i<j\le4\\\mathrm{external\ pairs}}}
(-1)^{i+j-1}\det(p_i+p_j,p_k,p_l)^3\,
T_3([x_i,x_j],x_k,x_l,x_m).
$$

Here $k<l<m$ are the three remaining labels. $T_3$ is the symmetric polarization of the three-loop quartic in [§3](../REPORT.md#3-t_3-results). The classical differential sends $C$ to $[C,C]/2$, while $\omega_3=-3\Delta^3T_3/(64\pi^9)$ with $\Delta$ the determinant of the first three of its four momenta. These fix the sign of $Q_0O_3$.

## Direct insertion

The one-loop vertex on four waves has coefficient $24\Delta T_1/(8\pi^3)$, where $T_1(X,X,X,X)=\operatorname{Tr}_{\rm ad}((\operatorname{ad}X)^4)/48$. The operator $Q_2$ supplies five ordinary cubics and seven internal edges. Every proper cycle needs at least four edges. Removing bridges or splitting at an articulation would require two such cycles on at least eight edges. Suppressing bivalent vertices therefore leaves three paths between the same endpoints. The path lengths sum to seven, and the two shortest sum to at least four. This gives $(1,3,3)$ and $(2,2,3)$.

Use vertices $0,5$ for the common endpoints. For $(1,3,3)$ the paths in order are $05,0125,0345$. For $(2,2,3)$ they are $015,025,0345$. Each edge points along its path. For each root orbit in the table below, put its least vertex last and keep the other vertex labels in increasing order. The ordinary bivalent vertices carry the external waves in that order. The remaining external waves are spectators at the quartic root.

For a root of degree $r$, take the $r$ incident currents in edge order, with positive sign into the root, and append the $4-r$ spectator momenta. Kirchhoff conservation makes the sum of these four momenta zero. Insert the determinant of the first three into the unintegrated two-loop kernel. This follows by differentiating the edge displacement exponential at the root. Each of its three derivatives acts before the Schwinger integrations. [Current and displacement conventions](../../../../code/htk/CONVENTIONS.md)

Choose the first three external momenta to be the coordinate covectors and write the fourth as $(u,v,w)$. The fifth is then $(-1-u,-1-v,-1-w)$. For each root the following is the full scalar integral before color, signs from the ordered contractions, and symmetry factors.

| Paths | Root orbit | Rooted automorphism order | Ordered Wick sign | Integrated scalar |
|---|---|---:|---:|---|
| $(1,3,3)$ | $\{0,5\}$ | 2 | $-1$ | $\big[(3w+1)(u^2-3uv+v^2)+(v-3u)(w^2+3w+1)\big]/5760$ |
| $(1,3,3)$ | $\{1,2,3,4\}$ | 1 | $+1$ | $(-2u-5v+7w)/8640$ |
| $(2,2,3)$ | $\{0,5\}$ | 2 | $-1$ | $-(u-v)\big[(3w+1)(u+v)+7w^2+18w+6\big]/8640$ |
| $(2,2,3)$ | $\{1,2\}$ | 2 | $+1$ | $(v-w)/4320$ |
| $(2,2,3)$ | $\{3,4\}$ | 2 | $+1$ | $(-u-v+2w)/8640$ |

The two-loop density has two cycle rows per holomorphic direction. On any ray for the fourth momentum, choose coordinates with that ray along the first axis. Varying its length changes only two rows of the density determinant and one row of the inserted determinant. The degree is therefore at most three. The simplex moments on the 20 integer triples $u,v,w\ge0$, $u+v+w\le3$, determine all coefficients. The evaluation matrix is invertible over $\mathbb Q$ and the integrals at each node come directly from the root currents. [Five complete kinematic polynomials and two further controls per root](kinematics.json)

For general momenta multiply the table by $\det(p_0,p_1,p_2)^3$ and substitute the three Cramer coordinates of $p_3$ in the first three covectors. The cubic degree clears all denominators. This polynomial extension includes $\det(p_0,p_1,p_2)=0$. The two additional direct integrations per root include one such point with nonzero three-dimensional momentum span.

At each ordinary cubic, contract $f(X,Y,Z)=\operatorname{tr}(X[Y,Z])$ in incoming, output, outgoing order. The quartic color is the symmetric four-linear $T_1$. Contract all seven internal edges with the inverse trace form. Multiply by the table's Wick sign, $-(-1)^{r(r-1)/2}$, and the reciprocal of the rooted automorphism order times $1/(4-r)!$. The minus converts the two-loop engine kernel to the signed source integral. The other sign orders the $r$ left derivatives on the polarized quartic. Finally alternate over the five external labels and multiply by $24/(8\pi^3)^3$. This computes the left side solely from the one-loop vertex. [Ordered contractions](../../../six-d-Q3/README.md#ordered-wick-weights) · [Full trace assembly](ward.py)

## Independent color calculations

For $\mathfrak{gl}_N$, expand each adjoint action in $T_1$ as left multiplication minus right multiplication and every bulk bracket as a commutator. The inverse trace form joins matrix half-edges. Each closed index loop contributes $N$. On the other side, polarize the independently tabulated $T_3$, insert the ten classical brackets, and expand the traces. Every coefficient of every power of $N$ and cyclic trace word cancels at the full 20-point interpolation set. The generic additional momentum control has 168 nonzero coefficients on each side. [General linear verification](ward.json)

For $\mathfrak{so}_N$ in the defining orthogonal basis, the trace on $\bigwedge^2$ gives $48T_1=(N-8)\operatorname{tr}(X^4)+3(\operatorname{tr}X^2)^2$. Each cubic is $2\operatorname{tr}(XYZ)$. The inverse trace form pairs the two index lines directly with weight $1/2$ and in the reversed pairing with weight $-1/2$. Equivalently, for matrix entries $ij,kl$ its two terms are $(\delta_{il}\delta_{jk}-\delta_{ik}\delta_{jl})/2$ in this orthonormal basis. Reversing a trace of $s$ skew matrices gives $(-1)^s$. Contracting all nine three-loop graphs in these rules gives the rank polynomial

$$
T_3(X,X,X,X)=
\frac{(N-8)(N-5)(N+4)}{829440}\operatorname{tr}(X^4)
-\frac{N^2-11N+36}{276480}(\operatorname{tr}X^2)^2 .
$$

The $\zeta(3)$ coefficient cancels identically. The separate two-loop insertion agrees with the classical variation of this result in every formal trace coefficient. The additional generic momentum control has 78 nonzero coefficients. [Nine individual graph colors and orthogonal verification](orthogonal.json)

At $N=5$ the quartics at one and three loops are

$$
T_1=-\frac{\operatorname{tr}X^4}{16}+\frac{(\operatorname{tr}X^2)^2}{16},
\qquad
T_3=-\frac{(\operatorname{tr}X^2)^2}{46080}.
$$

For two skew $2\times2$ rotation blocks with coefficients $(1,0)$ and $(1,1)$, the pairs $(\operatorname{tr}X^4,(\operatorname{tr}X^2)^2)$ are $(2,4)$ and $(4,16)$. Their determinant is $16$. Thus $\mathfrak{so}_5$ has an independent primitive quartic at one loop which drops out at three loops. For $\mathfrak{so}_8$ both quartics factor through the squared quadratic trace. Cancellation in the open–closed theory still requires the Kodaira–Spencer exchange graphs.

## Two five-point matrix elements

At $(u,v,w)=(1,2,3)$ choose the ordered $\mathfrak{sl}_2$ colors $E_{12},E_{21},H,H,H$, where $E_{ij}$ are matrix units and $H=E_{11}-E_{22}$. For $\mathfrak{so}_8$ take $L_{12},L_{23},L_{13},L_{45},L_{45}$ with $L_{ij}=E_{ij}-E_{ji}$. Direct contraction in the Lie-algebra bases gives the five graph contributions in units $24/(8\pi^3)^3$.

| Graph and root representative | $\mathfrak{sl}_2$ | $\mathfrak{so}_8$ |
|---|---:|---:|
| $(1,3,3)$, 0 | $5/162$ | $1/2880$ |
| $(1,3,3)$, 1 | $-1/54$ | $-1/4320$ |
| $(2,2,3)$, 0 | $-7/486$ | $-7/25920$ |
| $(2,2,3)$, 1 | $-1/243$ | $-1/12960$ |
| $(2,2,3)$, 3 | $-1/162$ | $-1/8640$ |
| Sum | $-1/81$ | $-1/2880$ |

The resulting physical coefficients are $-1/(1728\pi^9)$ and $-1/(61440\pi^9)$. The matrix replay retains the spectator colors, constructs the adjoint matrices from the brackets, and contracts every distinct external assignment against the inverse Gram matrix. [Matrix contractions](matrix_controls.json)

## Replay

From this directory run the following with Python, NumPy, SymPy and NetworkX.

~~~sh
python3 kinematics.py
python3 ward.py
python3 orthogonal_check.py
python3 matrix_controls.py
~~~
