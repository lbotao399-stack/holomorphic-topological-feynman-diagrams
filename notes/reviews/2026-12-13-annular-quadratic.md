# Independent audit of the 25 quadratic annulus marks

The [marked annulus calculation](../../explore/twisted-holography-N4/annular-ward/quadratic.md)
passes two independent tests. The first evaluates the normal diagonal
directly on the resolution. The second checks the resulting table
against the pinned component convention. The latter uses the boundary
answer only for comparison. The annulus normalization itself comes
from the [heat calculation](2026-12-13-annular-heat.md).

## Resolved trace

Write $m_i$ for exterior multiplication on the three-generator Koszul
resolution and $\theta_i$ for contraction. Then $[m_i,-]_{\rm gr}$
commutes in the graded sense with the differential on endomorphisms,
since $[m_i,\sum w_j\theta_j]_{\rm gr}=w_i$ is central. In particular
the translations preserve the resolution before taking cohomology.

For subsets $a,b$ of the three indices, insert the matrix taking the
ordered contraction monomial $b$ to $a$ and killing the rest.
Differentiate in the indices of $b$ in ascending order using
$[m_i,-]_{\rm gr}$, remove positive residual degrees by
$\prod_i(1-\theta_i[m_i,-]_{\rm gr})$, then multiply on the left by
$\theta_a$. Denote the result by $M_{ab}$. For arbitrary ordered
products $L_u,R_v$ of left and graded right contraction generators
the replay computes
$$
 \operatorname{Str}_{\operatorname{End}K}(M_{ab}L_uR_v\,r)
 =r^a\prod_{i=1}^3(1-r_i^{-1})
  \operatorname{Str}_{\Lambda(\theta)}(M_{ab}L_uL_v).
$$
Here $r^a=\prod_{i\in a}r_i$. On the left the basis is the original
matrix units $|s\rangle\langle t|$ of the resolution $K$, with weight
$r^t/r^s$ and trace sign $(-1)^{|s|+|t|}$. On the right a graded
right generator equals exterior multiplication. This checks all
$8^4=4096$ identities as Laurent polynomials in independent variables,
including $64$ nonzero ones. The normal diagonal contributes the
inverse product, and compensating by $r^{-a}$ removes the remaining
rotation. This verifies the marked trace also for off-diagonal
matrices, without assuming that the mark is geometric.

## Superfield and physical signs

Use $A=\mathrm i g c$, $B=b/(\mathrm i g)$ and
$P(X,Y)=\operatorname{Tr}((\partial_{+\dot a}X)
(\partial_+{}^{\dot a}Y))$. For each cyclic $(i,j,k)$ the
[even superfield derivative](../../sources/LLC_main.tex#L4790)
has components
$$
 DA=\theta_1\theta_2\theta_3,\quad D\gamma^i=-\theta_j\theta_k,\quad
 D\beta_i=-\theta_i,\quad DB=-1.
$$
The [undifferentiated one-loop operator](../../sources/LLC_main.tex#L4021)
has ordered prefactor $-1/(128\pi^2)$ after putting the structure
constants in the same orientation. Their trace contraction is
$N\delta_{DE}$. The two derivatives are even, so the two assignments
give identical terms with the trace metric included. Consequently
$$
 \frac{64\pi^2}{N} Q_1\operatorname{Tr}(XY)
 =-[\theta_1\theta_2\theta_3]P(C,C)(DX)(DY).
$$
The brackets select the ordered top exterior coefficient. With
$P(Y,X)=-(-1)^{|X||Y|}P(X,Y)$, direct multiplication gives
$$
\begin{aligned}
P(C,C)={}&P(A,A)-2\sum_i\theta_i P(A,\gamma^i)\\
 &+2\sum_{\rm cyc}\theta_j\theta_k
       (P(\gamma^j,\gamma^k)-P(A,\beta_i))\\
 &-2\theta_1\theta_2\theta_3
       \left(P(A,B)+\sum_iP(\gamma^i,\beta_i)\right).
\end{aligned}
$$
This reproduces all coefficients in the annulus table. The
translation anticommutator there is taken on the full ghost algebra,
as required for the pairing between $A$ and $B$. Passing to
gauge-invariant inputs without $c$ afterwards is valid since the
translation cannot introduce $c$. The ordered spatial determinant
times the two cubic phases, source trace and symmetry factor gives
$(-1/(16\pi^2))\,\mathrm i^2\tau/2=\tau/(32\pi^2)$, consistent
with the raw factor $2N$ in the original triangle test.

The [independent replay](2026-12-13-annular-quadratic.py) gives
[25 rows, 13 nonzero, rank eight](2026-12-13-annular-quadratic.json).
Here g1 through g3 denote $\gamma^i$ and b1 through b3 denote $\beta_i$.
A single non-null Cartan generator with free first jets realizes the
independent graded spinor pairs, so the rank applies at every $N\ge2$.
This comparison concerns the marked source and does not identify it
with an arbitrary observable of the interacting punctured bulk.

~~~sh
cd notes/reviews
python -B 2026-12-13-annular-quadratic.py | cmp - 2026-12-13-annular-quadratic.json
~~~
