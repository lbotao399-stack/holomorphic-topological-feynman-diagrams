# Ward signs and a square attached by one bridge

[Gaussian calculation](../../explore/line-defects/4d-cs-crossing/chambers/gaussian.md) · [Independent replay](2026-12-13-Ward-Gaussian.py) · [Receipt](2026-12-13-Ward-Gaussian.json)

## Local vanishing for a square

Consider a four-cycle with vertices labelled $0,1,2,3$. A single bridge joins $0$ to a fixed external bulk vertex $T$. Vertices $1,2$ each have one Wilson spoke. Vertex $3$ carries the test of holomorphic degree one. All remaining graph data may be arbitrary in the two-input Ward problem at any order, including the jets on these two spokes. Choose a reference spoke in the exterior. The case with no exterior spoke is already zero by the two-attachment identity in [the link proof](../../explore/line-defects/4d-cs-crossing/chambers/links.md).

**This subgraph gives zero in every Wilson order at each positive projective heat assignment.** I use the Gaussian section with only translation removed. This keeps the two Wilson positions free and permits arbitrary ordering indicators in the longitudinal variables. The seven local edges including the bridge must supply all fourteen local partial columns, twelve bulk and two Wilson. No exterior row can supply any of them, so no bridge differential at $T$ is used. Keep $T$ and all exterior variables fixed.

Label the two Wilson slots $-1,-2$. Up to relabelling the edge list starts with $(-1,1),(-2,2),(0,1),(2,3)$, ends with $(0,T)$, and has just two possibilities for the intervening edges. Write $P,Q$ for the neighbors of $3$.

| First original index | Intervening edges | $(P,Q)$ | Sign in the identity below |
|---|---|---|---|
| 168 | $(0,3),(1,2)$ | $(0,2)$ | $-1$ |
| 240 | $(0,2),(1,3)$ | $(1,2)$ | $+1$ |

Use the inverse $K$ of the transverse precision with both Wilson slots and $T$ fixed. Its entries are the complex covariance, twice the real covariance. The conditional means of the real and complex transverse coordinates are $\mu_i y_T,\mu_i z_T$ with $\mu_i=a K_{i0}$, where $a$ is the bridge parameter. Put $\mu_T=1$ and both Wilson entries zero. Write
$$
 K_{0,1,2;0,1,2}=\begin{pmatrix}e&f&g\\f&t&r\\g&r&q\end{pmatrix},
 \qquad \theta=\frac{t_{3P}}{t_{3P}+t_{3Q}},\qquad
 \kappa=\frac1{t_{3P}+t_{3Q}} .
$$
The last row is $K_{3i}=\theta K_{Pi}+(1-\theta)K_{Qi}+\kappa\,\mathbf1_{i=3}$ by the precision equation. In the replay all these entries and $a,y_T$ are formal indeterminates.

Each nonzero exterior minor has one longitudinal numerator on a cycle edge $w$, three real transverse numerators on edges $h,i,j$ and three barred numerators on edges in a set $Z$. Indeed the six longitudinal rows must give a spanning tree to the fixed end $T$. Let $D$ take oriented differences, $U=D\mu$, $V=DK$, $B=DKD^{\mathsf T}$, grounding the fixed vertices for $K$. In columns ordered as the two Wilson coordinates and then $(x,y,\bar z)$ at each bulk vertex in order, let $d$ be minus the determinant of the retained rows, ordered by edge and then by coordinate. The minus accounts for three real numerator choices. Omit the common barred factor $2^3$. Twice the conditional real cubic moment is
$$
 R=2y_T^3 U_h U_i U_j+y_T(U_hB_{ij}+U_iB_{jh}+U_jB_{hi}).
$$
The replay expands the following two polynomial identities in the ten indeterminates, with $40$ nonzero minors per edge list,
$$
 \begin{aligned}
 \sum d R\,\Delta x_w \prod_{k\in Z} U_k &=0,\\
 \sum d R\,\Delta x_w \sum_{k\in Z}V_{k3}\prod_{b\in Z\setminus\{k\}}U_b
 &=\pm y_T a^2 K_{03}
 \big[ef(r-q)+eg(r-t)+f^2q-2fgr+g^2t\big]\\
 &\qquad\cdot\big[x_3-\theta x_P-(1-\theta)x_Q\big].
 \end{aligned}
$$
Both sums run over the disjoint choices described above. The first covers every case where $z_3$ contributes its mean or pairs with a jet factor. The second covers its pairing with one of the three barred numerators. All remaining barred factors contribute their means, since centered barred variables pair to zero. This argument keeps every jet power. The final longitudinal bracket has zero conditional mean by the two edges at $3$. Integrating $x_3$ leaves every ordering indicator unchanged.

In the original labels, the local labels $(0,1,2,3,T)$ are $(0,3,5,2,1)$ for 168 and $(0,2,3,5,1)$ for 240. Thus the argument removes 24 and 12 ordered representatives, respectively. The degree-one hypothesis is essential to this proof.

## Measure, signs and comparisons

I obtain the prefactor in the Gaussian calculation directly from the span gauge. With $e$ edges, $v$ bulk vertices, $l$ slots, $h_0=e-v$, $J$ derivatives and $h=h_0+J$, the measure under the common heat rescaling $\rho$ is $\rho^{2e+J-1}d\rho$. The original span numerator has degree $v+2h$, with $4v+l-2$ free positions. Their sum is $4e+2J$, giving $d\rho/\rho$. The span determinant is divisible by the new span $\sqrt\rho$ by the radial identity. This gives $2\,d\sqrt\rho$ against the divided determinant. In the transverse gauge the anchored spoke supplies $-y_u$ multiplying the longitudinal row and $d\bar z_u$. Its longitudinal row is forced since all longitudinal edge rows form a spanning tree. Including the $h_0$ remaining real transverse signs gives
$$
 \epsilon(-1)^{e+v+J+h_0+1}=\epsilon(-1)^{J+1}.
$$
The normalized constant before determinants and heat monomials is
$$
 2\,(2\pi)^{-e}2^{h_0}\pi^{-v}
 \pi^{(2v+l-1)/2+v}=2^{1-v}\pi^{(1-v)/2}.
$$
One longitudinal and three transverse real precisions give $(\det X\det(M)^3)^{-1/2}$.

For adjacent tests the first two-edge convolution leaves the horizontal one-form $x\,dy-y\,dx$ of the neighbor difference. The second convolution takes its alternating area with the other displacement. The means are collinear and the cross covariance is symmetric, so the area has mean zero. Equal neighbor sets instead require two copies of the same one-form. This works before the Wilson order sum, including derivatives since they affect only spectral factors.

At distance $2r$ from the top tensor degree, the number $s$ of occupied positions must satisfy $s-1+J\ge h-2r$. The $l-s$ consecutive comparisons within those blocks form a forest and hence are independent linear forms. For $L=h_0+1-l$ bulk cycles there are $L$ longitudinal factors. After the [individual path zeros](2026-12-13-Ward-path.md) and the closed three-vertex chain, $L\ge1$. A term retains at most $2r-L$ comparisons. For odd $L$ Gaussian integration by parts must remove at least one sign before any term survives. For even $L$ the initial bound is already at most $2r-2$. Conditional covariances of the surviving comparisons stay positive definite. The two- and three-gap chamber formulas follow from the same boundary integration, using the quadrant angle for the residual pair. These manipulations are at fixed heats. The finite combined determinant retains the absolute convergence estimate of the span charts.

## Reproduction

~~~sh
python3 -B 2026-12-13-Ward-Gaussian.py | cmp - 2026-12-13-Ward-Gaussian.json
~~~

The independent program retains $dT_0,d(T_{l-1}-T_0)$ in the full integer determinants. It forms real and spectral Wick moments by integer adjugates and indexed pairings. It compares the **whole polynomial in longitudinal variables** with the Gaussian evaluator multiplied by the span. The original graph list and final alternating color test use the linked programs. I check all 50 shapes, six extra jet placements and nine three-vertex controls. In the latter, for spoke heats $a,b,c$ and path heats $s,t$, put $u=as/(a+s)$, $v'=ct/(c+t)$ and $B=b+u+v'$. The two outer convolutions leave $y^2$ at the middle vertex. The full central Gaussian in the order sum gives the positive density
$$
 \frac{b}{8\pi B^3}\sqrt{\frac B{ubv'}}
 \frac{as}{(a+s)^3}\frac{ct}{(c+t)^3}.
$$
Of 456 ordered orbits, the 54 adjacent, three equal-neighbor and 36 square cases leave 363. The original alternating color keeps 335. The tests at rational heats concern integrands. The residual heat integrations remain open.
