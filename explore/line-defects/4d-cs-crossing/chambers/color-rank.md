# Every color direction occurs on one path at every order

[Power and rank theorem](degree.md) · [Path integral](path-ward.md) · [Computation](color_rank.py) · [Receipt](color_rank.json) · [Independent review](../../../../notes/reviews/2026-12-13-Wilson-degrees.md)

Consider a path with $v=2k+1$ trivalent vertices. Each vertex has one Wilson attachment. There is one test $X$ at the first vertex and one test $Y$ at the last, with the [path triple convention](path-ward.md). Keep its Wilson slots in one specified order. Take half the difference of the colors under interchanging the two matrix inputs, holding the graph and all integrations fixed. By the [strand calculation](../powers/README.md#1-the-two-input-contact-on-one-power) this operator is a scalar times $\rho([X,Y])$ on the signed power. Only this alternating part is required in computing the fully summed Ward coefficient. The alternation can be applied to the matrix inputs independently of the chosen test degrees.

**Theorem.** On symmetric powers of degree $m$, put $A=m^2+(m-1)N$. As the Wilson order varies, the scalar color polynomials of this single path span a space of dimension exactly $k^2+1$ over the rationals. A basis of that space is
$$
 \begin{aligned}
 &A^k,\\
 &N^{2r} A^j &&(1\le r\le k,\quad 0\le j\le k-r),\\
 &N^{2r+1}(A-1)A^j &&(0\le r\le k-2,\quad 0\le j\le k-r-2).
 \end{aligned}
$$
For exterior powers substitute $-N$ for $N$ throughout. The statement is polynomial in power and rank. It does not assert independence of the scalar integrals on the different orderings. Indeed their equal-weight sum is known from the [angular calculation](path-ward.md).

Write $U_k$ for this polynomial space. Its upper bound was proved in [the degree argument](degree.md) before assigning scalar weights. To recall why it applies graph by graph, the contraction of an alternating color of two test matrices on a signed power has to be a represented bracket. Closing the test entries with a marked pair bounds its scalar's total degree. The differential-operator reflection then makes the symmetric scalar a polynomial in $N,A$. At rank zero the only surviving terms have every Wilson letter fixed to $E_{11}$ in the unit test. The substitution $N\mapsto -N$ exchanges the two signs by the auxiliary bracket trace, and they agree at $m=1$. These are precisely the degree, constant-rank and parity conditions defining $U_k$.

## Products by path substitution

Let $V_k\subset U_k$ be the span of the actual alternating path colors. Then
$$
 V_r V_s\subseteq V_{r+s}.
$$
At a vertex on a first path, the two path flags have matrix inputs $a,b$ and the Wilson insertion there is $\pm\rho([a,b])$ by the inverse trace. Replace that vertex by the second path with its tests attached at the old inputs $a,b$, keeping all its Wilson slots consecutively in place of the old slot. Alternate the new path at $a,b$. Both terms are paths in the required graph class. If it runs backwards, reverse the labeling of its vertices and use the resulting triple signs. By the alternating identity the replacement supplies precisely the second scalar times the old insertion, up to its fixed orientation sign. Alternating at the original two tests gives the product. For instance one can always use an interior vertex of the first path. The new number of vertices is $(2r+1)+(2s+1)-1$.

Two orders on the three-vertex path give $A$ and $A+N^2/2$ by the [paired chain contractions](links.md#5-the-bare-fourth-order-difference). In fact reversing a Wilson word contributes its other half in these pairs. Equivalently the two polynomials follow by the direct alternating contractions in the receipt. Thus $V_1=U_1$.

If $V_{k-1}=U_{k-1}$ and $k\ge2$, products now give
$$
 A U_{k-1}+N^2 U_{k-1}\subseteq V_k.
$$
Inspecting the displayed basis shows that these products give every basis member except $N^2$ and $N(A-1)$. In all products, the coefficients of $N$ and $N^2$ at $A=0$ are zero. It remains to find two independent pairs of those coefficients.

## The natural order as a matrix recurrence

Allow any number $v\ge2$ of vertices for the algebraic argument, including even $v$. Let $b_v$ be the alternating scalar for the natural Wilson order $1,2,\ldots,v$, with $b_1=1$ for the single bracket. It is a polynomial in $N,A$ by the same degree and reflection calculations. For $v\ge2$ the ordinary rank-zero involution in [Section 3](degree.md#3-the-formal-constant-rank-comes-only-from-paths) gives
$$
 b_v\big|_{N=0}=\begin{cases}
 m^{v-1}, & v\text{ odd},\\
 0,&v\text{ even}.
 \end{cases}
$$
Indeed all attachments become $E_{11}$. Before dividing by the bracket the factors on interchanging the two tests are $(-1)^{v-1}$ and $-1$ in the first and second word respectively. Half their difference is zero at even $v$.

Here is an elementary recurrence that also determines the coefficient linear in $N$. Use homogeneous polynomials of degree $m$ in $x_1,\ldots,x_N$. Let $T_{ij}=x_j\partial_i$ be the entry of a matrix $T$ whose entries act on those polynomials. For any matrix $O$ of operators define
$$
 R(O)=OT,\qquad S(O)_{ij}=\sum_u O_{uj}T_{iu},\qquad H=R-S .
$$
For a numerical matrix $X$ acting as a constant matrix of operators,
$$
 H(X)=\sum_{i,j}[X,E_{ij}]\rho(E_{ji}).
$$
The same formula appends the next letter on the **right** of each existing operator word. Consequently the unalternated natural order operator on the two inputs is
$$
 -\operatorname{Tr}(H^v(X)Y),
$$
where the trace is over matrix indices only. At the last vertex $\operatorname{Tr}(B[Y,t])=-\operatorname{Tr}([B,t]Y)$ accounts for the sign. At $v=1$ this gives the represented bracket.

On matrices with zero matrix trace one has
$$
 \boxed{(H-m)(H+1)(H+N)(H+N+m)=0 .}
$$
To prove this, let $\mathcal B$ consist of matrices $D I+E T$ with $D,E$ arbitrary polynomial-space operators acting on the left. Direct differentiation gives
$$
 R^2=(m-1)R+m,\qquad S^2=(N+m-1)S.
$$
For example $\sum_u x_u\partial_i x_j\partial_u=m\delta_{ij}+(m-1)x_j\partial_i$ on degree $m$. Also $R(I)=S(I)=T$ and $S(T)=(N+m-1)T$, so both preserve $\mathcal B$. The difference $H$ preserves zero trace and on the traceless part of $\mathcal B$ it acts by $-N$, since $H(T)=mI-NT$.

On the quotient by $\mathcal B$ the two operators commute and $(R+1)S=0$. Explicitly,
$$
 (SR-RS)(O)=\operatorname{Tr}(O)T-\operatorname{Tr}(OT)I .
$$
Writing $A_j=\sum_u O_{uj}x_u$ on homogeneous polynomials of degree $m-1$ and $D=\sum_j A_j\partial_j$ on degree $m$, one has $S(O)_{ij}=A_j\partial_i$ and
$$
 ((R+1)S)(O)_{ij}
 =\delta_{ij}D+\left(\sum_u A_u x_j\partial_u +A_j\right)\partial_i
 =\delta_{ij}D+D T_{ij}.
$$
Thus on the quotient the simultaneous eigenvalues have $R=m,-1$ and $S=0,N+m-1$, with $R=-1$ whenever $S\ne0$. The two quadratic identities split into distinct roots for positive $m$ and $N\ge2$, so simultaneous diagonalization there is valid. The resulting eigenvalues of $H$ are among $m,-1,-N-m$. Applying the corresponding cubic to a traceless matrix lands in the traceless part of $\mathcal B$. This proves the quartic.

Evaluate its recurrence on $b_v$, which is valid as a polynomial identity since it holds at every integer $N\ge2,m\ge1$. First set $m=0$ by polynomial continuation. At $m=0$ the characteristic polynomial in a variable $t$ is $t(t+1)(t+N)^2$. The constant value $b_v(0,0)$ is zero for $v\ge2$. Hence for the coefficients $d_v=[N]b_v|_{m=0}$,
$$
 d_{v+4}=-d_{v+3}\qquad (v\ge0).
$$
Here the first step uses $H^0$ on the original traceless input, so that only $b_1,b_2,b_3,b_4$ occur. Since $b_3=A+N^2/2$, $d_3=-1$. Consequently $d_v=(-1)^v$ for $v\ge3$. For $v\ge4$ the same linear coefficient holds at $A=0$. Indeed $m=0$ corresponds to $A=-N$, and $b_v|_{N=0}$ has no term linear in $A$ at any such length.

## Exchanging the first two slots

Exchange the first two Wilson slots, calling the new alternating color $b'_v$. The difference inserts their commutator. Jacobi replaces the first two path brackets under this antisymmetric contraction by half the bracket against their commutator. Using the inverse trace gives
$$
 \sum_{i,j,k,l} [E_{ij},E_{kl}]\otimes[E_{ji},E_{lk}]
 =2I\otimes I-2N\sum_{i,j}E_{ij}\otimes E_{ji}.
$$
The first term vanishes in the adjacent bracket. This gives the [adjacent exchange relation](../../../../notes/reviews/2026-12-13-Wilson-degrees.md)
$$
 b_v-b'_v=-N b_{v-1}.
$$
If $v=2k+1\ge5$, then $b_v$ has linear coefficient $-1$ at $A=0$. The difference at $A=0$ has linear coefficient zero and quadratic coefficient $-1$ since $v-1$ is even and at least four. These two vectors are independent in the two missing coordinates. This completes the induction and proves the exact rank for every $k$.

## Checks

~~~sh
python3 -B color_rank.py | cmp - color_rank.json
~~~

The program compares the natural and exchanged colors from occupied-position ribbon sums through seven vertices. It also applies the matrix recurrence directly to monomial functionals of twenty different physical powers and ranks, checks the quartic on each retained state through length 31 and compares both test orientations with the ribbon values after alternation. The last table checks the product dimensions and the two additional directions through order sixteen. The all-order proof is independent of this finite table.
