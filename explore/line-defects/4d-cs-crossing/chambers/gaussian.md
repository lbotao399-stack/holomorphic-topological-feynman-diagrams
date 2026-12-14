# Finitely many sign variables at each distance from the top power

[Ward link series](links.md) · [Polynomial dependence](degree.md) · [Individual path signs](../../../../notes/reviews/2026-12-13-Ward-path.md) · [Computation](gaussian.py) · [Checks](gaussian.json)

Consider the linear Wilson coefficient $e_h$ at even order $h\ge4$ for symmetric powers of degree $m$. Exterior powers follow by negative rank. Use the two tests of degrees $(1,h-1)$ in the [recursion](links.md#1-which-terms-enter-the-recursion). We reduce the number of longitudinal ordering constraints independently of $h$ for any fixed number of powers below the leading term. The argument applies also to every monomial in the lower connection coefficients that occurs when this recursion is expanded.

**Result.** For $1\le r\le h/2$, the coefficient of $m^{h-2r}$ uses, besides already closed chain values and lower orders, only integrals on projective heat simplices with algebraic factors and centered Gaussian sign averages of at most $2r-2$ variables. Equivalently one can recover the same successive coefficients in $A=m^2+N(m-1)$ by triangular subtraction. At the first step the integrands are algebraic, with explicit powers of $\pi$ outside. At the next step the only remaining transcendental functions in the integrands are inverse sines. This reduction concerns the original coefficient before doing the projective heat integrations.

In particular at fourth order the two unknown power-dependent coefficients in
$$
 e_4=A^2/1920 + aN^2 + bN^2 A+cN^4+dN(A-1)
$$
are $b,d$. They have only algebraic residual heat integrands. All four constants can be recovered from at most ten-dimensional heat integrals. The [series proof](links.md#2-exact-integration-series) gives a separate convergent enclosure method for these same coefficients.

## 1. Two further zero families

Fix the Wilson span at one. Keep every heat parameter in a compact positive interval before doing Gaussian integrations. If the two bulk test vertices are adjacent the graph vanishes. The same holds when their two sets of neighbors coincide.

For details let $U$ be a test vertex between two points $B,C$. It has two propagators since its third flag is the test. Integrating out $U$ with its holomorphic volume and test of degree $p$ produces one partial differential. Apart from a scalar the result is
$$
 (x_B-x_C)d(y_B-y_C)-(y_B-y_C)d(x_B-x_C).
$$
Here $x,y$ are the two real coordinates, and the assertion holds for arbitrary bulk or line values of $B,C$. To see this use relative coordinates $U-B,C-B$. In the two edge numerators one contracts the partial three-volume by the two displacements with the barred component doubled. Taking the three $U$ rows leaves their antisymmetric minors on $d(C-B)$. The Gaussian means are collinear with $C-B$, and contractions between the two centered displacements are symmetric. Only a contraction of the barred coordinate with the test can remain. Thus the two horizontal components give the indicated one-form and the barred differential has coefficient zero. The holomorphic test can be expanded about the mean before taking this contraction. The endpoint derivatives on an incident Wilson edge can be taken outside the convolution, since neither the one-form nor the partial differentials depend on the endpoint's holomorphic value.

For adjacent tests the second vertex now needs three partial rows from this one-form and its remaining propagator. The result contains the alternating horizontal area of the two successive displacements. Its expectation is zero, since the two horizontal means are again collinear and their covariance is symmetric. Both tests and every derivative factor are independent of the horizontal Gaussian fluctuations. In the equal-neighbor case the same one-form is instead wedged with itself. These arguments work on each chamber and each fixed heat assignment.

## 2. The exact Gaussian formula

Write $v,l,e$ for bulk vertex, Wilson attachment and propagator counts. Let $h_0=e-v$ be the undeformed order and $J=h-h_0$ the total endpoint derivative count. In the connected graph the number of independent cycles is
$$
 L=e-v-l+1=h_0+1-l,\qquad v=h_0+1+L.
$$
Label the edges with the Wilson spokes first in a fixed reference order. Orient them from Wilson to bulk and the other edges in increasing vertex order. Let $j_i$ be the derivative orders, zero on internal edges, and let $\epsilon$ denote the [flag sign](../fourth/variation/signs.md) in that reference order. For other Wilson orders, keep the same labels and determinant columns. The coordinate and flag permutation signs cancel each other.

Use edge parameters $t_i>0$ with $\sum t_i=1$ and measure $dt_1\cdots dt_{e-1}$, deleting one variable. This paragraph uses vertex positions $x$ along the line, including all slots and all bulk vertices, with one reference slot at zero. Write $y,z$ for the transverse real and complex bulk positions. Define incidence matrices $D_x,D_y$ by taking all oriented edge differences, on the longitudinal variables for the former and on the bulk variables with all Wilson points grounded for the latter. Put
$$
 X=D_x^{\mathsf T}\operatorname{diag}(t_i)D_x,\qquad
 M=D_y^{\mathsf T}\operatorname{diag}(t_i)D_y .
$$
Use independent centered Gaussians with covariances $X^{-1}/2$ on $x$, $M^{-1}/2$ on $y$, and $\mathbb E[z_i\bar z_j]=(M^{-1})_{ij}$ on $z$, with the other unbarred complex pairings zero. Let $\Delta x_e,\Delta y_e,\Delta\bar z_e$ be the corresponding edge differences. Below $p,q$ are arbitrary positive test powers with sum $h$ and $U,V$ name the test vertices.

### Exterior rows

Choose the first reference spoke with bulk end $u$. As in the [individual-order argument](../../../../notes/reviews/2026-12-13-Ward-path.md), the extra radial row $d\log(\mathrm{span})$ can be replaced in the complete determinant by $dy_u/y_u$. The edge rows supplying longitudinal differentials must have rank $v+l-1$ before the extra translation row, since all of them annihilate common translation. They form a spanning tree, so they contain every Wilson spoke, including the chosen one. Its remaining row $2\bar z_u dy_u-y_u d\bar z_u$ cancels the denominator $y_u$ and supplies a minus.

Partition the other edges into three sets $W,B,C$ of respective sizes $L,h_0,h_0$. The determinant $d_{WBC}$ has the row of the reference Wilson variable and $dy_u$ first, followed by two rows per edge in the fixed reference order. Use the original [partial columns](links.md#horizontal-section), including the reference slot.
$$
 \begin{array}{c|cc}
   &\text{first row}&\text{second row}\\ \hline
 \text{reference spoke}&d\Delta x_e&d\bar z_u\\
 W&d\Delta y_e&d\Delta\bar z_e\\
 B&d\Delta x_e&d\Delta y_e\\
 C&d\Delta x_e&d\Delta\bar z_e
 \end{array}
$$
Every longitudinal differential occurs in precisely one edge row or in the first gauge row. This forces $|W|=L$. Likewise the two transverse column counts force the remaining sizes. Terms with dependent rows contribute zero. For each chamber use its indicator $F(x)$, or use any linear combination of these indicators. The full scalar integrand with respect to the above simplex measure is
$$
 \begin{aligned}
 &\epsilon(-1)^{1+J}2^{1-v}\pi^{(1-v)/2}
 \frac{\prod_i t_i^{1+j_i}}{\sqrt{\det X\,(\det M)^3}}\\
 &\quad\times\sum_{W,B,C}d_{WBC}
 \ \mathbb E\left[F(x)\prod_{i\in W}\Delta x_i\right]
 \ \mathbb E\left[\prod_{i\in C}\Delta y_i\right]
 \ \mathbb E\left[z_U^p z_V^q
   \prod_{i\in B}\Delta\bar z_i\prod_i(\Delta\bar z_i)^{j_i}\right].
 \end{aligned}
$$

To check constants start with the [full link sign](links.md#spectral-integral) $\epsilon(-1)^{e+v+J}$ and scalar measure $(2\pi)^{-e}\pi^{-v}$. The numerator choices give $2^{h_0}(-1)^{h_0+1}$. At fixed span one split the original heat variables as $\rho t_i$. The heat measure and its powers contribute $\rho^{2e+J-1}d\rho$. Change every position to its old value times $\sqrt\rho$ so the new span is $\sqrt\rho$. The number of free real coordinates was $4v+l-2$. The numerator has degree $v-1+2h$, including the tests and derivatives. Their sum is $4e+2J-1$. This leaves $d\rho/\sqrt\rho$, twice the differential of the new span. The latter and the interior coordinates give exactly all longitudinal positions with only translation removed. Finally the real and complex Gaussians contribute $\pi^{(2v+l-1)/2+v}$ and the stated determinant powers.

The [joint depth estimate](links.md#joint-decay-estimate) proves absolute convergence after spectral pairing, retaining the full exterior determinant. Indeed in each maximal-gap sector the gauge identity holds at every positive heat assignment, so its absolute value transforms by the same scalar Jacobian. The estimate can be applied to the finite numerator sum on that section before integrating the common heat scale. This permits the above change of variables, followed by Gaussian integration. In using the formula one keeps the indicated finite sum together for the heat integral. There is no requirement that an arbitrary further splitting of its monomials be absolutely convergent.

## 3. Why there are few sign variables

For a given marked graph label Wilson attachments by their incident vertices, keeping their derivative orders fixed to these vertices. Sum all orders, dividing by the group preserving the un-ordered decorated graph with its two tests. Equivalently, take orbits with the inverse remaining stabilizer. If the derivative assignments are all enumerated, the undeformed group may be used on the joint set of assignments and orders.

In the [symmetric tensor calculation](degree.md#1-total-degree-and-reflection-on-symmetric-powers), suppose $s$ tensor positions are occupied. After division by the bracket entry the factor in $m$ has degree $s-1$. The derivative coefficients contribute degree at most $J$. Thus for $m^{h-2r}$ we need $s\ge h_0+1-2r$. In particular
$$
 L\le 2r,\qquad l-s\le2r-L .
$$
For each fixed assignment the matrix entry depends on the order **only among the letters on the same tensor position**. A specified order on a block of size $b$ is the product of $b-1$ indicators of comparisons between consecutive letters in that order. Each such indicator is $(1+\operatorname{sgn}(x_j-x_i))/2$. Thus the dependence on all Wilson orders is a linear combination of words of at most $l-s$ signs. Their corresponding differences are linearly independent because they are subsets of disjoint paths. This proof applies also to the alternating test entry.

The case $L=0$ is a path, since $v=l$ forces one attachment per vertex. On split $(1,h-1)$ all such terms at $v\ge5$ vanish individually by the [angular theorem](../../../../notes/reviews/2026-12-13-Ward-path.md). The remaining path is the [closed decorated chain](links.md#4-every-decorated-chain-word-in-closed-form). Hence $L\ge1$ on the residual integrals.

For a word of $s'$ signs the longitudinal moment has parity $L+s'$, so odd parity gives zero. To remove a linear factor $Z$ in a Gaussian polynomial moment use
$$
 \mathbb E[Z f]=\sum_i \operatorname{Cov}(Z,Z_i)\,\mathbb E[\partial_i f]
$$
on the other linear variables $Z_i$. A derivative of a sign gives twice the density at zero times the moment conditional on that variable being zero. This is immediate by smoothing the signs, or by integration on each orthant. All remaining sign variables have nonsingular conditional covariance by independence of the original linear forms. Terms of the recursion therefore finish at pure even sign averages. If $L$ is odd, at least one sign must be removed. If $L$ is even, $L\ge2$. In both cases the final number is at most $2r-2$.

At $r=1$, only $L=1,2$ remain. The first uses one sign and the second uses none. For longitudinal Gaussians $Z,G$ with $\operatorname{Var}G>0$ the only non-polynomial moment needed here is
$$
 \mathbb E[Z\operatorname{sgn}G]=\sqrt{2/\pi}\,
 \frac{\operatorname{Cov}(Z,G)}{\sqrt{\operatorname{Var}G}} .
$$
Together with the prefactor in Section 2 both cases give $\pi^{-(h_0+2)/2}$ times an algebraic integrand. For $r=2$, the remaining two-sign average is $2\arcsin(\operatorname{Corr}(G_1,G_2))/\pi$, by uniform angle in a centered isotropic plane. More generally, to recover powers of $A$ in descending order, the coefficient of $m^{h-2r}$ contains the coefficient of $A^{h/2-r}$ with unit multiplier. All other contributions come from higher powers of $A$.

## 4. The full fourth-order formula

By the [three-input identity](../powers/README.md#1-the-two-input-contact-on-one-power), half the difference on the two **matrix** tests, keeping their jet degrees fixed, preserves the coefficient of the represented bracket. Use the resulting polynomial scalar $C_\sigma$ of each graph, as in the [color calculation](degree.md#5-interpolation-example-and-sharpness-of-the-color-count). In the following sum take one representative of each ordered orbit. Write $I_\sigma$ for the integral of the density in Section 2 with its own ordering indicator. The full equation on the $(1,3)$ split is
$$
 \boxed{\displaystyle
 e_4=\frac{e_2}{24}\left(\frac{N^2}{20}+\frac{43N^2}{288\pi^2}+\frac{3A}{10}\right)
       +\frac1{24}\sum_\sigma C_\sigma I_\sigma .}
$$
Here $e_2=N^2/144+N^2/(48\pi^2)+A/24$. The first term is the [integrated chain insertion](links.md#5-the-bare-fourth-order-difference). Every surviving ordered stabilizer is trivial. On the residual part the possible numbers of vertices are six and seven, with ten and eleven heat parameters respectively.

### Remaining graphs

The [independent square identities](../../../../notes/reviews/2026-12-13-Ward-Gaussian.md) remove the two shapes whose first representatives have indices 168 and 240. In each, the degree-one test sits on a square with two Wilson attachments and a single connection to the rest of the graph. The calculation uses the conditional mean of that vertex, with arbitrary positive heat parameters. The program identifies these two shapes by their triples in the original enumeration.

| Filter on the original 681 representatives | Remaining |
|---|---:|
| Remove two-slot and radial zeros | 576 |
| Remove all five-vertex paths on this split | 456 |
| Remove 54 adjacent-test cases | 402 |
| Remove three equal-neighbor cases | 399 |
| Remove 36 square cases | 363 |
| Retain nonzero alternating symbolic color | 335 |

The 456 here are before any color test. At this stage the defining matrix entry alone would have left 454 before alternation. The two counts are consistent with the link table. All 363 remaining geometric cases have a nonempty formula at one of the two sampled positive heat points. This test does not certify a nonzero value after heat integration.

### Each chamber

At six vertices there are four ordered Wilson points. The longitudinal polynomial for each determinant term is a linear variable $Z=\Delta x_e$. Use $G_1,G_2,G_3$ for the three successive Wilson gaps in that order and $v_i=\operatorname{Var}G_i$. Gaussian integration by parts gives
$$
 \mathbb E[Z\mathbf1_{G>0}]
 =\sum_i\frac{\operatorname{Cov}(Z,G_i)}{\sqrt{2\pi v_i}}
 \left(\frac14+\frac{\arcsin\rho_{jk\mid i}}{2\pi}\right).
$$
Here $j,k$ are the other two indices and $\rho_{jk\mid i}$ is their correlation conditional on $G_i=0$. At seven vertices the polynomial is $ZZ'$ and there are two gaps. Put $v=\operatorname{Var}G_1$, $w=\operatorname{Var}G_2$, $c=\operatorname{Cov}(G_1,G_2)$ and $a_i=\operatorname{Cov}(Z,G_i)$, $a_i'=\operatorname{Cov}(Z',G_i)$. Then
$$
 \mathbb E[ZZ'\mathbf1_{G>0}]
 =\operatorname{Cov}(Z,Z')\left(\frac14+\frac{\arcsin(c/\sqrt{vw})}{2\pi}\right)
 +\frac{a_1a'_2+a_2a'_1-c(a_1a'_1/v+a_2a'_2/w)}
        {2\pi\sqrt{vw-c^2}}.
$$
The two boundary terms here are the remaining one-variable moments on $G_i=0$ after integration by parts. These identities leave no ordered coordinate integrations.

### The two power-dependent terms

On each fixed marked shape, the coefficients of $N^2 A$ and $N(A-1)$ in $C_\sigma$ are exactly those of $N^2m^2$ and $Nm^2$ because there is no $m^4$ in a nonpath color at this order. At six vertices each such weight is a sum of six pair signs. Its possible constant part vanishes by direct color calculation, and would in any case have zero longitudinal integral. The coefficient of $\operatorname{sgn}(x_j-x_i)$ is half the difference on the two orders beginning with $i,j$ and $j,i$, followed by the same suffix. At seven vertices each weight is independent of order. The program checks these identities for all 534 labeled orders of the 50 shapes. Thus the arcsines disappear from these two coefficients at **every** positive heat assignment.

For example at shape 120 the coefficients in pair order $01,02,03,12,13,23$ are
$$
 (-1/2,0,1/2,0,0,-1/2),\qquad(1,-1,0,2,-1,1).
$$
At shape 408 the two constant weights are $0,-2$. The full list is in [the receipt](gaussian.json), before the factor $1/24$ and division by the unordered stabilizer. In particular these cancellations have no dependence on the accuracy of an integral approximation.

### Reproduction

~~~sh
python3 -B gaussian.py | cmp - gaussian.json
~~~

In [the evaluator](gaussian.py), `scalar_terms()` gives the 335 ordered terms as index, labeled graph, order, and polynomial including $1/24$. Form `state = graph.at(heats)` with positive rational parameters in edge order. The density `state.chamber(order)` is a list of tuples $(c,s,a,r)$ to sum as
$$
 \pi^{-3}\,c\sqrt{s}\,f_a(r),\qquad
 f_0=1,\quad f_1=1/\pi,\quad f_2(r)=\arcsin(\operatorname{sgn}(r)\sqrt{|r|})/\pi.
$$
Multiply by the polynomial in each ordered term. Alternatively `leading_terms()` gives one set of weights per unordered shape for the two power-dependent coefficients separately. Those weights already include the factor $1/24$ and division by the unordered stabilizer. For either weight dictionary `w`, the list `state.power(w)` is summed as $\pi^{-3}\sum_{c,s} c\sqrt{s}$. The ordered method has 335 terms on 40 marked shapes. The power-dependent method uses 10 shapes in the first channel and 35 in the second. In the ordered method add the first term of the boxed formula. In the power-dependent method add only its corresponding coefficients, namely
$$
 b_{\rm chain}=\frac1{5760}+\frac{431}{829440\pi^2},
 \qquad d_{\rm chain}=0 .
$$

The standalone replay checks the signed pair decomposition, degree $-e$ under heat rescaling, the excluded configurations, and 83 further decorated path controls. It also hashes the exact chamber formula lists at two rational sets of heats. For the two power-dependent coefficients the [resistance calculation](resistance.md) now integrates both tests and collects six graphs. The [triangle with an internal bridge](bridge.md) gives a closed zeta value. Five graphs remain in these two channels.
