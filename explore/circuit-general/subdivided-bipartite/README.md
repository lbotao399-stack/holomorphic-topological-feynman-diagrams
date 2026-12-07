# The six-loop physical kernel on the subdivided $K_{3,4}$

On $\mathbb R\times\mathbb C$, orient every edge of $K_{3,4}$ from $\{0,1,2\}$ to $\{3,4,5,6\}$. Replace $03$ by $0\to7\to3$. Put the two split segments first and the other eleven edges in lexicographic order. For balanced vertex sources $\lambda_0,\ldots,\lambda_7$, the bare kernel is

$$
K_\Gamma(\lambda;0)=
\lambda_7(\lambda_5-\lambda_4)(\lambda_6-\lambda_4)(\lambda_6-\lambda_5)
\sum_{\substack{M\\\text{table rows}}}
 M\big(c_3\pi^3+c_5\pi^5\big).
$$

| Source monomial or symmetric sum $M$ | $c_3$ | $c_5$ |
|---|---:|---:|
| $\lambda_1^2+\lambda_2^2$ | $-7477/26730$ | $884/31185$ |
| $\lambda_1\lambda_2$ | $391/6237$ | $-527/83160$ |
| $(\lambda_1+\lambda_2)(\lambda_3+\lambda_7/2)$ | $-34711/374220$ | $13/1386$ |
| $\lambda_3^2+\lambda_3\lambda_7+\lambda_7^2/3$ | $-47233/1247400$ | $173/45360$ |
| $(\lambda_1+\lambda_2)(\lambda_4+\lambda_5+\lambda_6)$ | $3506/18711$ | $-269/14175$ |
| $(\lambda_3+\lambda_7/2)(\lambda_4+\lambda_5+\lambda_6)$ | $2781967/5613300$ | $-93983/1871100$ |
| $\lambda_4^2+\lambda_5^2+\lambda_6^2$ | $428839/1871100$ | $-19309/831600$ |
| $\lambda_4\lambda_5+\lambda_4\lambda_6+\lambda_5\lambda_6$ | $5039491/11226600$ | $-170183/3742200$ |

Grounding vertex $0$ eliminates $\lambda_0$. The [expanded polynomial](bare.json) has 96 monomials in the seven independent sources in each channel. Swapping two unmarked trivalent vertices exchanges three edge pairs and accounts for the three differences. The historical sources $(1,2,-1,2,1,-1,1,-5)$ give zero. At $(-4,1,0,2,-1,0,1,1)$ and $(-3,1,-1,1,0,1,2,-1)$ the coefficient rows are

$$
\begin{pmatrix}
-8329369/5613300 & 6929/46200\\
-1725991/400950 & 54409/124740
\end{pmatrix},
\qquad
\det=-\frac{256280447}{159137055000}.
$$

## The split edge

Write $R$ for the sum of the two segment resistances and $x$ for the fraction on $0\to7$. Inject $(1-x)\lambda_7$ at vertex $0$ and $x\lambda_7$ at vertex $3$ in the core. If $y$ is the resulting $03$ current, the oriented segment currents are $y-(1-x)\lambda_7$ and $y+x\lambda_7$. Their contribution to each holomorphic cycle row, before multiplication by its common cycle entry, is

$$
\big(y-(1-x)\lambda_7\big)d(xR)
+\big(y+x\lambda_7\big)d((1-x)R)
=y\,dR-R\lambda_7\,dx .
$$

The real Gaussian form depends only on the total $R$. Fix $R=1$. The projective orientation on $dx$ followed by the eleven remaining resistance differentials has sign $-1$, since $dt_{07}\wedge dt_{73}=-R\,dR\wedge dx$. The holomorphic column on $dx$ supplies the opposite sign. Thus the original integral is $\lambda_7$ times the integral on $0<x<1$ of a degree-five core polynomial in the sources at $1,\ldots,6$, with the source at $3$ shifted to $\lambda_3+x\lambda_7$.

Let $C$ be the six-row cycle matrix of the twelve ordered core edges, and $U=\det(C\operatorname{diag}(t)C^{\mathsf T})$ their Kirchhoff polynomial in the core resistances $t$. The virtual column on $03$ is $C_{03}$ in the holomorphic rows and zero in the real rows. For a six-edge set $T$ of real columns excluding $03$, its coefficient is the sign of ordering $T$ before its complement times $\det C_T\det C_{T^c}$. Both $T$ and $T^c$ must be spanning trees. The 108 surviving terms, before the common factor $U^{-3/2}$, are this signed coefficient times

$$
\left\langle\prod_{e\in T}w_e\right\rangle
\prod_{f\in T^c\setminus\{03\}}y_f .
$$

Here $w_e$ is the centered real current with grounded edge covariance $\tfrac12 gBL^{-1}B^{\mathsf T}g$, where $g$ is diagonal with entries $g_e=1/t_e$, $B$ is the grounded incidence matrix and $L=B^{\mathsf T}gB$. The $y_f$ are the ordinary sourced Kirchhoff currents. [Original signs and measure](../../../code/htk/CONVENTIONS.md)

## Integrating the four stars

Use the normalized vertex Gaussian with density proportional to $\exp(-\sum_{\mathrm{edges}\ ij}g_{ij}|X_i-X_j|^2)$ on three real coordinates at each nongrounded vertex $X_i$. For the three coordinate unit vectors use the real projection along the third and the complex projections along the first plus or minus $\mathrm i$ times the second. The real pair has covariance $L^{-1}/2$, the opposite complex pair has covariance $L^{-1}$, and all other pairs vanish. Use the positive complex projection of each holomorphic edge difference and the negative projection of the vertex positions in the source exponential. Its degree-five coefficient gives exactly the five $y_f$ above. Each nonvirtual edge supplies one factor $g_e$. Since $U=(\prod_e t_e)\det L$, the original measure after conductance inversion has powers $g_e^{1/2}$ against $dg_e/g_e$, in addition to those edge factors and the normalized position measures $d^3X/\pi^{3/2}$.

At one satellite, write $g_0,g_1,g_2$ for the incident conductances and $G=g_0+g_1+g_2$. Conditional on the three terminal positions, the satellite has mean $\sum_{\mathrm{terminal}\ i}(g_i/G)X_i$ and covariance $1/(2G)$ in each real coordinate. For an incident edge from $i$, write its mean difference as $\sum_{j\ne i,\ \mathrm{terminal}}(g_j/G)(X_i-X_j)$. Wick expansion gives powers $\prod_i g_i^{k_i}/G^\ell$, where each mean contributes one numerator conductance and each local pair contributes only a denominator $G$. For source degree $k$ at this vertex include $1/k!$.

Write $a_i$ for the terminal distance opposite terminal $i$ and $s_i=g_jg_k/G$ for its induced conductance, with $\{i,j,k\}=\{0,1,2\}$. After the satellite Gaussian, the exponential is $\exp(-\sum_{\mathrm{terminal\ sides}\ i}s_i a_i^2)$. If $l_i$ is one on each ordinary incident leg and zero on the virtual leg, the remaining satellite integral has precisely the gamma-normalized three-point integrand with

$$
q=\frac32+\ell,\qquad \beta_i=\frac12+l_i+k_i .
$$

Each $\beta_i<q$. On an ordinary leg its own difference either uses a different terminal in the mean or belongs to a local pair. Also $\sum_i\beta_i-q=\sum_i l_i-\#\{\text{local pairs}\}>0$. Indeed every star has a real leg, source slots pair only with holomorphic legs, and a real pair consumes two real legs. These strict inequalities give a convergent star at each positive triangle. Its value is $\pi$ times a finite rational Laurent polynomial in $a_0,a_1,a_2,a_0+a_1+a_2$. [Three-point formula and normalization](../three-point-periods/README.md#the-independent-three-point-integrations)

## The two remaining Gaussian positions

Let $s_i$ now denote the sum of the four induced conductances on side $i$. At ground $0$ the terminal Laplacian $L_r$ satisfies

$$
\operatorname{adj}L_r=
\begin{pmatrix}s_0+s_1&s_0\\s_0&s_0+s_2\end{pmatrix},
\qquad
\det L_r=s_0s_1+s_0s_2+s_1s_2 .
$$

A term with $d$ terminal pairs has denominator $(\det L_r)^{3/2+d}$ and a numerator homogeneous of degree $d$ in the $s_i$. A factor $s_i$ acts on the product of the four integrated stars by $-\partial_{a_i^2}$. For a Laurent monomial with factor $a_i^p S^c$, where $S=a_0+a_1+a_2$, this acts by

$$
-\partial_{a_i^2}(a_i^p S^c)
=-\tfrac12 p\,a_i^{p-2}S^c-\tfrac12 c\,a_i^{p-1}S^{c-1}.
$$

Use the projective terminal triangle measure in dimension $2q$ with $q=3/2+d$. Fix $a_2=1$. Its scale and angular factor, including the integration of the normalized perimeter triangle, is the one in the [two-side moment formula](../three-point-periods/README.md#the-last-position-integral). It gives $\pi^{-1}$ times a rational combination of $1$ and $\pi^2$. The four satellite factors therefore give the two channels $\pi^3,\pi^5$.

The exchanges of integrations can be made on individually convergent terms. Keep each terminal difference intact until the corresponding Wick pair is formed. A terminal holomorphic leg paired to a source gives a current on one effective triangle edge for a unit terminal dipole, multiplied by its star's share of that edge. Its absolute value is bounded by one by the spanning-tree flow formula. A locally paired holomorphic leg has factor $g_i/G\le1$. For two real legs the absolute covariance on the effective triangle is bounded by $\sqrt{g_e g_f}/2$, since the terminal current covariance is a diagonally scaled orthogonal projection and each star share conductance is bounded by its incident leg conductance. The same bound holds locally from $g_e g_f/G$. The adjugate evaluated on two directed sides of a triangle has one sign throughout the positive cone. It is a signed single opposite conductance for distinct sides and a sum of two conductances for coincident sides.

Every resulting signed scalar term is thus bounded, up to a constant, by $U^{-3/2}\prod_{e\in T}t_e^{-1/2}$ in the core projective measure. For a nonempty proper edge prefix $A$ in a Hepp sector, put $\ell(A)$ for its cycle rank. Its margin is

$$
|A|-\tfrac32\ell(A)-\tfrac12|A\cap T|
\ \ge\ \tfrac12\big(|A|-2\ell(A)\big)>0 .
$$

The first inequality uses that $T$ is a tree. For the second, every proper connected subgraph on at least two vertices has at most $2|V|-3$ edges. For a complete bipartite induced subgraph with part sizes $i,j$, this follows from $ij\le2(i+j)-3$ except at $(3,4)$, where removing any edge suffices. Add the strict margins on the components with edges. This also justifies expanding the signed terminal numerator and differentiating the stars in the terminal Schwinger representation. The triangle integration takes common-cutoff finite parts only after derivatives have been applied. [Sector measure bound](../bulk-fourier/README.md#absolute-convergence-at-every-corner)

## Reconstruction and checks

The core polynomial is symmetric in the two unmarked terminal sources and alternating in the three unmarked satellite sources. Division by their three differences leaves degree two. Equivalently the degree-five monomial exponents at vertices $1,\ldots,6$ may be ordered with $d_1\ge d_2$ and $d_4<d_5<d_6$. There are eight choices. The replay integrates all eight and then integrates the split fraction by $\int_0^1 x^k\,dx=1/(k+1)$.

Multiplying each terminal integrand by $(s_0s_1+s_0s_2+s_1s_2)/\det L_r$ gives a second integration with two extra side derivatives and dimension raised by two. The 14,303 ordinary and 21,184 raised side moments give identical coefficients. At two independent rational resistance assignments the conditional satellite calculation reproduces every representative coefficient of the grounded edge Wick expansion. The combined split density also agrees with the original thirteen-edge Pfaffian. On a four-spoke wheel, splitting a spoke and splitting a rim give separate checks against the independent scalar period engine. [Verifier](verify.py) · [Exact checks](checks.json)

At any finite holomorphic-current order the sector bound on the original admissible graph persists since each current is a bounded tree average. The rational Pfaffian with its finite current word, followed by integration of the single series fraction, gives a polynomial numerator on $K_{3,4}$ at a half-integer pole. The lowest nonzero degree on each subset enforces strict scalar convergence on every surviving monomial. The three-terminal scalar theorem places all such integrals in $\mathbb Q\pi^3+\mathbb Q\pi^5$. The two displayed source rows recover both channels, and the integrated vertex equation at a nonzero source raises insertion order by one. Thus this single primitive core already attains the entire span at each fixed insertion order. [Monomial convergence](../half-integer-wheels/README.md#a-four-loop-kernel-with-two-original-currents) · [Three-terminal scalar periods](../three-point-periods/README.md#higher-loops-with-three-terminal-vertices)

~~~sh
python3 explore/circuit-general/subdivided-bipartite/verify.py
~~~
