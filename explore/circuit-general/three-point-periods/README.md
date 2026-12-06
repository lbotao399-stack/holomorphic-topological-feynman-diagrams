# Four-loop prism and bipartite periods in odd dimension

For the triangular prism and $K_{3,3}$, take positive integer Schwinger powers $\alpha_e$ of total $4q$ and $q\in\frac12+\mathbb Z$. In the original projective normalization, every convergent scalar integral lies in

$$
I_q(G;\alpha)=\int \frac{\prod_e t_e^{\alpha_e-1}}{U(t)^q}\,\Omega
\ \in\ \mathbb Q\pi^2+\mathbb Q\pi^4 .
$$

Here $U$ is the sum of spanning-tree complement monomials and $\Omega$ removes the common positive scale. At every half-integer $q\ge7/2$ each core spans both channels. The following finite evaluation uses three-point position integrals. It applies to every finite original holomorphic-current word on subdivisions of either graph. [Scalar evaluator](../cores/odd_three_point.py) · [Original kernel conventions](../../../code/htk/CONVENTIONS.md)

## The independent three-point integrations

Use position dimension $d=2q$. On a graph with position powers $\beta_e=q-\alpha_e$, the measure at every integrated vertex is $d^dx/\pi^q$. Multiply the position integral by $\prod_e\Gamma(\beta_e)$. Indeed the Schwinger Gaussian gives the inverse $q$th power of the tree polynomial. Inverting every Schwinger variable produces $U^{-q}$ and powers $q-\beta_e$. Ground one vertex at the origin and fix the squared distance to a second vertex at one. The angular measure of the second vertex then contributes $1/\Gamma(q)$. This fixes the projective normalization. [Position-space derivation](../../nonSP/verify/full_ward/README.md#arbitrary-integer-powers-on-an-n-spoke-wheel)

For $K_{3,3}$ take the three vertices of one part as terminals $0,1,2$, at positions $0,e,x$ with $|e|=1$. The other three vertices are independent integrations, each connected to all three terminals. For the prism use the planar dual. Complementing the edges of a planar spanning tree gives a dual spanning tree, hence Schwinger inversion sends the dual powers to $q-\alpha_e$. The dual has two triangular faces and three rectangular faces as vertices. The rectangular faces form a triangle and are the three terminals. Each triangular face gives one independent integration. In the position representation of this dual, the edge powers are the original integers $\alpha_e$.

For one integrated vertex let $\beta_i$ be its three position powers, $x_i$ the three terminal positions, and $a_i=|x_j-x_k|$ the opposite side length for $\{i,j,k\}=\{0,1,2\}$. Write $S=a_0+a_1+a_2$. Absolute convergence gives $0<\beta_i<q$ and $\sum_i\beta_i>q$ by inspecting a single position near a terminal and at infinity. The gamma-normalized star integral is

$$
J=\prod_i\Gamma(\beta_i)
\int_{\mathbb R^{2q}}\frac{d^{2q}y}{\pi^q}\prod_i |y-x_i|^{-2\beta_i}.
$$

For positive Schwinger parameters $t_i$, set $s_i=t_jt_k/\sum_\ell t_\ell$. The inverse is $t_i=(s_0s_1+s_0s_2+s_1s_2)/s_i$. The absolute Jacobian in logarithmic measures is one. In fact the log-coordinate derivative of the inverse is $-\mathbf1+\boldsymbol{1}\,(\nabla_{\log s}\log(s_0s_1+s_0s_2+s_1s_2))^{\mathsf T}$, with $\mathbf1$ the identity matrix and $\boldsymbol{1}$ the all-ones vector. The matrix determinant lemma and homogeneity of degree two give determinant one. After the Gaussian in $y$, put $b=2q-\sum_i\beta_i$ and $\nu_i=\sum_j\beta_j-\beta_i-q$. Then

$$
J=\int_{s_i>0}\prod_i\left(\frac{ds_i}{s_i}s_i^{\nu_i}e^{-a_i^2s_i}\right)
  (1/s_0+1/s_1+1/s_2)^{-b}.
$$

For $b>0$ insert the positive gamma integral for the last factor. Each $s_i$ integral is $2(\sqrt t/a_i)^{\nu_i}K_{\nu_i}(2a_i\sqrt t)$, where $K_\nu$ is the modified Bessel function of the second kind. In both graphs the powers at a star are all integers or all half-integers. Thus $m_i=|\nu_i|-1/2$ is a nonnegative integer. Using $v=2\sqrt t$ and the terminating expression

$$
K_{\nu_i}(a_iv)=\sqrt{\frac{\pi}{2a_iv}}e^{-a_iv}
\sum_{\substack{0\le k\le m_i\\\mathrm{Bessel\ terms}}}
\frac{(m_i+k)!}{k!(m_i-k)!(2a_iv)^k}
$$

gives the following finite sum. The index in each term is a triple $0\le k_i\le m_i$, with $L=k_0+k_1+k_2$ and $D=q-3/2-L$.

$$
J=\frac{\pi^{3/2}}{\Gamma(b)}
\sum_{\substack{0\le k_i\le m_i\\\mathrm{Bessel\ terms}}}
2^{5/2-q-L}\frac{\Gamma(D)}{S^D}
\prod_i
\frac{(m_i+k_i)!}{k_i!(m_i-k_i)!}\,
a_i^{-\nu_i-1/2-k_i}.
$$

All summands of the $v$ integral are positive. Finiteness therefore implies $D>0$ term by term. If $b=0$, the preceding $s_i$ integrals separate, giving $\prod_i\Gamma(q-\beta_i)a_i^{-2(q-\beta_i)}$. If $b<0$, decrease the largest $\beta_i$ by one and apply the normalized position Laplacian

$$
J(\beta)=\frac{\Delta_{x_i}J(\beta-\mathbf e_i)}{4(\beta_i-q)} .
$$

Here $\mathbf e_i$ lowers just the $i$th power in the argument on the right. The lowered power is positive and the sum remains above $q$. The identity follows by differentiating the kernel with the lowered power. Its second derivative is locally integrable since $\beta_i<q$. Its small-sphere boundary term is bounded by a constant times $r^{2q-2\beta_i}$ and tends to zero. In the incident distances $u,v$ with opposite distance $w$, the Laplacian is

$$
\partial_u^2+\partial_v^2+(2q-1)(u^{-1}\partial_u+v^{-1}\partial_v)
+\frac{u^2+v^2-w^2}{uv}\partial_u\partial_v .
$$

Consequently $J$ is a finite sum of integer Laurent monomials in the three distances and $S$. The common prefactor is $\pi$ for half-integer position powers and $\pi^{3/2}$ for integer position powers. In the prism, the three direct terminal edges add their integer gamma factors and their distance powers.

## The last position integral

Write $u=|x|$, $v=|x-e|$ and $\rho$ for the distance from $x$ to the line through $0,e$. The axial component of $x$ is $(u^2-v^2+1)/2$. Its transverse angular integral gives

$$
\frac{d^{2q}x}{\pi^q}
\ \longrightarrow\
\frac{2uv}{\sqrt\pi\,\Gamma(q-1/2)}\rho^{2q-3}\,du\,dv,
\qquad |u-v|<1<u+v .
$$

After fixing the unit side, a term of the star product including direct terminal edges is $u^a v^b(1+u+v)^c$ times its coefficient. Normalize the perimeter to two by setting

$$
U_1=\frac{2u}{1+u+v},\qquad U_2=\frac{2v}{1+u+v},\qquad
U_3=\frac{2}{1+u+v}=2-U_1-U_2 .
$$

The domain is $0<U_i<1$ on this plane. The Jacobian is $du\,dv=2\,dU_1\,dU_2/U_3^3$. Heron's identity gives $\rho^2=4\prod_i(1-U_i)/U_3^4$. Thus, for the nonnegative integer $h=q-3/2$, the remaining triangle integral is

$$
\int_{0<U_i<1} U_1^{a+1}U_2^{b+1}U_3^{-a-b-c-5-4h}
\prod_i(1-U_i)^h\,dU_1\,dU_2 .
$$

Including the fixed angular measure, the factor outside this integral is $2^{c+2+2h}/[\sqrt\pi\,\Gamma(q)\Gamma(q-1/2)]$. This is rational times $\pi^{-1}$. Three half-power stars on $K_{3,3}$ and two integer-power stars on the dual prism both give $\pi^3$. The overall factor is therefore rational times $\pi^2$.

Expand the polynomial $\prod_i(1-U_i)^h$. When all three remaining powers are negative, multiplication by $(U_1+U_2+U_3)/2=1$ raises one power per term. Once a power is nonnegative, eliminate that side by the plane equation. All moments reduce to two-side moments. Use a common lower cutoff $\delta$ on all three sides while performing these polynomial identities. For a term involving just two sides, omitting the third cutoff changes the integral by a quantity tending to zero, since those two sides approach $(1,1)$ at the removed corner.

For complex exponents $A,B$ with real parts above $-1$, the two-side integral is the difference of the unit-square and beta-simplex integrals, giving

$$
\int_{0<u,v<1,\ u+v>1}u^A v^B\,du\,dv
=\frac1{(A+1)(B+1)}
-\frac{\Gamma(A+1)\Gamma(B+1)}{\Gamma(A+B+3)} .
$$

At integer powers $a,b$, take the constant coefficient in independent regulators $A=a+\epsilon$, $B=b+\eta$. This equals the common-cutoff finite part. Near $u=0$ the $v$ interval is $1-u<v<1$ and its integrated Taylor expansion is analytic in $\eta$. The corner at $v=0$ has the same property in $\epsilon$. Integrating a Taylor monomial to the cutoff gives the constant term of its Mellin integral, including the logarithmic case. The two corners are disjoint. By linearity the finite part of the complete absolutely convergent density is its ordinary integral.

Shift the three gamma functions to arguments $1+\epsilon,1+\eta,1+\epsilon+\eta$ by their recurrence. The rational factor has at most a simple pole in each independent variable and its remaining denominator is invertible near the origin. The analytic gamma ratio equals one on either coordinate axis. From the Euler product its mixed Taylor coefficient at $\epsilon\eta$ is $-\sum_{j\ge1,\ \mathrm{Euler\ product}}j^{-2}=-\pi^2/6$. These are the only nonrational data needed by the constant coefficient. The routine `_two_sides` evaluates it using integer factorials and finite harmonic sums. This proves the two-channel inclusion at every convergent pole.

## Sharpness and original currents

In the canonical edge orders `cores.PRISM` and `cores.K33` the following $q=7/2$ convergent inputs give the indicated two channel rows. [Archived scalar tables](../topological-completion/README.md#new-scalar-tables)

| Core | First powers | Second powers | Rows in the order $\pi^2,\pi^4$ | Determinant |
|---|---|---|---|---|
| prism | $(1,1,2,1,1,2,1,2,3)$ | $(1,1,2,1,1,2,2,1,3)$ | $(-187/54,509/1440)$, $(4/27,-1/80)$ | $-353/38880$ |
| $K_{3,3}$ | $(1,1,1,1,1,3,1,3,2)$ | $(1,1,1,1,1,3,2,2,2)$ | $(1037/405,-55/216)$, $(-937/810,16/135)$ | $2599/291600$ |

Multiplying by $U/U$ expresses each period as a sum of periods at $q+1$. Each added cotree monomial divided by $U$ is between zero and one, so every new summand converges. The two determinants prove equality of spans at each stated level.

For the reduced bulk kernel with one real direction, the original Pfaffian and any finite word of original holomorphic currents have a rational polynomial numerator and half-integer pole. Integration of bivalent chains gives integer powers with rational simplex factors. Absolute convergence and the lowest-degree polynomial on an open set of ratios imply the strict inequalities for each collected monomial. [Proof on the original sources and chains](../half-integer-wheels/README.md#a-four-loop-kernel-with-two-original-currents)

After series and parallel moves, a simple four-loop core of minimum degree three has five or six vertices. On five vertices it is the four-spoke wheel. On six it is cubic. A triangle leaves three other vertices joined in a triangle with a matching between the triangles. Without a triangle the only possibility is $K_{3,3}$. A parallel merge lowers the loop number. A surviving three-loop simple core is the tetrahedron. In that case exactly one parallel move merged two integer powers $\alpha,\alpha'$ to the half-integer $\alpha+\alpha'-q$ with factor $\Gamma(q-\alpha)\Gamma(q-\alpha')/\Gamma(2q-\alpha-\alpha')$. Series moves preserve its half-integrality. Put this exceptional edge between two terminals of the tetrahedron. Its single star has half-integer position powers and the three direct edges contribute two half-integer gamma factors. The final tetrahedron channels are $\pi,\pi^3$, and the parallel factor is rational times $\pi$. The other reductions terminate in elementary series-parallel integrals. This supplies a finite scalar calculation on every admissible four-loop bulk graph at one topological direction, at all finite holomorphic-current orders. [Wheel reduction](../half-integer-wheels/README.md) · [Core classification](../../nonSP/verify/prism_forcer/README.md)

In the stored edge orders, put $D$ for the original reduced density and $y_i$ for the original oriented current at zero-based edge $i$. The sixth vertex carries minus the sum of the five listed sources. Two mixed integrals at $q=13/2$ are

$$
\begin{aligned}
\left.\int D_{\rm prism}\,y_0y_1\right|_{(\lambda_0,\ldots,\lambda_4)=(1,2,3,4,5)}
 &=\frac{40085980609}{4365900}\pi^2-\frac{309454351}{332640}\pi^4,\\
\left.\int D_{K_{3,3}}\,y_0y_1\right|_{(\lambda_0,\ldots,\lambda_4)=(1,-1,0,1,0)}
 &=\frac{474427}{1091475}\pi^2-\frac{2927}{66528}\pi^4 .
\end{aligned}
$$

For each core the replay integrates all three original currents incident to vertex zero with $y_1$ inserted. Their signed sum equals the independently stored first-current polynomial times the source at vertex zero.

## Higher loops with three terminal vertices

Let $m\ge2$ independent trivalent vertices each join all three terminals. Allow $t$ distinct additional terminal edges. In a convergent positive-integer input, the loop number $n=2m+t-2$ is even by homogeneity. The $m$ half-power stars, $t$ remaining gamma factors and the final angular measure give the common power $\pi^{m+t/2-1}=\pi^{n/2}$. The same two-side computation gives

$$
I_q\ \in\ \pi^{n/2}\big(\mathbb Q+\mathbb Q\pi^2\big) .
$$

The convergence test in `three_terminal` uses just the proper induced connected subgraphs and the complement of a single edge. Adding an internal edge decreases the subset margin by $q-\alpha_e>0$. With all three terminals, omitting a trivalent vertex of incident total weight $s$ increases the margin by $2q-s$. With two terminals $i,j$ the initial margin is the direct edge power when present and $q$ otherwise. Each added trivalent vertex changes it by $\alpha_i+\alpha_j-q$. The minimum includes every negative change. With one terminal the induced subgraph is a tree. These tests implement every strict inequality.

For independent six- and eight-loop evaluations at $q=5/2$, an all-unit Schwinger star gives $\pi/(uvS)$ and a single power two on the leg opposite $v$ gives $2\pi/(vS)$ after fixing the unit side. For $K_{3,4}$ take three stars doubled on the same leg and one all-unit star. On the normalized perimeter triangle the prefactor is $32\pi^3/3$ and the integrand is $V^{-3}\prod_i(1-U_i)$, where $V=U_2$. The inner integral of the other two factors is $\int_0^V z(V-z)\,dz=V^3/6$. This gives $8\pi^3/9$. Doubling three different legs instead gives $(U_1U_2U_3)^{-1}\prod_i(1-U_i)$. Its integral is $5/2-3\zeta(2)/2$, giving $80\pi^3/3-8\pi^5/3$.

For $K_{3,5}$ double one leg on each star. With multiplicities $(4,1,0)$, the preceding inner integral gains the factor $1-V+z$, giving $(1-V)V^3/6+V^4/12$. Including $V^{-3}(1-V)$ gives the integral $5/72$. For multiplicities $(2,2,1)$ the two-side integral is $\int\prod_i(1-U_i)/(U_1U_2)=5/3-\zeta(2)$. The common prefactor $64\pi^4/3$ gives $40\pi^4/27$ and $320\pi^4/9-32\pi^6/9$, respectively. Here $\zeta(2)=\int_0^1-\log(1-x)\,dx/x=\pi^2/6$.

## Replay

The replay compares all 5,723 archived primitive scalar orbits at $q=7/2,9/2,11/2$ and all six placements of the half-integer tetrahedron edge with independent momentum cuts. Raising the last archived level checks 22,065 distinct new scalar orbits at $q=13/2$ through 4,884 dimension identities and 43,956 marked integration-by-parts equations. The higher-loop checks use the direct simplex integrals above and 432 and 2,025 cotree shifts on the six- and eight-loop cores. A six-loop network with two direct terminal edges passes all 330 labelled convergence tests and an additional 216-term dimension shift. [Script](checks.py) · [Output](checks.log)

~~~sh
PYTHONPATH=code python3 explore/circuit-general/three-point-periods/checks.py
~~~
