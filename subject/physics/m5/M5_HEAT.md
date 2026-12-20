# Free M5 heat anomaly and shifted cotangent gauging of $E(3|6)$

**Fields and currents.** Use the flat holomorphic chart with volume form $\Omega$ and its square root. In [2210.07910](https://arxiv.org/abs/2210.07910v1), (2.21–22), (4.39), total parity combines ghost parity and intrinsic parity. The half-density doublet $\phi$ is even, the two-form $B$ is odd, and the top form $W$ is even. The holomorphic differential is $DB=\partial B$. For the field-strength Poisson bracket use [2009.07116](https://arxiv.org/abs/2009.07116v2) §4.6, (90) and the following pair, in the half-density symplectic frame of the minimal twist. Its blocks are $\epsilon^{-1},\partial,0$ where $\epsilon(u,v)=\det(u,v)$ on the doublet. These are a degenerate Poisson bracket and a Dolbeault heat prescription. The classical comparison in 2210.07910, Prop. 4.6, alone does not compute a quantum Jacobian.

For a holomorphic vector field $X$, an $\mathfrak{sl}_2$ current $A$, and an odd section $O=\ell\otimes u$ of (4.7), let $\theta$ be an auxiliary odd scalar placed on the left. Suppressing the common Dolbeault forms, use left derivatives of

$$
J_{X,A}=\frac12\int\big[\epsilon(\phi,(L_X+A)\phi)+B\wedge\iota_X B\big],
\qquad J_{\theta O}=-\theta\int\epsilon(\phi,u)\ell\wedge B .
$$

Here $L_X$ is the Lie derivative. Its half-density action is skew-adjoint under integration, and $B\mapsto\iota_XB$ is skew under the two-form/one-form pairing. Both factors of two cancel. With $B=\iota_b\Omega$ for vector coefficient $b$, the evenized odd variations are $-\theta u\ell(b)$ and $+\theta\partial(\ell\epsilon(\phi,u))$. The first minus comes from moving the odd operator through the odd coefficient of $B$. Thus the unary Hamiltonian maps $R'$ are

$$
R'_{X,A}(\phi,B,W)=((L_X+A)\phi,\partial\iota_X B,0),\qquad
R'_O(\phi,B,W)=(u\ell(b),\partial(\ell\epsilon(\phi,u)),0).
$$

**Six slots.** For $H_X(W)=\iota_XW$ and zero on the other summands, take $R_{X,A}=R'_{X,A}+[D,H_X]_+$, $R_O=R'_O$. Cartan's identity gives $L_X$ on both $B,W$. Both choices supercommute with $D$. Their cyclic supertraces agree termwise after telescoping, since any term of the difference is the supertrace of a graded commutator with $D$. For momentum shifts this uses $D(k+p)R(k)=(-1)^{|R|}R(k)D(k)$ and balanced total momentum. No division by the momentum is needed.

A wave $e^{p(z)}$ shifts the incoming field momentum $k$ to $k+p$. For vector coefficient $x$, the $X$ blocks in order are

$$
(k(x)+p(x)/2)1_2,\qquad (k+p)(x)1_3-x\otimes p,\qquad (k+p)(x).
$$

The $A$ block is $A$ on the doublet, zero on the two differential forms. The odd maps send $b\mapsto u\ell(b)$ and $\phi\mapsto((k+p)\times\ell)\epsilon(\phi,u)$, where $\iota_{r\times s}\Omega=r\wedge s$ for covectors $r,s$. The supertrace weights are $(+,+,-,-,-,+)$.

For two odd waves $(p,\ell,u),(q,m,v)$ put $z=\ell\times m$. Their bracket has vector coefficient $x=-\epsilon(u,v)z$ and

$$
A=\frac{(q-p)(z)}{2}\big[u\epsilon(v,\cdot)+v\epsilon(u,\cdot)\big].
$$

On $\phi$ the anticommutator gives $-(k+q)(z)u\epsilon(\phi,v)+(k+p)(z)v\epsilon(\phi,u)$, the required half-density and $A$ actions. On $B$, use $(r\times\ell)m(b)-(r\times m)\ell(b)=r(z)b-zr(b)$ for $r=k+p+q$. On $W$ both compositions vanish. Hence

$$
[R_{O_1},R_{O_2}]_+-R_{[O_1,O_2]}
  =-[D,H_X]_+,
\qquad
(\phi,B,W)\longmapsto (0,-\iota_X\partial B,-L_X W).
$$

The even identities follow by naturality. The three-odd homotopy compatibility follows from $u\epsilon(v,w)+v\epsilon(w,u)+w\epsilon(u,v)=0$, multiplied by the common alternating three-form contraction. Also $[L_Y,H_X]=H_{[Y,X]}$ and $H_XH_Y=0$. All unary vertices preserve the subspace with zero $W$, while $H_X$ maps $W$ into that subspace and kills it. A wheel containing such a homotopy has zero trace in Dolbeault gauge.

**Half and sign.** Quadratic Wick vertices carry $1/2$ with two graded-symmetric half-edge assignments per vertex. For four distinct labels the two choices at each vertex cancel those factors. The three unoriented cycles become six directed cycles with weight $1/2$. On a Cartan doublet $A=\operatorname{diag}(1,-1)$ this yields $\tfrac12\mathrm{tr}(A^4)=1$, the single paired-field normalization in convention U. This uses $e^S$, the complex orientation, $d^3z$ in front, and $\int d^3z\wedge K_t=1$ for the Dolbeault heat kernel $K_t$.

For homogeneous unsuspended inputs the trace word of permutation $\pi$ has ordinary alternating sign $\operatorname{sgn}(\pi)$ and Koszul sign $(-1)^{\#\text{ inversions of odd labels in }\pi}$. Indeed, adjoining independent odd scalars to the $r$ odd inputs gives $(-1)^{\binom r2}$ both in the composed scalar-extended maps and in extending the original multilinear functional. Those factors cancel. Restoring odd scalars to their original order gives the stated Koszul sign. The balanced determinant changes by the ordinary alternating sign, canceling it. Multiplying each successive matrix on the left makes the trace word the reverse of the traversal. Its extra odd inversions give

$$
(-1)^{\binom r2}=+1,-1,+1\qquad(r=0,2,4).
$$

The replay implements the sign directly in trace order.

**Heat.** For one ordered circuit let $S_i$ be the sum of source momenta strictly preceding the vertex $i$. Index the incoming heat times $t_i$ by that vertex. A holomorphic derivative at the receiving end acts only on the Gaussian, producing $\bar z_e/(4t_i)$ for the sending-minus-receiving displacement $z_e$. All connected barred-barred covariances vanish. Write $U$ for the sum of times, $s_i=t_i/U$. Momentum conservation and zero time-weighted circulation give the incoming currents

$$
k_i=S_i-\sum_{\substack{0\le j\le3\\\mathrm{incoming\ edges}}}s_j S_j .
$$

On the facet $t_j=\varepsilon$, $t_i=\varepsilon s_i/s_j$ for $i\ne j$. Its absolute Jacobian is $\varepsilon^3/s_j^4$, so the scalar factor $\varepsilon\,d^3t/U^4=d^3s$ on the chamber $s_j=\min_i s_i$. The four chambers fill the simplex up to measure zero. With $\Delta$ the determinant of the first three original source momenta, the ordered signed convention U multiplier before the trace permutation signs and the self-pairing half is $\Delta/(3!(2\pi i)^3)$ times a normalized simplex expectation. The moment for nonnegative integer exponents $n_i$ is

$$
\mathbb E\prod_{i=0}^3s_i^{n_i}=
\frac{3!\prod_{i=0}^3n_i!}{(3+n_0+n_1+n_2+n_3)!}.
$$

Each matrix is affine, hence the integrand has degree at most four. Homogenize by $s_0+s_1+s_2+s_3=1$. For the 35-node rule the degree-four moments at nodes $4s$ require precisely the multiplier $4^4$. The independent replay expands each incoming current as a barycentric combination of the four vertex values and sums all $4^4$ choices directly. The common denominator is $4\cdot5\cdot6\cdot7=840$.

**Explicit CE counterexample.** Use coordinate covectors $e^1,e^2,e^3$ on the chart and give the five zero-based sites the momenta $(e^1,e^2,e^3,0,-e^1-e^2-e^3)$. The first three inputs are $A=\operatorname{diag}(1,-1)$ and the last two are $e^1\otimes(1,0),e^2\otimes(0,1)$. Give each pair the sign of the graded permutation bringing its two inputs to the front in order, using the ordinary sign times the Koszul sign. Omitting the common $(2\pi i)^{-3}$, the only nonzero terms of the corrected differential are

$$
(0,3)\quad\frac18,\qquad(1,3)\quad\frac18,\qquad
(2,3)\quad\frac14,\qquad (3,4)_A\quad-\frac12.
$$

Their sum is zero. Taking the Koszul sign in traversal order gives $-1$.

## CE identity without sampling

Use trace order throughout this paragraph. Let $S_0=0$ and $S_{i+1}=S_i+p_i$ in this order, ending at zero. The symbol $M_i$ takes momentum $k-S_{i+1}$ to $k-S_i$. Thus the ordered heat integral without its universal scalar is

$$
F(w_0,w_1,w_2,w_3)=
\int_{[S_0,S_1,S_2,S_3]}\operatorname{Str}(M_0M_1M_2M_3)\,d^3k .
$$

Here the bracket denotes the oriented affine simplex in complex momentum space, with real barycentric parameters. Its holomorphic Jacobian is $\det(p_0,p_1,p_2)$. This is the previous incoming-current integral written in reverse traversal order. Write $\operatorname{Alt}_n$ for the unnormalized sum over permutations with the ordinary alternating sign times the Koszul sign. The tensor cochain is $\operatorname{Alt}_4F/(8(2\pi i)^3)$, where eight is the product of four rotations and two orientations.

For five inputs integrate the polynomial three-form $\operatorname{Str}(M_0M_1M_2M_3M_4)d^3k$ over the boundary of $[S_0,S_1,S_2,S_3,S_4]$. The form is closed, so the boundary sum vanishes. After $\operatorname{Alt}_5$ all five faces agree with the face omitting $S_1$. A cyclic permutation of five vertices preserves orientation, the shift of $k$ is a translation, and graded trace cyclicity supplies the Koszul sign of that permutation. The selected face has sign $-1$. Exchanging its first two inputs keeps the other four vertices fixed and turns $M_0M_1$ into the graded commutator. Its $[D,H_X]_+$ defect drops out under the cyclic supertrace. Each ordered pair with the remaining three inputs permuted is therefore precisely the CE bracket term. For four vertices a cyclic rotation has ordinary sign $-1$, supplied by the oriented simplex, so fixing the bracket in the first position loses only a factor four. With the CE pair convention above the boundary sum after alternation is $-10(2\pi i)^3$ times the tensor CE differential. This proves closure, including degenerate momenta.

## The classical coupling requires higher currents

Work on the flat chart with polynomial holomorphic jets, integrated modulo total derivatives, and extend all maps to Dolbeault forms by the graded rule. Use the linear differential $\delta W=\partial B$, $\delta B=\delta\phi=0$ on the polynomial coordinate algebra. The $W$ variables are Poisson-central and $\partial^2=0$, so $\delta$ preserves the Poisson bracket. Let $c$ be the shifted gauge field and $s$ its Chevalley–Eilenberg differential, $sc=-[c,c]/2$. Take the shifted cotangent interaction with this differential. The matter interaction $J$ satisfies

$$
(\delta+s)J+\frac12\{J,J\}=0.
$$

The bracket is the even holomorphic Poisson bracket before Dolbeault integration. The linear current above gives $J_1=J(c)$. The terms $J_j$ below are homogeneous of gauge degree $j$ and quadratic in the matter variables.

At each positive gauge degree polarize the gauge inputs, then integrate by parts until the first gauge input is undifferentiated. The resulting coefficient is unique by the fundamental lemma of the calculus of variations with arbitrary compactly supported test forms. Thus no total derivative relations remain among its other jets. The jets of $\partial B$ are independent linear coordinates in the space of $B$ jets. Indeed, for a top form $\omega$ with homogeneous polynomial coefficient of degree $m$, the Euler vector field $E$ about the jet point gives

$$
\partial\left(\frac{\iota_E\omega}{m+3}\right)=\omega .
$$

Take these coordinates and a complementary set of $B$ jets. The odd derivation replacing each jet of $\partial B$ by the corresponding jet of $W$ and killing the other coordinates has anticommutator with $\delta$ equal to the number of paired jets in a monomial. Divide by this number when positive, set the result to zero otherwise and restore graded symmetry of the gauge inputs. This gives a local homotopy $h$ satisfying $\delta h+h\delta=1-\pi$ on gauge-polarized functionals, where $\pi$ projects to the unpaired jets. In particular $\delta$-cohomology is concentrated at $W$-degree zero and is tested by restriction to $\partial B=0$.

The linear current alone fails off shell. If $B=\iota_b\Omega$ has momentum $k$, the $\phi$-component of $([R'_X,R'_O]-R'_{[X,O]})B$ is $u\ell(x)k(b)$. For $x=b$ the first coordinate vector and $\ell=k=e^1$, it equals $u$.

On closed $B$ the Hamiltonian maps are a strict representation. Indeed $\partial\iota_X B=L_X B$ there, and the odd-odd defect vanishes on the propagating slots. Thus the quadratic bracket defect $sJ_1+\{J_1,J_1\}/2$ has zero Hamiltonian vector field there. Its $\phi$ variational derivative vanishes, and its one-form variational derivative with respect to $B$ is $\partial$-closed. Locally $B=\partial C$ for a one-form $C$. Euler polarization in the two matter slots and integration by parts therefore give zero for the restricted functional. Equivalently, vary the undifferentiated first gauge input freely and use formal exactness of closed two-form jets. This step rules out a residual central quadratic term.

By the graded Jacobi identity each new lowest-degree defect is $\delta$-closed once the preceding degrees vanish. The two needed corrections with the displayed sign convention are

$$
J_2=-h\left(sJ_1+\frac12\{J_1,J_1\}\right),\qquad
J_3=-h\left(sJ_2+\{J_1,J_2\}\right).
$$

They contain respectively one and two $W$ jets. The degree-four defect $sJ_3+\{J_2,J_2\}/2$ is closed and quadratic of $W$-degree two. Its homotopy would have $W$-degree three, impossible for a quadratic, hence the defect vanishes. All brackets involving $J_3$ vanish by centrality. The pure cotangent classical equation is the Jacobi identity. Independent tensors have zero mutual bracket.

### Explicit correction at arbitrary gauge functions

Take even inputs over an auxiliary Grassmann algebra. For $g=(X,A,\theta\ell\otimes u)$ put $P_g=\theta\epsilon(\phi,u)\ell$, extended by linearity in the odd component. For $g,h,j$ let $X,Y,Z$ be their vector fields. Polarize with the exterior gauge variables on the left, so that $\delta$ crosses $r$ such variables in $J_r$. A choice of currents is

$$
\begin{aligned}
J_1(g)&=J_{X,A}-\int P_g\wedge B,\\
J_2(g,h)&=\int\big[B(X,Y)-P_h(X)+P_g(Y)\big]W,\\
J_3(g,h,j)&=\int W(X,Y,Z)W .
\end{aligned}
$$

For an evenized input use $\{J_1(g),F\}=-R'_g F$ on functionals, with the Hamiltonian vector field acting on field arguments. The identity $[L_Y,\iota_X]=\iota_{[Y,X]}$ and integration by parts give

$$
\begin{aligned}
J_{[X,Y]}(B)&=-\int\iota_X B\wedge L_Y B,\\
\{J_X,J_Y\}(B)-J_{[X,Y]}(B)
&=\int\iota_X B\wedge\iota_Y\partial B
=\int B(X,Y)\partial B .
\end{aligned}
$$

For $h$ purely odd, the identity $L_XP_h=P_h(L_X\phi)+P_{[X,h]}(\phi)$ uses the opposite half-density weights of $\phi$ and $h$. Consequently

$$
\{J_X,J_1(h)\}-J_1([X,h])
=\int\left[(L_XP_h)\wedge B+P_h\wedge\partial\iota_XB\right]
=-\int P_h(X)\partial B .
$$

The current algebra terms follow from invariance of $\epsilon$. The two-odd defect has zero Hamiltonian vector field already on arbitrary $B$ by the anticommutator above with $R'_X$. Its $B$-dependence is algebraic, so its $B$ variational derivative cannot be closed for every first jet unless zero. Its $\phi$ derivative also vanishes. This proves the degree-two equation with no constancy assumption on the gauge inputs.

For three vector fields, the coefficient of $sJ_2+\{J_1,J_2\}$ is the integral of $W$ times

$$
\sum_{\substack{(X,Y,Z)\\\mathrm{cyclic}}}
\left[-B([X,Y],Z)-(\partial\iota_XB)(Y,Z)\right]
=-(\partial B)(X,Y,Z)+3(\partial B)(X,Y,Z).
$$

Here the terms with $[X,Y]$ cancel the derivatives of the vector fields in the cyclic expression for the exterior derivative. In every other sector the coefficient of $W$ has no derivatives of $B$. Indeed the only source is $R'_X B$ applied to $B(Y,Z)$. The closed degree-three defect is $\delta$-exact by the jet argument, so its variational derivative with respect to $W$ lies in the ideal of the jets of $\partial B$, since $\delta$ commutes with that derivative. A coefficient free of all derivatives of $B$ in this ideal is zero. Finally $\delta$ crosses three exterior gauge variables, giving $-2(\partial B)(X,Y,Z)W$. The degree-four check above applies without change.

## Local perturbative equation

Use the flat Dolbeault heat kernel with the stated constant-coefficient Poisson operator acting on each edge. The free holomorphic differential supercommutes with the Dolbeault gauge fixing. The $W$ contraction vanishes identically. For a connected diagram with $g$ cotangent interaction vertices and $m_j$ vertices of type $J_j$, each gauge contraction consumes one cotangent field and each matter contraction consumes two noncentral fields. Writing $e_g,e_m$ for the two edge counts and $L$ for the loop number gives

$$
e_g\le g,\qquad 2e_m\le 2m_1+m_2,\qquad
L=e_g+e_m-g-m_1-m_2-m_3+1\le1-\frac{m_2}{2}-m_3 .
$$

A loop forces $m_2=m_3=0$ and both bounds to be saturated. Every matter vertex then belongs to a pure matter cycle. Mixed graphs can only attach gauge trees to that cycle. The flat local heat anomaly with holomorphic derivative decorations is supported on graphs satisfying $3v=2e+4$ and $3v'\ge 2e'+4$ for every edge subgraph, by Wang [2401.08113v4](https://arxiv.org/abs/2401.08113v4), Definition 16 and Theorem 6. A tadpole already vanishes on the diagonal by the barred differential forms, including after holomorphic differentiation. With one loop $e=v=4$ and any proper cycle would violate the inequality. Only the pure four-cycles survive. This last exclusion concerns local anomaly terms. Trees may occur in the effective action.

In the cotangent vertex each of the two equal gauge slots can lie on the cycle, canceling the bracket factor $1/2$. The distinguished dual slot orients the cycle. Thus its trace is paired, with no factor $1/2$. Shifting the adjoint by one reverses its supertrace. The conventional shift of each homogeneous endomorphism by $(-1)^{|w|}$ multiplies to $+1$ for an even trace word. The only relative sign is the global minus.

For three linearly independent momenta a complex linear change of frame sends them to $e^1,e^2,e^3$, with the fourth determined by balance. Both traces transform with the same determinant and half-density factors. Dependence gives zero by the explicit determinant. At the standard frame it therefore suffices by multilinearity to test a basis in each slot, with the tags sorted by super-antisymmetry. Odd numbers of odd inputs yield zero supertrace. For zero, two and four odd inputs the counts are

$$
5\cdot3^4+3\cdot3^2\cdot6^2+6^4=2673 .
$$

The attached replay compares the adjoint constructed from the bracket with the tensor Hamiltonian constructed from $\partial\iota_X$. It finds literal equality of the unshifted paired adjoint cochain with 26 self-paired tensor cochains on every component. On four identical Cartan insertions $\operatorname{diag}(1,-1)$ the even adjoint contributes $2\cdot2^4=32$ and the three odd doublets contribute $-3\cdot2=-6$. The tensor contributes $1$. Hence, for $N$ independent copies, the integrated local perturbative equation has vanishing tree defect after the two corrections, one-loop term $(N-26)$ times the tensor cochain and no terms above one loop. It holds at $N=26$ under these flat Poisson and heat hypotheses. This calculation does not establish a global action on curved backgrounds, an untwisted gauging, or a bulk quantization.

## Replay

Run `python3 -B m5_heat.py` with the standard library. [m5_heat.py](m5_heat.py), SHA-256 `ffc7e9f04a2b4940e24b15556f0970c76292639fa4966e73cb577ffc2bc8fc3f`. See [m5_heat.log](m5_heat.log).

The two seeded batches each test 600 tensor and 600 adjoint brackets. The first selects all six distinct-position pairs in XAOO, so XO and AO each occur twice. It gives 85 strict tensor failures. The second takes one representative pair of each type from XXAAOO and gives 90. All homotopy identities and all strict adjoint identities pass. The script counts 70 moments through degree four, checks the correction on the five-input witness, expands a nonzero example of each active sector directly, checks 84 supertraces and verifies all 2673 components.

Signed, Codex M5 heat reviewer, independent AI calculation, 2026-12-20.
