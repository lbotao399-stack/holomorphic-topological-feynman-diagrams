# Independent calculation for the scalar period theorems

The statements under review are [8.3–8.5 and 8.13](../../foundations/text/sections/s08_periods.tex). I checked them against [Paper I](../../../papers/I_circuits/sections/periods.tex). The integer three-point upper bound retains its external hypotheses. The calculations proving sharpness below need no master table. No dimension claim requires linear independence among the odd zeta values.

## 8.3. Stabilization

At the exceptional divisor of a proper bridgeless edge set $S$ scale its times by $r$. The minimum cotree degree there is the cycle rank $h(S)$, attained by extending a maximal forest of $S$. Thus the order of the pulled-back projective form is
$$
|S|-1+\sum_{\substack{e\in S\\\mathrm{edges}}}(\alpha_e-1)-qh(S)
=\alpha(S)-qh(S)-1\ge0 .
$$
Here $\alpha(S)$ is the total power on $S$. The same calculation applies to the original coordinate divisors. For a flag choose a forest greedily from the innermost set out, achieving all minima at once. Positivity of the resulting constant term separates the lifted simplex from the strict transform of the graph hypersurface. This proves regularity off that transform and the relative graph-motive inclusion of Paper I. Only **proper** sets enter the divisor test. The full edge set has no projective coordinate centre. Finite-dimensionality also follows from the independent [orthant and sector constructions](../../evaluator/review3/bulk/periods.md). Multiplying by $U/U$ lifts every period to a sum of positive convergent periods at the next pole. The finite-dimensional union has a finite basis, and its largest basis level suffices for stabilization.

## 8.4–8.5. One-link transform and the two lattices

Use integer spokes $a_i$, rims $\rho_i$ and $\beta_i=q-\rho_i$. The position normalization follows by Gaussian integration and inversion of all Schwinger times. Each position variable has measure $d^{2q}x/\pi^q$ and each edge contributes $\Gamma(q-\alpha_e)|x-y|^{-2(q-\alpha_e)}$. Fixing a squared radius to one contributes $1/\Gamma(q)$. Write $v$ for the log-radius difference and $\nu$ for the harmonic degree. The following calculation obtains the link transform directly from a Gaussian mean.

For a homogeneous harmonic polynomial $H_\nu$ and $|x|=1$,
$$
\int_{\mathbb R^{2q}}\frac{H_\nu(y)\,d^{2q}y}
{\pi^q(y^2)^a((x-y)^2)^\beta}
=
H_\nu(x)
\frac{\Gamma(a+\beta-q)\Gamma(q-\beta)\Gamma(q-a+\nu)}
{\Gamma(a)\Gamma(\beta)\Gamma(2q-a-\beta+\nu)}.
$$
Indeed the two Schwinger coefficients $t,u$ give the Gaussian centre $ux/(t+u)$. Every positive power of the Laplacian annihilates $H_\nu$, so its mean is $(u/(t+u))^\nu H_\nu(x)$. Integrating $t+u$ then $u/(t+u)$ gives the formula. Take $a=q+(\nu-\beta-w)/2$, $|\Re w|<\beta$. The radial factor becomes $2e^{wv}/\Gamma(q)$ times the angular kernel $[2(\cosh v-x\cdot\omega)]^{-\beta}$ on the probability sphere. For $s=\nu+q-1$ and $d=\rho-1$ the bilateral transform of its eigenvalue is
$$
\frac{2^{2\rho-1}\Gamma(q)\Gamma(\rho)}
{\Gamma(\beta)\prod_{k=0}^{d}((s+2k-d)^2-w^2)} .
$$
This follows by shifting the two numerator gamma arguments by $\rho$ to the denominator arguments.

Use $c_i-c_{i-1}=2a_i+\rho_i+\rho_{i-1}-2q$ and $w=z-c_i$. Translate the least doubled node $c_i-d_i+2k$ to zero and halve all nodes. Let $N_j$ count occurrences of $j$, $W$ be the largest node, $R$ the rim power total. Twice the convergence margin on the fan $i+1,\ldots,j$ is $2(q-1)-(c_i+d_i)+(c_j-d_j)$. The rim and single-edge complements give $R>q$, $\alpha_e<q$. Thus $W<q-1$, and one contour lies in every link strip. Conversely these inequalities suffice by completing each connected nonspanning subgraph to the induced graph, whose hub intervals add, and each spanning proper subgraph up to one missing edge.

For distinct radii the angular kernels are smooth. Their harmonic eigenvalues are nonnegative by the positive Laplace mixture of exponentials of the dot product and the tensor-power expansion of each exponential. The trace can therefore be integrated by degrees. The log-radius factor $2^{n-1}/\Gamma(q)^n$, link transforms and the contour rescaling give
$$
\begin{aligned}
I_q&=\prod_i\Gamma(q-a_i)\Gamma(\rho_i)
\sum_{\substack{\nu\ge0\\\mathrm{harmonic\ degrees}}}M_q(s)F(s),\\
M_q(s)&=\binom{\nu+2q-1}{2q-1}-\binom{\nu+2q-3}{2q-1},\\
P(w)&=\prod_j(w-j)^{-N_j},\qquad
F(s)=(-1)^R\sum_{\substack{j\\\mathrm{occupied\ nodes}}}
\operatorname{Res}_{w=j}P(w)P(w-s).
\end{aligned}
$$
Here $M_q$ counts harmonic polynomials by subtracting multiples of $x^2$. Translation and the zero sum of all residues give $F(-s)=-F(s)$. A collision at $s=j-l$ has order at most $N_j+N_l-1$ by differentiation at $w=j$. The vertical line $\Re w=(W+s)/2$ gives $|F(s)|\le C s^{1-2R}$ for $s\ge2W+1$ by scaling the imaginary coordinate. Hence $M_qF$ is summable and has no polynomial part.

For integer $q$, $M_q$ is even with a double zero at zero and simple zeros at nonzero integer shifts $|h|<q-1$. Off zero, order $2n-1$ before multiplication would require two nodes both occupied by every block. This is possible, but the resulting order $2n-2$ is even and cancels between opposite poles. Thus only odd weights through $2n-3$ remain. Simple-pole divergences cancel because the sum of the residues vanishes. Finite initial segments are rational. At $q=2$ homogeneity forces every power to be one and $F(s)=\binom{2n-2}{n-1}s^{1-2n}$.

For half-integral $q$, consecutive doubled blocks have opposite parity, so $N_j\le n/2$. Now $M_q$ is odd and $M_qF$ even. Opposite poles use the same summation lattice and cancel odd weights separately on each. Even reciprocal-power sums start at $1$ or $1/2$ up to a rational initial segment, contributing $\zeta(w)$ or $(2^w-1)\zeta(w)$. The order bound $n-1$ gives even weights through $n-2$. The gamma factor supplies $\pi^{n/2}$ times a rational number.

### Integer sharpness

At $q=3$ each two-node pattern $1\le N_0,N_1\le n$, $N_0+N_1\ge n+1$ is realized by the cyclic centres $1,2,0$ repeated respectively $N_0+N_1-n,n-N_0,n-N_1$ times in three successive groups. Centre 1 has rim power 2, the others 1. The drift equation gives spokes 1 or 2. The top weight is already supplied by the $q=2$ shift.

For the remaining weights take generating variables $x,y$ of degrees $N_0-1,N_1-1$. The two geometric sums replace the residue integrand by
$$
\frac{1}{(w(s-w)-x)((w-1)(s+1-w)-y)} .
$$
At the two left roots, with $p=\sqrt{s^2-4x}$ and $r=\sqrt{s^2-4y}$ continued from $p=r=s$, the residue sum is
$$
\frac{2}{pr}\left(\frac1{p+r-2}+\frac1{p+r+2}\right).
$$
Near $s=\pm1$ its simple poles move to $\pm\sigma$, with $\sigma^2=1+2(x+y)+(x-y)^2$ and $\sigma(0,0)=1$. Both residues are $1/\sigma$. For odd $3\le w\le2n-5$ the sum of the residues after multiplying $M_3F$ by $s^{w-1}$ is zero by decay at infinity. Subtracting these residues from those using the local powers $(s-h)^{w-1}$ leaves only the two moving poles. The channel functions are
$$
g_w=\frac{\sigma(\sigma^2-1)}6\left((\sigma-1)^{w-1}-\sigma^{w-1}\right),
\qquad
g_0=-\frac{\sigma(\sigma+1)}{12}-\frac{\sigma^2-1}{12}.
$$
For the rational term the three initial segments subtract the regular part at $s=1$ and the principal part from $-1$ evaluated at zero. The first equals $M_3(\sigma)/(\sigma(\sigma-1))$ since $M_3(1)=0$, the second $M_3(\sigma)/\sigma^2$.

A functional annihilating the rows thus gives a polynomial $f$ in these $g$'s with zero coefficients in the box $0\le i,j<n$, $i+j\ge n-1$. Expand $f(\sqrt{1+t})$ in $t$. At total degree $n-1$ the independent monomials in $x+y$ and $(x-y)^2$ kill its coefficients from $\lceil(n-1)/2\rceil$ through $n-1$. Each next degree $M\le2n-2$ kills one more by $[x^{n-1}y^{M-n+1}]$. If $G_<$ denotes the preceding truncation below $\lceil(n-1)/2\rceil$, then $f(\sigma)-G_<(\sigma^2-1)$ has degree at most $2n-2$ and a zero of multiplicity at least $2n-1$ at $\sigma=1$. Thus $f$ is even. The odd parts of $g_0,g_w$ have distinct leading degrees $1,w$ and coefficients $-1/12,(w-1)(w-2)/12$. The functional vanishes. Strict growth from $q=2$ follows by Apéry, since a single rational line containing $1,\zeta(3)$ is impossible.

### Half-integer sharpness

I checked the [two-block construction](../../../explore/circuit-general/half-integer-wheels/README.md). For $n=2m$ and all rim powers 1, choose $q=n-1/2$, spokes $n-1$ repeated $n-1$ times then $m-1$. All nodes are simple, so this positive period supplies the rational channel after extracting $\pi^m$. For $2\le u\le m$ use $L=m-u+1$ and $q=k+1/2$, $L+1\le k\le2L$. Take $u-1$ pairs $(k,k-1)$, then $2L-1$ copies of $k$ and one $k-L$. The multiplicities are $u$ at $0,1/2$ and one at $1,3/2,\ldots,L-1/2$.

For $u\ge3$ a simple node paired with any node has order at most $u<2u-2$. Thus **one** such pole level suffices. For $u=2$ combine the $L$ levels after removing the rational gamma factors. Their multiplicities are $M_{L+3/2}$ times polynomials in $s^2$ of successive degrees $0,\ldots,L-1$, so one can insert the factor $\prod_{j=1}^{L-1}(s^2-j^2)$ to kill the additional integer poles at top order. Changing the start changes only the rational term.

Write $M$ for the chosen multiplicity and $A,B$ for the leading Laurent coefficients of $P$ at the repeated nodes. At weight $v=2u-2$ the coefficient, up to the common nonzero signed binomial factor, is
$$
(2^v-1)M'(0)(A^2+B^2)+2M'(1/2)AB.
$$
Indeed a pair of leading poles contributes order $2u-1$ before the simple zero of $M$. Factoring $M$ gives $|M'(1/2)/M'(0)|=2\prod_{a>1/2}(1-1/(4a^2))\le2$ over its other positive roots. Since $2^v-1\ge3$, cancellation is impossible. Nesting lifts these witnesses to $q=n-1/2$.

[Independent interpolation](radial.py) evaluates the unsplit rational function at regular frequencies and recovers its numerator using the degree bound above. It divides at each pole only after interpolation. [Log](radial.log) checks all indicated two-node rows through $n=10$, odd dimensions through $n=14$ using a single row at each weight, and controls at $q=7,5/2$.

## 8.5. Prism and bipartite cores

Use [the three-terminal representation](../../../explore/circuit-general/three-point-periods/README.md) with opposite distances $a_i$, position powers $\beta_i$, $i=0,1,2$. The prism is dual to a triangular bipyramid, with two integer-power stars and three direct terminal edges, all powers $\alpha$. The $K_{3,3}$ representation has three stars of powers $q-\alpha$. At one star Gaussian integration with coefficients $t_i$ followed by $s_i=t_jt_k/(t_0+t_1+t_2)$ gives
$$
\int_{s_i>0}
\left(\frac1{s_0}+\frac1{s_1}+\frac1{s_2}\right)^{-b}
\prod_i s_i^{\nu_i} e^{-a_i^2s_i}\frac{ds_i}{s_i},
\qquad
b=2q-\beta_0-\beta_1-\beta_2,\quad
\nu_i=q-b-\beta_i.
$$
The inverse is $t_i=(s_0s_1+s_0s_2+s_1s_2)/s_i$. In log coordinates the derivative is minus the identity plus a rank-one matrix with trace 2, so its determinant is one.

Choose the least integer $m\ge0$ with $b'=b+m>0$. Multiply the power $-b'$ by the degree-$m$ multinomial in $1/s_i$. This reduces even $b\le0$ to positive terms. In a term with multinomial indices $k_i$ use the gamma parameter $v^2/4$ for the power $-b'$. The three factors become
$$
C_\nu(a,v)=\int_0^\infty s^{\nu-1}e^{-a^2s-v^2/(4s)}\,ds,
\qquad \nu=\nu_i-k_i.
$$
Every index is half-integral. Completing the square after $s=x^2$ gives $C_{1/2}=\sqrt\pi e^{-av}/a$ (the substitution $x\mapsto v/(2ax)$ supplies the second half of the Jacobian). Generate all indices from
$$
C_{\nu+1}=-\partial_{a^2}C_\nu,\qquad
C_{\nu-1}=-4\partial_{v^2}C_\nu.
$$
Use only upward derivatives for positive indices and downward for negative ones. All resulting Laurent terms are positive. A term of total $v$ power $j$ after extracting the exponentials integrates to
$$
\frac{2^{1-2b'}\Gamma(2b'+j)}{\Gamma(b')(a_0+a_1+a_2)^{2b'+j}} .
$$
Convergence forces $2b'+j>0$ individually. The star constants carry $\pi^{3/2}$ for the prism and $\pi$ for $K_{3,3}$.

Set $a_2=1$, $U_i=2a_i/(a_0+a_1+a_2)$, $h=q-3/2$. For a remaining monomial $\prod_i a_i^{e_i}(a_0+a_1+a_2)^c$ we have $e_0+e_1+e_2+c=-4q$. In the triangle $0<U_i<1$, $U_0+U_1+U_2=2$, the axial coordinate of the final integration point is $(1+a_0^2-a_1^2)/2$ and the transverse radius squared is $4\prod_i(1-U_i)/U_2^4$. The Jacobian is $2/U_2^3$. Including the fixed squared radius gives
$$
\frac{2^{c+2+2h}}{\sqrt\pi\,\Gamma(q)\Gamma(q-1/2)}
\int\prod_i U_i^{e_i+1}(1-U_i)^h\,dU_0\,dU_1.
$$
The common constant is now a rational multiple of $\pi^2$.

Expand the nonnegative powers at common cutoff $U_i\ge\delta$. If all three exponents are negative, insert $(U_0+U_1+U_2)/2$ until some exponent is nonnegative, then eliminate that variable. The third cutoff removes only a vanishing corner for any two-side term. For powers $a,b$ of $u,v$ with $u+v>1$, let $B(a,b)$ denote the constant term of $\int_\delta^{1-\delta} u^a(1-u)^bdu$. It is rational, by $B(a,b)=B(a+1,b)+B(a,b+1)$ when both powers are negative and polynomial expansion otherwise. For $b\ne-1$, integration in $v$ gives the constant term
$$
\frac{B(a,0)-B(a,b+1)-[b\le-2]\,(-1)^{-b-2}\binom{a}{-b-2}/(-b-1)}{b+1}.
$$
Omit the bracketed term entirely for $b\ge0$. It comes from the interval $1-\delta<u<1$, where the lower $v$ bound is $\delta$. For $b=-1$ interchange $a,b$ unless both equal $-1$. In the latter case the value is $\int_0^1-\log(1-u)\,du/u=\pi^2/6$. This proves the two-channel bound directly. Linearity recovers the original convergent integral.

[Exact replay](odd_cores.py) gives the determinants $-353/38880$ and $2599/291600$ of the two pairs of $q=7/2$ witnesses in the cited edge orders. [Log](odd_cores.log). The shift gives equality thereafter.

## 8.13. Independent lower bounds

Use prism order $(01,02,12,34,35,45,03,14,25)$ and lexicographic orders for $K_{3,3}$ and $K_5$. Number strings below encode the successive powers. The position graph dual to the prism has two star centres and terminals $0,1,2$. Its two incident triples are the first six powers, its direct edges $01,02,12$ the last three. This representation has exactly the prism normalization by cotree duality.

At $q=3$ integrate the divergence at the first centre $z$ with vector $z-x_0$ and incident powers $(2,1,1)$. The diagonal coefficient is $6-4-1-1=0$. Differentiating the other two lines and using the cosine identity gives
$$
\sum_{\substack{i=1,2\\\mathrm{terminal\ legs}}}
\left[I(\mathrm{raise\ leg}\ i,\ \mathrm{lower\ leg}\ 0)
-I(\mathrm{raise\ leg}\ i,\ \mathrm{lower\ direct}\ 0i)\right]=0.
$$
All gamma factors of powers 1 and 2 equal one. At fixed distinct terminals the divergence flux vanishes at each centre collision and at infinity by radial power counting. Every resulting integral converges separately. A deleted direct edge leaves a four-spoke wheel with hub the opposite terminal. Its Schwinger powers are three minus its surviving position powers.

In lexicographic order of the six prism orbits, using the inputs $211211121,211211112,211112121,211112211,211212111,211122111$ gives a six-equation system of determinant $-4$. The wheel evaluations and rational elimination give the following coefficients in order $1,\zeta(3),\zeta(5)$.
$$
\begin{array}{c|rrr}
112112112&1/6&5/3&-5/3\\
112112211&0&5/3&-5/3\\
112121112&-1/6&1/2&0\\
112121121&0&-7/6&5/3\\
112122111&0&-7/6&5/3\\
112221111&0&5/3&-5/3
\end{array}
$$
The first three rows have determinant $5/36$. This covers the dual graph as well.

For $K_{3,3}$ the $q=3$ inputs $111112122$ and $111112221$ have one star of three position powers 2. Inverting at one terminal reduces it to the convolution of two powers 2 in dimension six, with coefficient $\Gamma(1)^3/\Gamma(2)^3=1$. Undoing inversion supplies all three direct powers 1. The remaining star powers are three minus the remaining original powers. This gives prism rows five and six.

For another source of periods take an edge $i$ with power zero in a vector $b$ whose restriction to $G/i$ converges at level 3. In a projective chart fixing another edge, integration of $-\partial_{t_i}U^{-3}$ gives
$$
I_3(G/i;b_{\hat\imath})=
3\sum_{\substack{C\ni i\\\mathrm{cotrees}}} I_4(G;b+\mathbf1_C).
$$
Every term converges by positivity. For $K_{3,3}$ take $i=03$, $b=021221211$. The contracted wheel has hub $03$ and rim order $1,4,2,5$. Its value is $-1/6+\zeta(3)/2$, from 36 terms at level four. The two preceding rows and this one have determinant $5/36$.

For $K_5$ use position powers $\beta_{ij}=q-\alpha_{ij}$. Inversion at vertex $r$ interchanges it with infinity. Fix another vertex on the unit sphere. The inversion Jacobian and distance factors give a new vertex $5$ with powers $2q-\sum_{\substack{j\ne i\\\mathrm{other\ vertices}}}\beta_{ij}$ to each surviving vertex $i$. Keep the ratio of gamma products of removed to new positive powers.

* At $q=3$, $\alpha=1122222222$ places both units at vertex 0. Inverting at 1 leaves centres $0,5$ and terminals $2,3,4$. The two stars are $211,122$, the direct powers $111$. The gamma ratio is one, so prism row six gives $5(\zeta(3)-\zeta(5))/3$. The adjacency matters in specifying this input.
* At $q=4$ use the contraction above with $i=01$, $b=0222222222$. Each pair of parallel powers $2,2$ at level three merges to power 1 with beta factor one. The tetrahedron with spokes $111$ and rim $222$ gives $1/2$, from 75 terms at level four.
* At $q=4$ take $\alpha=1223322333$ and invert at 4. The new powers to $0,1,2,3$ are $0,0,3,2$. The gamma ratio is $1/2$. Convolution of the two surviving legs supplies another $\Gamma(1)\Gamma(2)\Gamma(1)/\Gamma(3)=1/2$ and raises the position power on $23$ from 1 to 2. The tetrahedron has Schwinger spokes $122$ and rim $322$. This gives $(19/360-\zeta(3)/30)/4$.

The determinant is $1/144$. These three constructions and nesting prove the lower inclusion without the conditional upper bound. [Exact replay](integer_cores.py) · [Log](integer_cores.log).

## 8.13. Conditional upper bound

I retain the [published reduction, master-depth bounds and glue-and-cut identities](../../../explore/circuit-general/k5-boundary/uniform-certificate/README.md), and Apéry's theorem. The necessary depth is a uniform assertion for integer powers and polynomial scalar numerators. The bare list of master constants alone would leave rational prefactor poles uncontrolled.

For the prism and $K_{3,3}$ fix the momentum in one line to have square one. Indeed $U=t_i A+B$ gives the beta factor $\Gamma(\alpha_i)\Gamma(q-\alpha_i)/\Gamma(q)$ upon integrating $t_i$ in the period. The cut Schwinger form after the three Gaussian loop integrations has denominator $A^q$ and exponential $\exp(-B/A)$. Its scale integral has gamma factor $\Gamma(q-\alpha_i)$. The period is thus the three-loop cut times $\prod_i\Gamma(\alpha_i)/\Gamma(q)$. For $K_5$ the position formula fixes two vertices, leaving three independent vectors. Strict convergence in each case gives analyticity near the original dimension at fixed propagator powers by the strict sector margins.

Project the three vectors perpendicular to the fixed unit vector. For their Gram matrix $S$ the transverse density in dimension $d$ has determinant exponent $(d-5)/2$ and gamma denominator $\prod_{j=1}^3\Gamma((d-j)/2)$. The density ratio in dimensions $d+2,d$ is $8\det S/((d-1)(d-2)(d-3))$. All steps down to $4-2\epsilon$ have regular rational prefactors. Expand the polynomial in scalar products as a meromorphic identity, keeping all Laurent poles. The identity follows first in a common convergence domain with independent powers and sufficiently large dimension, then by continuation.

For $K_5$ retain any missing line as a polynomial numerator on the planar routing. With all nine nonconstant lines present, integrate the divergence with vector $x-y$ at two integrated vertices $x,y$. If their common line has power $a$ and the other three paired powers are $b_j,c_j$, the divisor is
$$
4-2\epsilon-2a-\sum_{\substack{j\\\mathrm{other\ vertices}}}b_j .
$$
It is at most $-1$ at zero. Raising $b_j$ lowers either $a$ or $c_j$. Thus $a+\sum_{\substack{j\\\mathrm{other\ vertices}}}c_j$ decreases until the first missing line. The remainder belongs to the same ordinary three-loop module as the cuts. The common normalized bubble factor per loop is an analytic unit with constant one. Applying it to the complete regular sum leaves the limit unchanged.

Here is a short calculation of the required Laurent structure. In the notation of the cited certificate, remove the logarithmic gamma terms of $P_1,P_2,P_3$. The remaining rational factors by the gamma recurrence are
$$
-\frac1{3\epsilon^2(1-4\epsilon)},\quad
-\frac{1-2\epsilon}{2\epsilon^2(1-3\epsilon)(2-3\epsilon)},\quad
\frac{(1-2\epsilon)^2}
{6\epsilon(1-3\epsilon)(2-3\epsilon)(1-4\epsilon)(3-4\epsilon)} .
$$
For slopes $(a,b)=(2,0),(1,0),(1,1)$ the Euler product gives, at weight $n$, the polynomial
$$
\frac{(-1)^n((1+a+b)^n-a^n-b^n)+(1+a)^n+(1+b)^n-(2+a+b)^n}{n}
$$
minus its value at $a=b=0$. The coefficient rows at $n=2,3,4,5$ are
$$
(0,0,0),\quad (-16,-6,-22),\quad (-24,-9,-33),\quad (-192,-42,-234).
$$
Multiplication by the three coefficients in the $N_2$ equation simplifies the three rational factors to
$$
\frac{(1-2\epsilon)^2}{\epsilon^5}\left(-\frac23,\frac14,\frac5{12}\right).
$$
Dot products with the constant row and the four displayed rows give $0,0,0,0,20$. No product of two irrational logarithmic terms occurs before order six. Thus $N_2(0)=20\zeta(5)$.

The depth bounds for coefficients of $(N_0,L_1,P_1,P_2,P_3,P_4)$ are respectively $(0,2,3,3,4,2)$. In the $N_1$ equation the multiplier of $L_1$ has a double pole with nonzero leading coefficient. Solve for $L_1$ first. Its possible coefficient pole of order two is absorbed by this inverse, leaving a regular multiple of $N_1$ and primitive coefficients of pole orders at most $3,3,2$. Hence only $N_0(0),N_1(0)$ are needed, both $20\zeta(5)$ by glue-and-cut. Since $P_4=\epsilon^{-3}$, the largest combined pole of any rational primitive factor is five.

Consequently the nonrational terms through the constant coefficient are rational multiples of
$$
\epsilon^j\left(\zeta(3)+\frac32\epsilon\zeta(4)\right),\qquad -2\le j\le0,
\qquad \text{and}\quad \zeta(5),
$$
truncated at order zero. At order $-2$ regularity and Apéry kill the coefficient with $j=-2$. Its $\zeta(4)$ contribution at $-1$ disappears. At $-1$ the same argument kills $j=-1$ and hence $\zeta(4)$ at zero. This proves the conditional inclusion.

[Coefficient check](depth.py) · [Log](depth.log). This check assumes the cited depth and glue-and-cut inputs and does not run FORM or FORCER.

## Replay

All four programs below use the Python standard library and independent local controls. The [signed ultraviolet calculation](current.md) uses these same three-point formulas and python-flint. Run from the repository root with assertions enabled.

```sh
d=subject/verification/v12periods
for f in radial odd_cores integer_cores depth
do
    python3 -B "$d/$f.py" | cmp - "$d/$f.log"
done
```
