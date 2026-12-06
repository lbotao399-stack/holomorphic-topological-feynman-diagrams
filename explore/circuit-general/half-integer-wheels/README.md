# Wheel periods at half-integer pole order

Let $W_n$ be the wheel with $n$ spokes. Give its spokes positive integer Schwinger powers $p_i$ and its cyclic rim edges $i\to i+1$ positive integer powers $r_i$. For a half-integer $q\in\frac12+\mathbb Z$, projective homogeneity requires $\sum_{\mathrm{edges}}\alpha_e=nq$, where $\alpha=(p,r)$. Thus $n$ is even and $q\ge5/2$. In the repository's projective measure $\Omega$ and cotree polynomial $U$, every absolutely convergent scalar integral satisfies

$$
I_q(W_n;\alpha)=\int\frac{\prod_e t_e^{\alpha_e-1}}{U(t)^q}\,\Omega
\ \in\ \pi^{n/2}\operatorname{span}_{\mathbb Q}\{1,\pi^2,\ldots,\pi^{n-2}\}.
$$

At **each** half-integer $q\ge n-1/2$ these scalar integrals span the entire displayed space. At four loops the two channels are $\pi^2,\pi^4$. The finite evaluation applies at every allowed $q$, including below the sufficient threshold for equality of spans. [Schwinger measure](../core-period-stabilization/DERIVATION.md#1-statement-and-normalization) · [Evaluator](../cores/half_wheel.py)

## Convergence and the integration strip

Set $\lambda=q-1$, $d_i=r_i-1$ and choose the cyclic integers $c_i$ by $c_n=0$ and

$$
c_i-c_{i-1}=2p_i+r_{i-1}+r_i-2q .
$$

Homogeneity makes the sum of these increments zero. Edge $i$ supplies the doubled nodes $c_i-d_i,c_i-d_i+2,\ldots,c_i+d_i$. Subtract the common minimum and divide by two. Write $N_j$ for the multiplicity of the resulting node $j$ and $W$ for the greatest node. Consecutive blocks have opposite parity before division, since the difference of their right endpoints is $2p_i+2r_i-2q$. In particular $N_j\le n/2$.

For a proper nonempty edge set $S$ of cycle rank $h(S)$, absolute convergence requires and suffices that $\sum_{e\in S\,\mathrm{edges}}\alpha_e>q h(S)$. On a wheel this reduces to

$$
0<\alpha_e<q,\qquad R=\sum_{\mathrm{rim\ edges}\ i}r_i>q,\qquad W<\lambda .
$$

The complement of one edge gives the upper bound on $\alpha_e$. With that bound, completing a connected subgraph by an edge between its existing vertices decreases its convergence margin by $q-\alpha_e>0$. For a spanning proper subgraph one can complete up to the complement of one edge. Away from the hub the only induced cycle is the full rim. A proper rim-vertex set incident to the hub splits into intervals meeting only at the hub, so their margins add. For the interval $i+1,\ldots,j$, including all its spokes and internal rim edges, twice the margin equals

$$
2q+c_j-c_i-r_i-r_j
=2\lambda-\big[(c_i+d_i)-(c_j-d_j)\big].
$$

All ordered pairs $i\ne j$ occur. A single node block has width $d_i<\lambda$. Disconnected components add their margins. This proves the criterion, including strictness at every endpoint. [Edge-sector criterion](../core-period-stabilization/DERIVATION.md#2-every-sector-has-one-fixed-positive-denominator)

## Angular integral and its two summation lattices

The normalized position measure is $d^{2q}x/\pi^q$ at each rim vertex. Schwinger inversion gives position powers $q-p_i$ and $\beta_i=q-r_i$, with the product of their gamma factors outside the position integral. Remove the common squared-radius scale. For spherical harmonic degree $m\ge0$ put $s=m+\lambda$. The dimension of this harmonic space is

$$
M_q(s)=\binom{m+2\lambda+1}{2\lambda+1}-
\binom{m+2\lambda-1}{2\lambda+1}
=\frac{2s}{(2\lambda)!}
\prod_{j=1/2,\,3/2,\,\ldots,\,\lambda-1}(s^2-j^2).
$$

On each rim edge the Gegenbauer projection terminates since $\lambda-\beta_i=d_i\in\mathbb Z_{\ge0}$. Its terms in the log-radius difference $v$ have exponent $-(s+2k-d_i)|v|$ for $0\le k\le d_i$. With $w=z-c_i$ the shifted Laplace variable, summing their transforms gives

$$
\frac{\Gamma(q)}{\Gamma(\beta_i)}
\sum_{\substack{0\le k\le d_i\\\mathrm{angular\ terms}}}
\frac{(-1)^k\binom{d_i}{k}}{\prod_{j=0}^{d_i}(s+k-d_i+j)}
\frac{2(s+2k-d_i)}{(s+2k-d_i)^2-w^2}
=\frac{\Gamma(q)}{\Gamma(\beta_i)}
\frac{2\,4^{d_i}d_i!}{\prod_{k=0}^{d_i}((s+2k-d_i)^2-w^2)} .
$$

The two sides have equal residues at each pole and decay at infinity. The unsplit angular kernels have nonnegative harmonic eigenvalues. Indeed their positive Laplace representation is a mixture of exponentials of a positive multiple of the angular dot product, whose tensor-power expansion is positive definite. Thus the cyclic trace may be integrated degree by degree. The projective log-radius measure supplies $2^{n-1}/\Gamma(q)^n$. [Angular projection and convolution](../../nonSP/verify/full_ward/README.md#arbitrary-integer-powers-on-an-n-spoke-wheel)

The left poles in $z$ are the doubled nodes before translation, minus $s$. The right poles are the same nodes plus $s$. Translate the leftmost left pole to zero and divide the contour coordinate by two. The contour now runs between $W$ and $s$ for every $s\ge\lambda$. Its Jacobian and the linear denominators cancel the powers of two since $2^{n-1}\,2^{n+2\sum_{\mathrm{rim}\ i}d_i}\,2/2^{2R}=1$. The remaining factor is $\prod_i\Gamma(q-p_i)\Gamma(r_i)$, a rational multiple of $\pi^{n/2}$.

Write the partial fraction expansion at the occupied nodes as

$$
P(w)=\prod_j(w-j)^{-N_j}
=\sum_{\substack{j,\ 1\le k\le N_j\\\mathrm{node\ poles}}}
\frac{A_{j,k}}{(w-j)^k}.
$$

The contour integrand after rescaling is $(-1)^R P(w)P(w-s)$. Taking the left residues gives the following rational function. The gamma factor and multiplicity multiply it.

$$
\sum_{\substack{j,l,\ 1\le k\le N_j,\ 1\le t\le N_l\\\mathrm{node\ poles}}}
\frac{(-1)^{R+t}\binom{k+t-2}{k-1} A_{j,k}A_{l,t}}
     {(s+l-j)^{k+t-1}} .
$$

Exchanging $(j,k)$ and $(l,t)$ makes this function odd in $s$. Multiplication by $M_q(s)$ makes it even. Its partial fractions have order at most $2\max_j N_j-1\le n-1$. On the vertical line $\Re w=(s+W)/2$, rescaling the imaginary part by $s$ bounds the contour integral by a constant times $s^{1-2R}$ for $s\ge2W+1$. Since $\deg M_q=2q-2$ and $R>q$, the product is bounded there by a constant times $s^{-2}$. Its polynomial part vanishes.

For a pole at $h=j-l$ and order $u$, start the reciprocal-power series at $\lambda-h>0$. Put $\delta=1$ on the integer lattice and $\delta=1/2$ on the half-integer lattice. The terms preceding $\lambda-h$ contribute the finite rational correction $-\sum_{\delta\le v<\lambda-h,\ v\in\delta+\mathbb Z} v^{-u}$. Opposite poles belong to the same summation lattice since $2h\in\mathbb Z$. Evenness gives opposite coefficients for odd $u$ on that lattice, including $u=1$. This cancels the two harmonic divergences separately. For even $u\ge2$, the infinite parts are $\zeta(u)$ and $(2^u-1)\zeta(u)$, respectively. Euler's even-zeta formula and $u\le n-2$ give the claimed upper bound.

## Sharpness at a single pole order

Write $n=2m$. Set every $r_i=1$. At $q=k+1/2$, an integer spoke power $p_i$ gives a step $2p_i+1-2k$ in the doubled nodes. First take $k=n-1$, $n-1$ steps $+1$ and a final step $1-n$. The occupied nodes $0,1/2,\ldots,(n-1)/2$ are all simple. The convergence criterion holds, and all series of odd order cancel. The integral is positive and lies in $\pi^m\mathbb Q$.

For $2\le u\le m$ set $L=m-u+1$. Take $u-1$ step pairs $(+1,-1)$ followed by $2L-1$ steps $+1$ and one step $1-2L$. For each $k=L+1,\ldots,2L$, the corresponding spoke powers are $k,k-1$ in the pairs and $k,\ldots,k,k-L$ in the final block. They are positive. Here $R=n>q$, $W=L-1/2<\lambda$ and

$$
N_0=N_{1/2}=u,\qquad N_j=1\quad(j=1,3/2,\ldots,L-1/2).
$$

After removing the rational part of the gamma factor, these wheels have the same radial function. Their multiplicities $M_{k+1/2}(s)$ are $M_{L+3/2}(s)$ times polynomials in $s^2$ of successive degrees $0,\ldots,L-1$, each with nonzero leading coefficient. A rational linear combination therefore has multiplicity

$$
M_*(s)=M_{L+3/2}(s)\prod_{j=1}^{L-1}(s^2-j^2).
$$

The different lower endpoints change only the rational channel when the series are started at the largest endpoint. The polynomial $M_*$ has a simple zero at **every** pole $h$ of the radial function. Thus the highest surviving even order $v=2u-2$ receives contributions only from pairs of order-$u$ poles at $0,1/2$. Put $A=A_{0,u}$ and $B=A_{1/2,u}$, both nonzero. The coefficient of $\zeta(v)$ after removing $\pi^m$ is exactly

$$
(-1)^{n+u}\binom{2u-2}{u-1}
\left[(2^v-1)M_*'(0)(A^2+B^2)+2M_*'(1/2)AB\right].
$$

At $h=0$ the summation lattice is half-integral, and at $h=\pm1/2$ it is integral. Factoring the other positive roots $a=1,3/2,\ldots,L-1/2$ gives

$$
\left|\frac{M_*'(1/2)}{M_*'(0)}\right|
=2\prod_{a=1,\,3/2,\,\ldots,\,L-1/2}\left(1-\frac{1}{4a^2}\right)\le2.
$$

Since $2|AB|\le A^2+B^2$ and $2^v-1\ge3$, the coefficient is nonzero. Increasing $u$ from two to $m$ adds each successive even weight to the rational direction. All the witnesses have $q\le n-1/2$. Multiplication by $U/U$ lifts each period to a sum of periods at $q+1$ with integer powers. Each added cotree monomial divided by $U$ is between zero and one, so every lifted term converges. This proves equality of the stated scalar spans at each half-integer $q\ge n-1/2$.

## A four-loop kernel with two original currents

For an admissible wheel subdivision with one topological direction, integrate each bivalent chain at fixed total time. A monomial of exponents $h_e$ on the chain gives the integer power $\sum_{\mathrm{chain}\ e}(h_e+1)$ and factor $\prod_{\mathrm{chain}\ e}h_e!/(\sum_{\mathrm{chain}\ e}(h_e+1)-1)!$. The full numerator retains its original sources and any finite word of holomorphic currents. Absolute convergence of the original density passes to the integrated density by Fubini. For any proper edge set, scale its times together in a gauge fixing an edge outside the set. The lowest-degree terms of the collected numerator form a nonzero polynomial on an open positive set of ratios. Absolute convergence forces that degree to satisfy the strict subset inequality. It follows that every surviving scalar monomial is integrable individually. The resulting current integral belongs to the same wheel span. [Original-source convergence](../bulk-fourier/README.md#absolute-convergence-at-every-corner)

Subdivide spoke $01$ at vertex $5$ on $W_4$. Take $(H,T)=(1,1)$, sources $(0,0,0,0,1,-1)$ in vertex order, and oriented edges $05,51,02,03,04,12,23,34,41$. For the reduced density $D$ and original edge currents $y$ the evaluation gives

$$
\int D\,y_{51}y_{12}
=-\frac{463}{166320}\pi^2+\frac{11}{53760}\pi^4 .
$$

The Pfaffian route integrates 4,840 collected monomials at $q=13/2$ using 1,572 nonzero node histograms. A second calculation constructs the Gaussian-polarized numerator, integrates the spoke fraction and cuts a spoke in momentum space on every one of the 3,473 contributing dihedral orbits. All coefficients agree individually.

The replay also compares the convergence test with every proper edge subset on 1,032 labelled inputs and evaluates all 68 convergent symmetry orbits there by independent cuts. It checks 24 integration-by-parts equations, three dimension shifts and the triangular spanning construction for $4,6,\ldots,16$ spokes. A six-spoke example at $q=5/2$, $p=(1,2,1,2,1,2)$ and $r=(1,1,1,1,1,1)$ gives

$$
I_{5/2}(W_6;\alpha)=64\pi^3-\frac{64}{3}\pi^5+\frac{68}{45}\pi^7 .
$$

Run from the repository root with the project's Python dependencies, including python-flint. The public bulk evaluator selects this reduction for a half-integer wheel after its original series fibres have been integrated. [Exact replay](checks.py) · [Independent momentum reducer](../cores/prop.py)

```bash
PYTHONPATH=code python3 explore/circuit-general/half-integer-wheels/checks.py
```
