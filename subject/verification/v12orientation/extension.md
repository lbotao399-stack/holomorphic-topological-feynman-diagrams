# Smooth pushforward at the time faces

[Wang–Williams v3](README.md), row 16. The statements in `holtop.tex` 1201–1209, 1237–1257, 1267–1276 and 1326–1356 hold on the compactification at finite $L>0$. Use the connected graph without self-loops in these propositions. The test forms are smooth and compactly supported. For an edgeless singleton the pushforward is immediate and the displayed maximum over edges is undefined.

## The real Gaussian

For $m=|\Gamma_1|>0$ write $\rho$ for the head-minus-tail matrix with root column removed. With $\tau_e=\tilde t_e>0$ and $\tau$ the diagonal matrix of these numbers, lines 1152–1169, 2280–2285 and 2306–2323 give

$$
M_\Gamma(\tau)=\rho^{\mathsf T}\tau^{-1}\rho,\qquad
d_\Gamma(\tau)^{-1}=\tau^{-1}\rho M_\Gamma(\tau)^{-1},\qquad
\rho^{\mathsf T}d_\Gamma(\tau)^{-1}=I .
$$

Connectivity gives full column rank. With the paper's $q=M_\Gamma(\tau)^{-1}\tilde q$ and $t_e=\tau_e^2$, for each real coordinate

$$
\begin{aligned}
v&=\tfrac12 d_\Gamma(\tau)^{-1}\tilde q,\\
(d_\Gamma(\tau)^{-1})^{\mathsf T}d_\Gamma(\tau)^{-1}
&=M_\Gamma(\tau)^{-1}M_\Gamma(\tau^2)M_\Gamma(\tau)^{-1},\\
-|v|^2&=-\tfrac14\tilde q^{\mathsf T}M_\Gamma(\tau)^{-1}M_\Gamma(\tau^2)M_\Gamma(\tau)^{-1}\tilde q .
\end{aligned}
$$

The coordinate exponents add, giving (57) with both vertex labels contracted. For any real edge column $w$,

$$
\begin{aligned}
\left|\rho^{\mathsf T}w\right|^2
&\le\max_{e,f}|(\rho\rho^{\mathsf T})_{ef}|
\left(\sum_{\substack{e\in\Gamma_1\\\mathrm{edges}}}|w_e|\right)^2
\le C_\Gamma |w|^2,\qquad
C_\Gamma=m\max_{e,f}|(\rho\rho^{\mathsf T})_{ef}|,\\
|\tilde q|^2&\le C_\Gamma\left|d_\Gamma(\tau)^{-1}\tilde q\right|^2 .
\end{aligned}
$$

This proves Lemma 3.16. Line 1218 replaces $M_\Gamma(\tau^2)$ by $\rho^{\mathsf T}\tau^2\rho$. The required power is $\tau^{-2}$. For one edge and $\tau=2$ the true sandwich is $2(1/4)2=1$, while the substitution gives $2(4)2=16$.

## Corner coordinates

Use a sector $0<\tau_1\le\cdots\le\tau_m\le\sqrt L$ after ordering edges by scale. Coordinates are $\tau_m$ and $\tau_j/\tau_{j+1}$. They are smooth on the corresponding part of the iterated blowup in lines 2381–2501. In each subset of times one divides by its largest coordinate. Euclidean normalization then divides by a smooth strictly positive square root. Conversely the pairwise ratios come from the normalized pair coordinates with nonzero larger entry. Squaring all times squares every ratio.

Take the tree obtained by adding edges in this order whenever they join different components. Let $R$ be its square grounded incidence, $\tau_T$ its diagonal matrix of times, $P=\rho R^{-1}$. The row of $P$ is the signed tree path of that edge. If $P_{ej}\ne0$, tree edge $j$ has time at most $\tau_e$. Thus $\tau^{-1}P\tau_T$ has smooth entries, each zero or a signed product of successive ratios. Set $A=P^{\mathsf T}\tau^{-1}P\tau_T$. By expansion in maximal minors,

$$
\begin{aligned}
\det A&=\sum_{\substack{S\subseteq\Gamma_1,\,|S|=|\Gamma_0|-1\\\mathrm{row\ minors}}}
(\det P_S)^2\frac{\prod_{j\in T}\tau_j}{\prod_{e\in S}\tau_e}\ \ge 1,\\
M_\Gamma(\tau)^{-1}&=R^{-1}\tau_T A^{-1}R^{-\mathsf T},\\
d_\Gamma(\tau)^{-1}&=(\tau^{-1}P\tau_T) A^{-1}R^{-\mathsf T}.
\end{aligned}
$$

The tree minor gives one. The same lower bound holds at the sector faces by continuity. All derivatives in these chart coordinates are bounded at finite cutoff. Lines 1278–1283 need this qualification. For two parallel edges the first entry of $d_\Gamma(\tau)^{-1}$ is $\tau_2/(\tau_1+\tau_2)$ with positive grounded incidence. Its ordinary $\partial_{\tau_1}$ at $(x,x)$ is $-1/(4x)$.

After the real change of variables $q=M_\Gamma(\tau)^{-1}\tilde q$, the pullbacks of $dq$ and $dv$ include the time differentials of the matrices. The Jacobian already occurs in this exterior pullback. For each fixed differentiation order $j$ in the root and chart variables, every resulting coefficient is bounded by

$$
C_j(1+|\tilde q|)^{N_j}e^{-|\tilde q|^2/(4C_\Gamma)}\|\Phi\|_{C^{j}}
$$

for some integer $N_j$ and finite $C_j$ on the chart. Dominated differentiation proves the purely real assertion and continuity in Prop. 3.17.

## Complex variables

For the mixed assertion use $t=\tau^2$ and $h=|\Gamma_0|-1$. In each complex direction let $w$ collect the $h$ relative coordinates and $\xi=M_\Gamma(t)\bar w/2$. The paper's complex edge variable is $u=d_\Gamma(t)^{-1}\xi$. On positive times the following identities are identities of forms,

$$
\begin{aligned}
du&=d_\Gamma(t)^{-1}d\xi+d\!\left(d_\Gamma(t)^{-1}\right)\xi,\\
d\bar w&=2M_\Gamma(t)^{-1}d\xi+2d\!\left(M_\Gamma(t)^{-1}\right)\xi,\\
e^{-w^{\mathsf T}\xi}\xi_j&=-\partial_{w_j}e^{-w^{\mathsf T}\xi}.
\end{aligned}
$$

Expand the exterior products in $d\xi,dw$, real forms and time forms. To supply the $dh$ relative conjugate differentials one must take exactly $dh$ distinct $d\xi$ factors. At that degree their time parts drop out and the conjugate Jacobian is $\det(M_\Gamma(t)/2)^d$. This is an exterior expansion on the original real contour. In particular no complex change of integration domain occurs.

Every remaining polynomial in $\xi$ transfers by integration by parts to holomorphic derivatives of the compact test. The scalar Gaussian mass is $\pi^{dh}\det(M_\Gamma(t)/2)^{-d}$. What remains, besides smooth matrix coefficients and the real Gaussian above, is the normalized Gaussian average of test derivatives. With Fourier phase $e^{\mathrm i\eta\cdot w_{\mathbb R}}$, let $\eta$ run over the $2dh$ real Fourier variables and let $G$ be the block diagonal matrix with $2d$ copies of $M_\Gamma(t)^{-1}$. The multiplier is

$$
e^{-\eta^{\mathsf T}G\eta/2}.
$$

$G$ extends smoothly and is positive semidefinite at every face. Each chart derivative of the multiplier is bounded by a polynomial in $|\eta|$. On a fixed compact test support, repeated integration by parts bounds the Fourier transform and all required external derivatives by $C_N(1+|\eta|)^{-N}$ times a finite test seminorm for every $N$. Together with the real Gaussian bound this permits all differentiations up to the boundary. The estimates on every fixed compact support give continuity in the test-form topology. Integrating the root preserves these estimates because its support lies in the fixed compact projection. These are both assertions of Prop. 3.18.

At the common zero scale the matrix $M_\Gamma(t)^{-1}$ and its tangential derivatives vanish by the tree formula. The Gaussian average there evaluates the derivative at $w=0$. This also justifies the purely holomorphic [collision calculations](composition.md). [Replay](extension.py) · [log](extension.log).
