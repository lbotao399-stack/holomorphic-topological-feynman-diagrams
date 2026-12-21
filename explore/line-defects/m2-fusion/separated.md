# Fusion of separated M2 lines by heat integration

Place any finite number of lines at $z=0$ and distinct $w_i$ on the $w$ axis. Use the [physical letters $T(f)$](ordered.md) in the tensor product of their regular algebras. Let $\Delta T(f)$ be the one-input heat operation below, with later times on the left on each line. The input $f$ is a holomorphic matrix polynomial, constant in time in the ghost calculation. Equivalently use the coefficient of the integrated time component. Take Gaussian moments at positive edge times before removing the windows.

**After summing the graphs and applying the line relations, every coefficient in the ordered basis is rational in the positions with poles only on the pair diagonals. The Laurent expansions give the iterated GRZ coproduct at every rank and every jet.** The equality is coefficientwise in the output modes. It includes the parts regular in the separations. No convergence of the sum over all jet orders on a nonpolynomial input, or claim about arbitrary supported observables, is involved.

## One input at fixed separation

Use the [folded form](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/interval_all.md#the-common-form) with $r=1$ exterior label. Sum over assignments of the $L$ probes to the given lines and over total orders, using order-preserving automorphisms. The total order subdivides the domain with the order on each line prescribed. Set the last probe time to zero. The $j=L-1$ positive differences of consecutive times follow the $E$ edge times in the orientation. With $N$ bulk sites and $h=E-N$,
$$
 N=2h-j,\qquad E=3h-j .
$$
Integrate over the whole positive orthant **without** quotient by scaling. Use the signed factor
$$
 (-\epsilon_1)^h P\chi\,(-1)^{\binom h2+hj+j}
 \frac{1}{|\operatorname{Aut}\Gamma|}.                               \tag{1}
$$
The graph at $h=0$ is just the input at a single probe. It gives the translated letter on each line.

Here are the changes to the form for nonzero separations. Use the same grounded incidence $D$, cycle rows $C$, Gram matrix $M=C\operatorname{diag}(t)C^{\mathsf T}$ and time differences $\beta$. For $\beta_w$ take $C$ applied to the edge differences of the prescribed $w_i$, tail positive and bulk positions temporarily zero. Use $\beta_{\bar w}$ for the same operation on their conjugates. Use holomorphic currents $y^z,y^w$ solving conservation with the input momenta and
$$
 C\operatorname{diag}(t)y^z=0,\qquad
 C\operatorname{diag}(t)y^w=\beta_{\bar w}/4 .                        \tag{2}
$$
Evaluate all vertices and line letters on these currents. Multiply the common form by
$$
 \exp\left(\sum_{\substack{s\\\text{probes}}}w_{i(s)} k_s^w\right),    \tag{3}
$$
where $i(s)$ is the line of probe $s$ and $k_s^w$ its incoming $w$ momentum, including a possible exterior label there. These same changes will be used for $r=2$.

In fact $y^w$ is the usual grounded source current plus $C^{\mathsf T}M^{-1}\beta_{\bar w}/4$. The second term contributes $-\beta_w^{\mathsf T}M^{-1}\beta_{\bar w}/4$ to the exponent. For the first term the exponent is the input momentum evaluated on the harmonic interpolation of the prescribed positions. Both statements follow by [grounded Gaussian integration](../README.md), or by moving the incidence off the vertex potentials in the pairing with the edge differences. The barred mean difference divided by $4t_e$ on edge $e$ is precisely $y_e^w$. Holomorphic derivatives of the kernels insert the same currents since the barred differences do not change. Thus holomorphic derivatives at the probes generate the divided jets with (3) factored out. The absolute positions are held fixed when taking these derivatives.

The projective calculation of the [closed form](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/interval_all.md#the-common-form) still gives closedness in the times and gaps. Indeed the right side of (2) is constant. Differentiating (2) on the two holomorphic blocks again gives the full exterior volume of the independent chord currents. This kills every differential of (3) and of the matrix, momentum and letter factors. The real factor is unchanged. The [orientation calculation](separated_faces.md#one-input-sign) gives (1).

A bulk component without the input has zero $z$ current and positive folded cycle count, hence vanishes. In a contributing graph all probes meet one component, or there is only the free letter. The two holomorphic blocks carry $p_z^h$ for input momentum $p$. Subtracting $p_w/p_z$ times the first block from the second leaves only the shift in (2) there. The same subtraction works in every area, by polynomiality also at $p_z=0$. For input $z^m w^n X$, vertex degrees $d_v$ and output powers $m_s,n_s$, the [transverse selection](kernels.md#transverse-selection) and simultaneous positive rescaling of all $w_i$ give
$$
 \begin{aligned}
 m&=h+\sum_{\substack{v\\\text{bulk sites}}}d_v+
                    \sum_{\substack{s\\\text{probes}}}m_s,\\
 \deg_{w_i\mapsto\lambda w_i}
 &= n-h-\sum_{\substack{v\\\text{bulk sites}}}d_v-
                    \sum_{\substack{s\\\text{probes}}}n_s .
 \end{aligned}                                                       \tag{4}
$$
For the second count change $t$ to $\lambda^2 t$ and gaps to $\lambda$ times themselves. The shift current has degree $-1$. For fixed input the first equation bounds $h$, all vertex degrees and the transverse jets. At fixed scaling degree the second bounds all longitudinal jets as well. Their difference gives
$$
 \sum_{\substack{s\\\text{probes}}}(n_s-m_s)
 = n-m-\deg_{w_i\mapsto\lambda w_i}.
$$
This is the weight for $w\mapsto c w,\ z\mapsto c^{-1}z$. The line relations preserve that weight, since each area pairs one derivative of each kind. Thus a fixed ordered output word receives only one scaling degree even after reordering. The degrees are bounded above for each input, so products have finite coefficients at fixed scaling degree before identifying the rational dependence. The [resolved chambers](separated_faces.md#finite-and-infinite-faces) prove absolute integrability after the stated Gaussian moments.

## The two-input equation

Take $r=2$ with the same positions. In (4) now use the total transverse and total longitudinal powers of the two inputs for $m,n$. Indeed $y^z$ is still linear in the two transverse momenta, and each area still uses one transverse power. In the second count both longitudinal momenta scale with degree $-1$, exactly as the shift. Thus we can fix an ordered output word and sum a finite number of terms. Integrate the closed form of degree $3h$ on the unprojectivized orthant of dimension $3h+1$ by Stokes. Use the two-input sign $(-\epsilon_1)^h P\chi(-1)^{\binom h2+hj}$ with the symmetry divisor. The [face calculation](separated_faces.md) gives the following.

* At zero scale the interior terms insert the bulk curvature. The line terms insert the [two-ghost relation](ordered.md) on one of the original lines. A tie between different lines gives the commutator of commuting letters. All these sums vanish.
* At infinite scale the long part is the ordinary two-ghost operation at a common spatial root. At each of its sites one has precisely the finite one-input sum (1)–(3). This includes a free letter if the site has no finite edges or gaps. Distinct sites give an ordered product.

Consequently the heat images satisfy (1) of [the endpoint calculation](ordered.md) with **each line letter** replaced by its heat image. This statement precedes any assertion that the map respects multiplication.

## Raising the transverse degree

On the first input $z^2 1$ all positive-cycle corrections in that equation vanish collectively. Indeed the scalar flag requires an area. Thus $h\ge2$ costs at least three powers of the first momentum. For $h=1$ only $J_1$ at that flag and $J_0$ at the other can occur. Use the [ordered triangle](ordered.md#common-form-and-signs) with second colour $Y$ and momentum $q$. Both powers of the first momentum are already used, so the two incoming probe momenta there are $u q,(1-u)q$. The $v$ integral leaves the weight $u(1-u)$. Both orders have equal weight, whereas the colour
$$
 e\operatorname{tr}(H[Y,H'])
$$
is antisymmetric in the two probe matrices by cyclicity. The involution $u\mapsto1-u,\ H\leftrightarrow H'$ exchanges the two words and cancels the sum even for general noncommuting heat images. The bulk tree on the scalar flag has only $J_1$, since $J_0,J_2$ both vanish there. Thus for $m,n\ge0$,
$$
 \boxed{\displaystyle
 [\Delta T(z^2 1),\Delta T(z^m w^{n+1} X)]
 =2e(n+1)\Delta T(z^{m+1} w^n X).}                                 \tag{5}
$$

For the starting modes (4) gives just translation on $w^n X$. In $\Delta T(z^2 1)$ a nonfree component must have $h=1$ and exactly one derivative vertex. It has two probes on distinct lines. Indeed a single probe or all probes on the same line would give zero shift in (2). The result is
$$
 \begin{aligned}
 \Delta T(w^n X)
 &=\sum_{\substack{i\\\text{lines}}}T^{(i)}((w+w_i)^n X),\\
 \Delta T(z^2 1)
 &=\sum_{\substack{i\\\text{lines}}}T^{(i)}(z^2 1)\\
 &\quad-2e\epsilon_1
 \sum_{\substack{i<j\\\text{line pairs}}}
 \sum_{\substack{m,n\ge0\\\text{longitudinal jets}}}
 \frac{(-1)^n\binom{m+n}{m}(m+n+1)}
      {(w_j-w_i)^{m+n+2}}
 \sum_{\substack{H\\\text{matrix units}}}
 T^{(i)}(w^m H)T^{(j)}(w^n H^\vee).
 \end{aligned}                                                       \tag{6}
$$
Here $H^\vee$ is the trace-dual matrix unit. The superscript in parentheses labels the tensor factor. For example take the first probe later, use the two outward edges and put $C=(-1,1)$. Then $P=-1,\chi=1$. With $T=t_1+t_2$ and separation $\tilde w=w_j-w_i$ the holomorphic determinant is $p_z\overline{\tilde w}/(4T)$ and the cubic area its negative. The real difference gives $1/2$ in each chamber. With longitudinal displacements $u,v$, the two chambers together and the $z^2$ extraction give
$$
 -2e\epsilon_1\int_0^\infty
 \frac{\overline{\tilde w}^{\,2}}{16T^3}
 e^{-\overline{\tilde w}(\tilde w+v-u)/(4T)}\,dT
 =-\frac{2e\epsilon_1}{(\tilde w+v-u)^2}.
$$
This uses $J_1(1,H,H')=e\operatorname{tr}(HH')$ and agrees with the [position integral](kernels.md#normalization-and-a-single-vertex).

Equations (5) and (6) determine every image after inverting $e$. They give rational dependence on the $w_i$ since only products, commutators and scalar divisions occur at each fixed degree. Translate the input by $w_1$ and use positions $w_i-w_1$. This preserves the pure translation formula and does not change the quadratic input. For two lines these are the [GRZ initial data](coproduct.md#the-two-inputs-for-the-commutator) and their [raising formula](regular.md#meromorphic-coproduct). For a split into two clusters the internal pairs in (6) come from the individual quadratic modes. For cross pairs, translate the two pure $w$ labels in the mixed kernel by their positions inside the clusters. The binomial theorem gives the Taylor expansion of the same inverse square at each pair difference. Thus the iterated coproduct has (6) in every nested expansion region. Applying the commutator (5) gives equality on every letter and hence the fusion homomorphism, using [GRZ Proposition 5.0.2 and Theorem 9](https://arxiv.org/pdf/2309.16929v3#page=71) for the homomorphism and its compatible expansion regions. In particular the extra scalar term in (5.4) there combines with the scalar part of the trace tensor by $\epsilon_1\epsilon_2+\epsilon_2^2/K=e^2/K$.

Finally, the original heat operations have polynomial parameter coefficients by finite summation at fixed degrees. The [free ordered basis](regular.md#ordered-basis) on every tensor factor makes localization injective. Thus the identity descends to the original surface and to the two commutative branches. The specialization of (5) alone at $e=0$ would lose its determining power.

## Direct integral checks

For the two-vertex graph in [the position calculation](kernels.md#two-ordered-vertices), orient the edges from the child to its two probes, from the child to the output, then from the output to the last probe. Take those probes in the indicated time order, with positions $0,1,0$. The first bulk triple starts with the connecting edge, followed by its two leaves. The second starts with the input, followed by the connecting edge and the remaining leaf. Then $P=\chi=1$ for
$$
 C=\begin{pmatrix}-1&1&0&0\\-1&0&1&1\end{pmatrix}.
$$
With input momentum $(1,0)$ and $U=\det M$, (2) gives
$$
 \det\begin{pmatrix} C\operatorname{diag}(y^z)\\C\operatorname{diag}(y^w)\end{pmatrix}
 =\frac{t_1t_4}{16U^2}.
$$
The real form contributes the Gaussian probability of each order. Its orientation changes with $P$, so summing the chambers for the symmetric word gives unit mass. Reflection exchanges the orders on the repeated line. Including the $2!$ for $z^2$, the signed density after removing $\epsilon_1^2$ and the colour is
$$
 -\frac{t_1t_4}{8U^4}\,d^4t.
$$
For the four precisions $\alpha,\beta,\gamma,\delta=1/(4t_i)$ in edge order, the positive change of measure gives the density $-2\alpha\beta^2\gamma^2\delta/D^4$ of the position calculation. The exponential and all three longitudinal jet factors follow from (3).

The independent [three-position calculation](three_lines.md) integrates the full second transverse mode with polynomial profile at three distinct positions. It uses a simplex divergence and the Jacobi relation between the three colour factors.

The [component replay](separated.py) contracts the Wick masks and separately projects the folded currents at rational data. The [comparison](separated.log) tests both external components in 1,052 orders, including 30 where omitting the covariance fails. It also tests the derivative of a moving spatial frame and the permutations at both faces, including simultaneous finite runs. The [second replay](separated_limits.py) restricts the matrices of an actual short triangle and of two finite trees at infinity. It checks the single vertex on 4,508 choices of vertex and profile powers and the repeated-line tree on 343 jet triples. [Values](separated_limits.log).

~~~sh
set -eo pipefail
python3 -IB separated.py | cmp - separated.log
python3 -IB separated_limits.py | cmp - separated_limits.log
~~~
