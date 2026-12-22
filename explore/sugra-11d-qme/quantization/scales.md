# Heat scales on the flat minimal twist

**Conditional comparison.** Given a full-field local solution through any filtration degree, the construction below gives compatible BV effective actions through that degree on arbitrary compact smooth tests, including at zero field strength. It gives coherent comparison along simplexes of constant positive Hermitian gauge metrics and real diffusivities. The assumption is vanishing of the local master equation as a functional, i.e. modulo total derivatives, after inserting the local counterterms. Vanishing of one class before counterterms does not suffice.

This uses the sign in [the heat comparison](../curvature-coupling/even-weights/tadpole/finite.md), the [physical normalization](../../../subject/foundations/bv/heat/) and the [cycle-frame argument](../../../subject/foundations/bv/marked/cutoffs.md). The point here is to treat external component differentials, the complete free differential, metric parameters and every lower-cutoff face in the same calculation.

## Coefficients

Work formally on $\mathbb R\times\mathbb C^5$ with the flat volume fixed. Write $g$ for the cubic coupling, $\lambda$ for the curvature coefficient and $\hbar$ for the loop parameter. Use
$$
 \mathbb C[g][[\lambda,\hbar]]/
 \left(\lambda^3-\frac{g\hbar^2}{14\,155\,776\pi^{10}}\right),
 \qquad \deg\lambda=2,\quad\deg\hbar=3.
$$
Equivalently every coefficient has a unique expression with powers of $\lambda$ at most two. At degree $n$ a connected graph of loop number $\ell$ has $3\ell\le n$. Assume full-wedge local interactions with finite holomorphic jet order at each degree and field arity. The interaction $A$ initially includes $D=\int\beta\,\mathrm{div}\,\mu$ and uses $d'=d_{\mathbb R}+\bar\partial$ as the free differential. The scalar-free corrections may be power series in the density field. No inverse momentum and no division by $g$ are used.

For $v$ vertices, $E=v+\ell-1$ edges, $a$ exterior fields and $j=0,1$ heat marks, the component degree is bounded by $5E+j+6a$. Integration requires $6v$. Hence
$$
 v\le 6a+5\ell-5+j,\qquad
 \text{total valence}=2E+a .
$$
The bound holds in each gauge-parameter form degree. Thus the connected expansion is finite at fixed $a,n$, including chains of quadratic vertices. With no exterior fields the six common center differentials are missing. A self-edge vanishes by pullback to the diagonal, also after holomorphic derivatives. Below the exponential notation always means connected Wick expansion after taking its logarithm.

## A closed family of heat forms

Use the real coordinate $x$ and the column $z$ of complex coordinates. At a fixed spacetime point let $b>0$ be the constant real diffusivity and $A_{\rm h}$ a constant positive Hermitian matrix on the complex block. They may vary smoothly on a compact parameter simplex. Put $\chi=x/\sqrt{tb}$ and $\eta=(tA_{\rm h})^{-1}\bar z$ on an edge difference of heat time $t$. With $d$ denoting $d'$ plus differentiation in time and parameters, the edge form is
$$
 \frac{1}{v_5(4\pi)^{11/2}}\,
 e^{-(\chi^2+z^{\mathsf T}\eta)/4}\,d\chi\wedge d^5\eta,
 \qquad v_5=32\mathrm i .
$$
It is closed since $dz=0$ for this differential. Its parameter-degree-zero part is $K_t-dt\wedge P_t$ with $K_t$ the heat kernel and $P_t$ the gauge-fixed propagator integrand. The time-free component at any parameter degree defines the extended $K_t$, and the negative time component defines the extended $P_t$. At fixed metric the spatial part has unit mass with the prescribed holomorphic volume. Holomorphic differentiation multiplies the Gaussian by $-\eta/4$ in the corresponding component. All difference signs are fixed by the endpoints.

Write $\partial_{P_{\epsilon,L}}$ for the even Wick contraction of the propagator integrated over $\epsilon\le t\le L$ and $\Delta_t$ for the odd contraction of $K_t$. Both count an unordered pair once. With $d_{\rm par}$ the simplex differential,
$$
 [d'+d_{\rm par},\partial_{P_{\epsilon,L}}]=\Delta_\epsilon-\Delta_L .
$$
This identity follows by integrating closure in $t$. The internal contractions use the fixed inverse pairing. In operator form the extended heat operator is $\exp(-t[d'+d_{\rm par},d'^*])$, with the adjoint for the chosen gauge. Indeed the extra commutator differentiates the constant-coefficient adjoint, a sum of partial derivatives times exterior contractions. These anticommute pairwise before multiplying by parameter forms. On the Gaussian their exponential replaces $dx,d\bar z$ by
$$
 dx-\tfrac{x}2 d_{\rm par}\log b,\qquad
 d\bar z-(d_{\rm par}A_{\rm h})A_{\rm h}^{-1}\bar z .
$$
Including time differentiation gives exactly the displayed $d\chi,d\eta$. The extended propagator inserts $d'^*$ into that heat operator.

## Smooth sector forms with arbitrary exterior fields

Ground one vertex. Denote the grounded edge incidence matrix by $B$ and a positive integral fundamental cycle matrix by $C$, with $CB=0$. Write $t$ for the diagonal time matrix in matrix expressions. Set
$$
 \Lambda=B^{\mathsf T}t^{-1}B,\quad
 M=CtC^{\mathsf T},\quad U=\det M,\quad
 L_{\rm tr}=\Lambda^{-1}B^{\mathsf T}t^{-1}.
$$
The last matrix is a left inverse of $B$. Replacing the tree inverse by $L_{\rm tr}$ adds linear combinations of the rows of $C$. Thus stacking $L_{\rm tr}$ above $C$ has determinant one in the oriented convention. This is an algebraic operation on already formed differential rows, with no differentiation of the change of basis.

Fourier transform every compact smooth coefficient of an external field in all eleven directions. The remaining volume integrations are Gaussian in the relative positions. Fourier momenta are real, with complex sources $\lambda_{\rm ext}^{\mathsf T}z-\bar\lambda_{\rm ext}^{\mathsf T}\bar z$ and imaginary real-direction source $\mathrm i\kappa x$. The sole center condition is total momentum conservation. In each of the six component directions the edge rows are $B\,dY-\varphi$, where $dY$ are the corresponding relative component differentials. In the real direction and in the holomorphic block respectively,
$$
 \varphi_e=\tfrac12 x_e\,d\log(t_e b),\qquad
 \varphi_e=d(t_e A_{\rm h})(t_e A_{\rm h})^{-1}\bar z_e .
$$
The second expression is column-valued. Stacking the row changes gives $dY-L_{\rm tr}\varphi$ and $-C\varphi$. Translation of the exterior integration variables therefore evaluates **every** external relative differential at $L_{\rm tr}\varphi$ and leaves the cycle rows $-C\varphi$. The six center differentials are untouched. This exterior substitution follows by expanding the top coefficient in the relative $dY$.

On the sector $t_1\le\cdots\le t_E\le L$ use $s_i=\sqrt{t_i/t_{i+1}}$ for $i<E$ and $s_E=\sqrt{t_E/L}$. Entries of $L_{\rm tr}$ are smooth on the closed cube. In the spanning-tree formula divide all cotree weights by that of the greedy tree in increasing time order. A prefix has at least its nullity many cotree edges, with equality for the greedy tree. Every quotient is a monomial of nonnegative powers and the common denominator contains one. The grounded inverse $\Lambda^{-1}=L_{\rm tr}t L_{\rm tr}^{\mathsf T}$ is smooth as well. All formulas at a face below mean the resulting smooth extension.

The Gaussian scalar determinant is
$$
 (v_5(4\pi)^{11/2})^{-\ell}
 b^{-\ell/2}(\det A_{\rm h})^{-\ell} U^{-11/2}
$$
times the Fourier Gaussian. The identity $\det\Lambda=U/\prod_e t_e$ gives these powers. The Fourier Gaussian is an exponential of a nonpositive real quadratic form in the real momenta with smooth coefficients, so every prescribed number of derivatives in the cube and metric parameters is bounded by a polynomial in momenta uniformly on the cube.

In the complex block there are no connected moments between any two antiholomorphic coordinates. Thus the normalized $\eta$ on each edge can be replaced in all products by its mean $4y$, where $y=L_{\rm tr}^{\mathsf T}\lambda_{\rm ext}$ acts separately on the five source columns. Write $y=y_0+C^{\mathsf T}J$ for a time-independent particular solution $B^{\mathsf T}y_0=\lambda_{\rm ext}$. The columns of $J$ are smooth, for instance by reading the chord currents. Then
$$
 Cty=0,\qquad
 M^{-1}C\,dt\,y=-dJ,\qquad
 C\,d(t A_{\rm h})\,y=A_{\rm h}C\,dt\,y .
$$
The two matrix factors on different slot sets commute. The five cycle wedges absorb $U^{-5}(\det A_{\rm h})^{-\ell}$ exactly by applying $M^{-1}$ to cycle slots and $A_{\rm h}^{-1}$ to complex slots. They leave the same signed holomorphic voltage wedges as at the identity metric. In particular there are no complex metric derivatives in the cycle rows. Endpoint holomorphic derivatives use the same bounded $y$.

For the real direction choose $R$ with $\det R>0$ and $F=\sqrt t\,C^{\mathsf T}R$ an oriented orthonormal frame, so $\det R=U^{-1/2}$. In this calculation $F$ denotes only the cycle frame. Divide each fundamental cycle column by the square root of its chord time. Every tree edge on its path is earlier. The entries are smooth monomials and the chord minor is a signed identity, so orthonormalization is smooth. Put $\Pi=1-FF^{\mathsf T}$. For a unit-covariance real Gaussian column $\xi$ and $w=L_{\rm tr}^{\mathsf T}\kappa$, completion of squares gives the following Wick substitution, with $\chi$ now the column of real edge differences in heat units.
$$
 \chi=2\mathrm i\sqrt{bt}\,w+\sqrt2\,\Pi\xi,\qquad
 \varphi=d\sqrt{bt}\,\chi .
$$
Indeed $\Pi=t^{-1/2}B\Lambda^{-1} B^{\mathsf T}t^{-1/2}$. The frame $F$ is unchanged by the common real diffusivity. Applying $b^{-1/2}R^{\mathsf T}$ to the cycle rows absorbs $b^{-\ell/2}U^{-1/2}$ and gives, up to the initial row sign,
$$
 b^{-1/2}R^{\mathsf T} C\varphi
 =2\mathrm i F^{\mathsf T}d\sqrt{bt}\,w+\sqrt2\,dF^{\mathsf T}\Pi\xi .
$$
Here $F^{\mathsf T}\sqrt t\,w=0$ eliminates the $db$ term of the mean, and $F^{\mathsf T}\Pi=0$ eliminates that of the fluctuation. The relative test rows $L_{\rm tr}\varphi$ in all six directions are smooth, including the parameter forms. Taking the finite Gaussian moments preserves these bounds.

Consequently the form obtained after testing each graph and before time integration extends smoothly to the closed cube, uniformly after any fixed number of derivatives with polynomial momentum bounds. Such polynomials are integrable against the Fourier transforms of smooth compact tests. Statements for smooth additional positive-time edges follow by Fourier transforming those edge differences too. Removing them may leave several components. Each component produces its momentum-conservation delta. In a connected graph with an exterior test these deltas can be eliminated by a spanning tree of the component graph and one test momentum, with unit Jacobian. Remaining integrations still have Schwartz bounds. This gives the same result for polynomial derivatives of the additional kernels and for fixed-scale contractions.

## The lower heat face as a sum of collision faces

Unmarked terms integrate the top time component on the cube with $\prod_i s_i\ge\sqrt{\epsilon/L}$. Smoothness gives convergence. For small $L$ the top time form has a factor $d\sqrt{t_E}$ after using $\sqrt{t_E}$ rather than $s_E$. The preceding formulas extend smoothly in that coordinate down to zero. Thus every nonempty unmarked contraction begins at a positive power of $\sqrt L$. Taylor expansion in $\sqrt L$ gives polynomial momentum coefficients because $\Lambda^{-1}$ vanishes at total collapse. The same bounds give the remainder in each test seminorm. This is asymptotic locality.

For the marked terms the relevant component has time degree $E-1$. With $\delta=\sqrt{\epsilon/L}$, integrate it on $\prod_i s_i=\delta$ with the inward orientation. For the component omitting $ds_j$, solve $s_j=\delta/\prod_{i\ne j}s_i$. The remaining variables range over the unit cube with $\prod_{i\ne j}s_i\ge\delta$ and the orientation sign is $(-1)^{j-1}$. No singular Jacobian is left. Dominated convergence gives the integral of this component on $s_j=0$. Thus the lower section tends to the sum of the individual zero faces, with no additional corner terms. Ties have measure zero. The argument also covers the single-edge case.

For the signs, order the letters and place edge forms to the left of their odd letter contractions. On the face with heat mark at position $j$ starting at one, moving the time forms to the front in the product of closed forms gives $(-1)^{E-1+\binom{E-1}2}$. The inward face gives $(-1)^{j-1}$. Their product equals $(-1)^{\binom E2-(j-1)}$, exactly the sign of moving all letter contractions past the later component forms, with one even heat form. Parameter degrees are included in total form parity.

In the interior of a zero face let the prefix of the first $j$ edges collapse. All remaining times are positive, so these remaining kernels are smooth tests on the prefix. Apply the preceding formulas to each connected component of that prefix. At collapse the relative test rows vanish tangentially, as do the real cycle means. The scalar Fourier Gaussian becomes one. The remaining cycle rows contain no parameter forms and have time degree $6h$ for a connected component of loop number $h$. They are horizontal for its radial variable by $Cty=0$ and the scale independence of $F$. A prefix with two or more components therefore cannot fill the $j-1$ shape directions. A surviving prefix is connected and satisfies
$$
 j=6h+1,\qquad |V_{\rm prefix}|=5h+2 .
$$
An edge outside the prefix joining two of its vertices becomes a self-edge and vanishes. For odd $h$ the centered real moment vanishes. The remaining component uses only the holomorphic momenta of the tests and of outgoing edges. It has their entire component wedge at the common point. It is exactly the ordered local contact, with its original Wick sign and normalization. Summing the sectors of that prefix integrates the usual projective time ratios. In the physical convention the scalar coefficient on its cycle kernel at $h=2r$ is $(2^6\pi^{11/2})^{-2r}$, before field permutations and the orientation factors already fixed in the graph convention. This conclusion sets no momentum or component restriction on the **outer** graph.

Label the input vertices before dividing by their factorial. Selecting $s$ inner vertices gives the product $1/(s!(v-s)!)$ of the inner coefficient and the outer coefficient with one distinguished insertion. Polarized flags and the labelled edge permutations count an unordered contraction once. The graph loop numbers add. Positive-time outer propagation of the full local residual is therefore the complete marked limit. The same reasoning works for a distinguished polynomial coefficient in the vertices by differentiating Fourier delta functions. Keep at least one compact test to fix the center.

## Master equation and changes of scale

Let $A_\epsilon[L]$ denote the connected expansion
$$
 A_\epsilon[L]=\hbar\log\left(e^{\hbar\partial_{P_{\epsilon,L}}}e^{A/\hbar}\right),
 \qquad A[L]=\lim_{\epsilon\downarrow0}A_\epsilon[L].
$$
The formal propagator intertwining is
$$
 (d'+d_{\rm par}+\hbar\Delta_L)e^{\hbar\partial_{P_{\epsilon,L}}}
 =
 e^{\hbar\partial_{P_{\epsilon,L}}}
 (d'+d_{\rm par}+\hbar\Delta_\epsilon).
$$
The input $A$ is gauge independent and $d'A=0$ by the full wedge and integration by parts. $\Delta_\epsilon A=0$ by diagonal pullback. The remaining term is the marked sum just computed. Thus for a local solution,
$$
 (d'+d_{\rm par})A[L]+\hbar\Delta_L A[L]
       +\tfrac12\{A[L],A[L]\}_L=0 .
$$
Here the bracket is generated by $\Delta_L$. A coefficient differential on a formal parameter algebra may be added to both sides, with its action on $A$ included in the local residual. The proof is unchanged because it supercommutes with the spacetime kernels.

For $0<L<L'$ the identity $P_{\epsilon,L'}=P_{\epsilon,L}+P_{L,L'}$ and the smooth extra-edge argument give
$$
 e^{A[L']/\hbar}=e^{\hbar\partial_{P_{L,L'}}}e^{A[L]/\hbar} .
$$
Pullback in the gauge simplex commutes with the construction. A path gives a BV homotopy, and every simplex gives the corresponding higher compatibility. Positive Hermitian matrices and positive real diffusivities form a convex parameter space. This comparison concerns constant flat heat gauges, with no assertion for curved backgrounds or arbitrary non-heat regulators.

## Restoring the full free differential

Let $q=\{D,-\}$ use the unsmoothed bracket. It is an odd constant holomorphic first-order linear differential on the internal letters, carrying $\mu$ into the density and the scalar potential into the one-form. Thus $q^2=0$ and it supercommutes with $d'$ and $d'^*$. It preserves the pairing by Hamiltonianity. The full free differential $d'+q$ gives the very same heat Laplacian.

For completeness the two descriptions have an exact conjugation. Write $T_{\epsilon,L}=[\partial_{P_{\epsilon,L}},D]$ with $D$ acting by multiplication. This is an even linear vector field since the diagonal contraction vanishes. The identities
$$
 [T_{\epsilon,L},D]=0,\qquad
 [\partial_{P_{\epsilon',L'}},T_{\epsilon,L}]=0,\qquad
 [T_{\epsilon',L'},T_{\epsilon,L}]=0
$$
follow respectively from the absence of $D$–$D$ pairings, the vanishing of the two-propagator chain through $D$ by $(d'^*)^2=0$, and the first two identities by Jacobi. The same statements hold for extended propagators since the metric derivatives of the adjoint also supercommute with the adjoint. Furthermore
$$
 [d'+d_{\rm par},T_{\epsilon,L}]=q_\epsilon-q_L,\qquad
 [\Delta_t,T_{\epsilon,L}]=[\partial_{P_{\epsilon,L}},q_t]=0,\qquad
 [q_t,T_{\epsilon,L}]=0 ,
$$
where $q_t=\{D,-\}_t$ is $q$ times the extended heat operator. For the middle equality $q$ preserves the inverse pairing and commutes in the graded sense with both propagator and heat operators. Applying the same heat operator to either end of the translation-invariant propagator gives the same convolution, including the adjoint terms in the parameter directions. The last equality also follows by the absence of $D$–$D$ pairings. All identities hold first between positive times. The zero lower endpoint follows on tests, with $q_\epsilon\to q$.

With $A=D+V$ define $V[L]$ by the connected expansion of $V$ alone. Conjugating the heat operator by $e^{D/\hbar}$ gives
$$
 A[L]=D+e^{T_{0,L}}V[L],\qquad
 e^{-T_{0,L}}(d'+d_{\rm par}+q_L+\hbar\Delta_L)e^{T_{0,L}}
 =d'+d_{\rm par}+q+\hbar\Delta_L .
$$
The exponential of the derivation is finite on each polynomial arity since its square on a single field is zero. The equation for $A[L]$ is consequently equivalent to
$$
 (d'+q+d_{\rm par})V[L]+\hbar\Delta_L V[L]
       +\tfrac12\{V[L],V[L]\}_L=0 ,
 \qquad
 e^{V[L']/\hbar}=e^{\hbar\partial_{P_{L,L'}}}e^{V[L]/\hbar}.
$$
This completes the conditional comparison. At field-independent and linear order no vacuum shift is generated by contractions. For one exterior field at total momentum zero, no relative differential can occur because all six center differentials must come from that field. The cycle forms are horizontal at fixed metric, so the top time component with at least one edge vanishes. The argument does not require setting external topological momentum to zero in higher arity.


## Exact checks

[The calculation](scales.py) eliminates the relative exterior rows by full determinants on a graph with two overlapping cycles. It compares the complex Wick contractions of a non-diagonal Hermitian heat matrix with the real-coordinate inverse, tests a noncommuting metric variation, and compares all five real edge-time derivatives and the diffusivity derivative before and after orthonormalization. It also tests one partial collapse symbolically, all mark positions up to 26 edges, and 27 lower-section monomial limits including logarithmic cases. These finite tests check the identities used in the proof.

~~~sh
python3 -B scales.py
~~~
