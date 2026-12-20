# Supergravity multiplets at every level

Use the nonnegative fivebrane grading of [Raghavendran–Williams, Propositions 4.2–4.3 and (4.28)–(4.31)](https://arxiv.org/abs/2210.07910v1). For $p\ge2$ put $j=p-2$. In the tangent bundle $T$ of the threefold, with canonical bundle $K$, the level $V^{(j)}$ has even and odd parts
$$
\begin{aligned}
 V^{(j)}_{\rm even}&=(S^j\otimes T\oplus S^{j+2})\otimes K^{-j/2},\\
 V^{(j)}_{\rm odd}&=(S^{j-1}\oplus S^{j+1}\otimes T^*)\otimes K^{-(j+1)/2}.
\end{aligned}
$$
Here $S^m$ is the $m$th symmetric power of the spin doublet and $S^{-1}=0$. In particular $V^{(0)}$ is the adjoint of $E(3|6)$.

In the shifted cotangent theory, the level contributes the following local four-cochain in units of the self-paired tensor four-gon:
$$
 \boxed{-2\big(6p(p-1)+1\big).}
$$

## Why one trace determines the entire wheel

For $j\ge0$ the transverse description uses divergence-free bulk vectors and closed two-forms in the fivefold, at a fixed weight. Eliminate transverse divergence using the transverse Euler vector as in (4.15). Represent the two-form by a one-form modulo exact forms as in (4.19)–(4.21). At normal degree $j+1>0$ the transverse homotopy divides only by this positive integer. These representatives and projections use finitely many tangential derivatives. The adjoint action of the weight-zero subalgebra preserves this subquotient by Jacobi. It therefore gives a representation by polynomial differential symbols at each $j$. This argument uses the strict bracket on the jets of positive normal degree. The central extension has weight $-1$ and does not occur.

The [oriented simplex argument](M5_HEAT.md#ce-identity-without-sampling) gives a closed cochain for every such representation and any finite polynomial order. The [cycle test](CYCLES.md) shows that a wheel with zero commuting value is exact if its coplanar value also vanishes. The latter is automatic for every wheel. Even the **representative** is fixed in the invariant heat convention. To see this, take momenta $e^1,e^2,-e^1,-e^2$ and odd one-form coefficients $e^3$. Denote by $H$ the diagonal matrix with entries $1,-1$, by $E$ the raising matrix, and by $O^\pm$ the odd inputs of upper or lower spin weight. Test the two doubled boundaries in the [frame computation](ward/REVIEW.md) on
$$
 (H,H,O^+,O^-),\qquad
 (H,E,O^-,O^-),\qquad
 (X,H,O^+,O^-),
$$
where $X$ has vector coefficient dual to $e^1$. With $P,Q$ the two integer lifts, [restriction.py](restriction.py) gives
$$
 \big(2d(XOO),2d(AOO),P,Q\big)=
 \begin{pmatrix}
 0&4&-384&-96\\
 0&0&-96&-24\\
 2&1&48&12
 \end{pmatrix}.
$$
The first two columns have rank two and the whole matrix has rank three. The full closed space has dimension four. Thus its subspace vanishing on planar momenta is the line $P-4Q$. This statement concerns the fixed representatives with tangent linear and spin invariance, including all odd inputs.

## Spin trace and mixed check

For four diagonal currents, the action on the transverse degree has diagonal blocks given by the spin representations in $V^{(j)}$. In the vector sector a vertical Hamiltonian field is preserved, and differentiating the current on a horizontal field gives only a vertical correction. In the one-form sector a horizontal covector is preserved and differentiating the current on a vertical one-form can add a horizontal one. Thus the off-diagonal terms cannot occur in a trace. For $\nu=2,4$ write the spin moment as
$$
 M_\nu(m)=\sum_{\substack{0\le i\le m\\\text{weights of }S^m}}(m-2i)^\nu.
$$
Then
$$
\begin{aligned}
 M_2(m)&=m(m+1)(m+2)/3,\\
 M_4(m)&=m(m+1)(m+2)(3m^2+6m-4)/15,\\
 3M_4(j)+M_4(j+2)-M_4(j-1)-3M_4(j+1)&=2(6p(p-1)+1).
\end{aligned}
$$
The one-unit shift reverses this sign. The tensor value is $\operatorname{tr}_{\mathbf2}H^4/2=1$.

For the mixed input use $e^1,e^2,e^3,-e^1-e^2-e^3$ in order, with the first two vector fields polarized along the second and first basis vectors and the other two inputs $H$. Both vector divergences vanish. In lexicographic order of the six tails after the first vertex, the [simplex moments](M5_HEAT.md) give the products of transport symbols
$$
 \frac1{80}(-8,-8,-4,-8,-4,-8),\qquad
 \frac{-40}{6\cdot80}=-\frac1{12}.
$$
The matrix corrections have separate traces zero and product trace one on both $T$ and $T^*$. Before the shift the value is
$$
 -\frac{3M_2(j)+M_2(j+2)-M_2(j-1)-3M_2(j+1)}{12}
 +M_2(j)-M_2(j+1)
 =-\frac{6p(p-1)+1}{6}.
$$
The free value is $-1/12$. The [independent degree-eight index](restriction.log) checks the full even polynomial. Applying the half-density factor in $\operatorname{Td}(T)=e^{c_1(T)/2}\widehat A(T)$ to the supercharacter of $V^{(j)}$ yields
$$
 [\operatorname{Td}(T)\operatorname{ch}(V^{(j)}_{\rm even}-V^{(j)}_{\rm odd})]_8
 =2(6p(p-1)+1)I_8^{\rm zm}(1).
$$
Here $[\ ]_8$ selects form degree eight and $I_8^{\rm zm}(1)$ is the [one-brane polynomial](inflow.md). The superrank vanishes. Only the fourth character term and $-p_1(T)/24$ times the second enter.

## Finite tower and the two chiral reductions

Take the jet Lie algebra in nonnegative weights modulo weights $\ge N-1$, $N\ge2$, with its cotangent fields. This truncation is an ideal quotient because the bracket adds weights. A positive-weight insertion strictly raises weight and the others preserve or raise it. Every trace containing such an insertion vanishes. On the weight-zero quotient the total multiplier is
$$
 -2\sum_{\substack{2\le p\le N\\\text{supergravity levels}}}
 (6p(p-1)+1)=-4N^3+2N+2 .
$$
Thus $4N^3-2N-2$ free tensors coupled through the projection to weight zero cancel this local anomaly at all orders by the [same edge count](M5_HEAT.md#local-perturbative-equation). This conclusion is for the shifted cotangent model, with no sum over an infinite tower or assertion of a quantum bulk equivalence.

For transverse rotation weights $x,y$ the interacting [M5 central charge](inflow.md#chiral-reduction) is
$$
 c_L(x,y)=N-1+(N^3-N)\frac{(x+y)^2}{xy}.
$$
Consequently $c_L(x,y)+c_L(x,-y)=4N^3-2N-2$. This identity of reduced charges alone cannot cancel the six-dimensional coplanar anomaly. The multipliers agree with [Beccaria–Tseytlin (4.7)](https://arxiv.org/abs/1510.02685v4) and the finite sum with [their finite sum, footnote 15](https://arxiv.org/abs/1412.0489v2).
