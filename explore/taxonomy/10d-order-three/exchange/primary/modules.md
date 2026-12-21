# A translation-linear contraction of positive traces and primary fields

Here $Q_0 c=-c^2$. A positive jet has at least one holomorphic derivative. Work in stable defining traces over $\mathbb C$, with the signed cyclic action on the odd gauge field $c$. Each argument is polynomial in its incoming momentum. Let $D$ be the polynomial ring in the five components of the total momentum $P$ of one word. Multiplication by these components is simultaneous translation differentiation. All splittings below can be taken homogeneous and $GL(5)$-equivariant.

## The single trace before integration

Let $C_r$ be the space of length-$r$ single traces of positive jets. For $1\le r\le5$ take $T_r$ to be the $D$-span of the components of $\operatorname{tr}((dc)^r)$, with $d$ holomorphic exterior differentiation. Set $T_r=0$ for $r>5$. Cyclicity cancels the undifferentiated $c$ terms in $Q_0$, leaving a map $C_r\to C_{r+1}$. It annihilates $T_r$.

The inclusion $T\to C$ induces the cohomology isomorphism used in the [three-loop calculation](../zeta.md#which-closed-terms-can-survive). Here are the details needed for a single trace. Include the constant jets temporarily. In the stable range, the dual of the length-$r$ cyclic word differential multiplies consecutive entries in the polynomial algebra on the five coordinates, including the cyclic pair. This is the cyclic chain complex in degree $r-1$. The diagonal Koszul resolution identifies Hochschild homology with differential forms. The map sending a chain to the first function times the exterior differentials of the others divided by $(r-1)!$ carries Connes' operator to $d$. At positive polynomial weight contraction by the Euler field divided by weight contracts the de Rham complex. The cyclic groups are then $\Omega^{r-1}/d\Omega^{r-2}$, mapped by $d$ to closed $r$-forms. At weight zero there is one class in each odd length. See [Costello–Li, Section 6](https://arxiv.org/pdf/1505.06703#page=55).

The positive-weight classes have representatives dual to differentiating **every** argument, namely the indicated components and their total derivatives. They are independent already on one diagonal projector, by the wedge identity below. To remove the constant Lie algebra, take invariant cochains of the positive ideal. In each finite weight the compact form splits these cochains equivariantly into cohomology and contractible pairs. In the split extension by the constant algebra this leaves the invariants tensored with constant-algebra cohomology, since the compact Casimir contracts the nontrivial coefficient representations. The constant-algebra factor consists of the free graded products of the odd, weight-zero traces. The full invariant algebra in stable rank is the free graded symmetric algebra on its single traces, and $Q_0$ acts on each trace separately. Symmetrization is exact in characteristic zero. Removing the constant factor and taking indecomposables therefore gives precisely $H^r(C,Q_0)=T_r$. This argument can be made at any finite word and weight bound by first taking a larger ordinary rank.

## Freeness of the quotient

The extra assertion needed here is that **$C_r/T_r$ is graded free over $D$**. In particular one can split complexes before imposing momentum conservation, with no inverse powers of momenta.

Use the Koszul complex on the five components of $P$, writing $K_i(M)$ for its homology in exterior degree $i$ on a module $M$. Its degree-zero homology is $M/PM$. For a single wave write $\mathfrak m$ for the ideal of positive-degree momentum polynomials. Take tensors over $\mathbb C$ with $P$ acting by the sum over factors. Any factor free over its own momentum ring makes the result free over $D$. For a free generator this follows by replacing that wave's momentum by the total minus all the others. Thus
$$
 0\longrightarrow\mathfrak m\longrightarrow\mathbb C[p]\longrightarrow\mathbb C
 \longrightarrow0
$$
and the long exact sequence give $K_i(\mathfrak m^{\otimes r})=K_{i+r}(\mathbb C)$ for $i>0$. The right side is the exterior power of degree $i+r$ on five generators.

For an increasing list of $i+r$ coordinate labels, antisymmetrize their assignments to the $r$ linear factors $p_1,\ldots,p_r$ and $i$ Koszul letters. Contraction with $P$ gives zero by repetition. The polynomial degree is the minimum $r$, so a boundary is impossible. The lists give independent tensors and exhaust the dimension above. Their cyclic sign on the first $r$ arguments is $(-1)^{r-1}$, exactly the odd-word sign. All these cycles survive the cyclic projection and lie in the subcomplex on $T_r$.

Indeed the symbol on a diagonal projector is represented by
$$
              p_1\wedge\cdots\wedge p_r=P\wedge p_2\wedge\cdots\wedge p_r.
$$
The remaining $r-1$ momenta are independent over $D$. Thus $T_r$ is the image of contraction by $P$ from exterior degree $r$ to $r-1$ in the free Koszul resolution of $\mathbb C$. The common nonzero polarization factor does not change the module. This $r$th syzygy has $K_i(T_r)=K_{i+r}(\mathbb C)$ for $i>0$ by the same long exact sequence. The explicit cycles prove that $K_i(T_r)\to K_i(C_r)$ is an isomorphism there. At $i=0$ the generators of $T_r$ have degree $r$ and are independent in that degree, whereas $PC_r$ begins in degree $r+1$. Hence $K_0(T_r)\to K_0(C_r)$ is injective.

In particular $K_1(C_r/T_r)=0$. Lift a homogeneous basis modulo $P$ to a free cover of the quotient. Its kernel vanishes modulo $P$ by this first homology calculation. Since all degrees are bounded below, induction on degree makes the kernel zero. This also works when there are infinitely many generators, with finitely many at each weight.

## Splitting the differential

The quotient complex $C/T$ is acyclic and degreewise free. For a cycle module $Z^r$ in this quotient use
$$
 0\longrightarrow Z^r\longrightarrow (C/T)^r\longrightarrow Z^{r+1}
 \longrightarrow0 .
$$
For any module $M$, dimension shifting gives
$$
 \operatorname{Ext}^1_D(Z^r,M)=\operatorname{Ext}^{6}_D(Z^{r+5},M)=0
$$
by global dimension five. Thus every cycle module is projective even though the complex continues to the right. Take graded splittings, or take the weight-preserving part of a splitting. Equivariance follows by compact averaging on each finite weight. Lift the preimages of each pair back to $C$ by projectivity and use their actual $Q_0$ images for the other halves. This gives a $D$-linear decomposition into $T$ and two-term contractible pairs. At any bounded weight the linear equations for this procedure are finite.

## The primary fields

Use the holomorphic volume form $\nu$. A divergence-free primary polyvector $\mu$ of rank $5-r$ is represented by the closed form $B_r=\iota_\mu\nu$. Its coefficient parity is $r-1$ modulo two. Include all its jets, with the undifferentiated field of weight $r$. The relations are the coefficients of $dB_r=0$ and their derivatives. Thus the linear observable module for $1\le r\le5$ is the same $r$th syzygy, by exactness of the Koszul complex. For $r=0$ only an odd constant jet remains. In the [first disk](sphere.md) convention the closed bracket against that disk gives
$$
             \delta B_r=\kappa_r\operatorname{tr}((dc)^r),
             \qquad 1\le r\le5,\qquad \delta B_0=0.
$$
Each $\kappa_r$ is the corresponding nonzero disk coefficient including the kernel, in the form identification. This is [Costello–Li, Lemma 6.1.2](https://arxiv.org/pdf/1505.06703#page=56) restricted to primaries. The operation vanishes on gauge fields. It has square zero and anticommutes with $Q_0$.

For $Q_0+\delta$, contract the open pairs above and invert $\delta$ on $T_r$ by the indicated disk map. Extend this odd operation by the graded product rule on the symmetric algebra of traces and closed fields. Its anticommutator with $Q_0+\delta$ counts the factors in these pairs. Divide by their number on each positive-count summand and set the contraction to zero on the unit and $B_0$. It preserves the sum of the number of traces and the number of closed fields. It never lowers the number of closed fields. Since it commutes with total translations it descends through the ordinary quotient by total derivatives. The two remaining summands have weight zero. Thus in positive weight the integrated complex has a contraction, also on the determinant isotypic components.

This is a statement for formal traces. One first constructs a solution there and evaluates it at a finite balanced rank. The contracting map itself need not preserve finite-rank trace identities.
## Multilinear check

[modules.py](modules.py) distributes each of one through five distinct coordinate derivatives among nonempty cyclic slots and the exterior translation factor. It constructs the split-slot differential, the translation differential and the actual first-derivative currents as integer matrices. With five derivatives the single-trace dimensions in lengths one through five are $1,15,50,60,24$ and the outgoing ranks are $0,11,33,23,0$. The cohomology dimensions are $1,4,6,4,1$. Projecting out the currents leaves zero positive Koszul homology in every tested length. [Matrices and ranks](modules.log).
