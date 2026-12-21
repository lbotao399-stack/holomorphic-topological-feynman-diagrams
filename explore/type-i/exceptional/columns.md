# Local rigidity at order two

Use the two simple factors, the kinetic form $B=B_1+B_2$ and the first couplings of [the eight-gauge calculation](eight.md). Work with gauge jets of strictly positive derivative order and all jets of the two primary fields $\eta,\mu$. Impose constant gauge invariance, invariance under exchange of the two factors, determinant weight two and integration modulo total derivatives on the flat fivefold. A bare gauge field has length one, the two-form $B_\eta$ dual to $\eta$ has length one, and the four-form $B_\mu$ dual to $\mu$ has length three. Both forms are closed. Derivatives preserve length. Their respective weights before derivatives are $0,2,4$.

Let $Q_0$ be the gauge differential in the Hamiltonian convention and $\delta$ the closed variation from the first disks. At total weight ten,
$$
                   H^7(Q_0+\delta)=H^8(Q_0+\delta)=0 .
$$
The superscript counts length. This removes the local obstruction at order two and makes the correction unique modulo the leading differential in this complex. The proof is independent of the numerical values of the two-loop diagrams. It does not require a trace representation of the exceptional gauge algebra.

## One gauge algebra at a point

Denote the gauge field by $A$. For each factor use the even closed two-form current
$$
                   D_i=\tfrac12 B_i(dA\wedge dA),
$$
where $d$ is holomorphic exterior differentiation, in the coefficient order of the [tree calculation](tree.md). It is $Q_0$-closed by invariance. Include its total derivatives, with the linear relations of a closed two-form. For a single $E_8$ the free graded commutative algebra on these jets maps to the invariant gauge complex. We show it induces an isomorphism on every polynomial representation in a rectangle with five rows and two columns.

All derivative and form indices count as boxes. The target determinant square has shape $(2^5)$. In tensor products and in the exterior resolution for total derivatives no subdiagram can exceed this rectangle, by the Littlewood–Richardson rule. To calculate these multiplicities, evaluate the derivative slots on a purely odd two-dimensional space. In each homogeneous degree this twists the permutation action on the tensor power by the sign. Thus a diagram with columns of heights $i,j$ becomes the ordinary $GL(2)$ diagram of row lengths $i,j$. This operation preserves the multiplicity differential. In particular the ordinary symmetric jets of order three and higher disappear. This concerns the derivative labels only, without any modification to the colour algebra.

The two single derivatives become commuting adjoint variables $X,Y$. The double derivative becomes an odd adjoint variable $Z$ transforming by the determinant. In the invariant complex the terms containing an undifferentiated gauge field cancel. Consequently the differential kills $X,Y$ and sends $Z$ to $[X,Y]$ up to the common sign of the gauge differential. With $k$ double derivatives the weight-$(i,j)$ space therefore has dimension
$$
 c(i,j,k)=\dim\left(
   \operatorname{Sym}^{i-k}\mathfrak e_8^*
   \otimes\operatorname{Sym}^{j-k}\mathfrak e_8^*
   \otimes\Lambda^k\mathfrak e_8^*
 \right)^{E_8}.
$$
Use zero for negative powers. For $i\ge j$ the highest-weight multiplicity is $c(i,j,k)-c(i+1,j-1,k)$. The character calculation averages over three cycle partitions, with the sign only on the last one, using the [root calculation](characters.py).

For this paragraph write $B_i$ for the form on the chosen copy. The two-form current and its first derivatives give the even generators
$$
              B_i(X,X),\quad B_i(X,Y),\quad B_i(Y,Y)
$$
and the odd generators $B_i(X,Z),B_i(Y,Z)$. Indeed the first derivative of a closed two-form has shape $(2,1)$, and every higher derivative has width greater than two. The five displayed generators are independent in the graded sense in cohomology. Restrict $X,Y,Z$ to a Cartan subalgebra. All boundaries restrict to zero. The three Gram entries of $X,Y$ vary freely on a dense open set, and the two linear forms on the odd variable $Z$ are independent there.

## Lower rank certificates

Every column in [forests.json](forests.json) is an actual invariant. For the key $ijk$, start with $i-j$ copies of $X$, followed by $j-k$ pairs $(X,Y)$ and $k$ odd slots. Antisymmetrize each pair and alternate the odd slots. This is a highest weight vector of weight $(i,j)$ since replacing a $Y$ by $X$ kills its pair. The digits after the hyphen permute the slots, numbered from zero. The digits before it cut the result into consecutive blocks. Use the invariant nested bracket and pairing of [the seven-gauge rows](eight.md#three-seven-gauge-preimages) in each block and multiply. Insert $[X,Y]$ in the last odd slot to evaluate the differential up to a common nonzero scalar. This description uses multilinear alternating tensors, so the odd slot evaluations are ordinary Lie algebra elements.

The replay restricts to $\mathfrak{so}_{10}\subset\mathfrak{so}_{16}\subset\mathfrak e_8$, where the form is the vector trace. It computes the determinant of each evaluation matrix modulo 1009. A nonzero residue proves independence over the rationals. In the largest square $(5,5)$ the dimensions at $k=0,\ldots,5$ and the ranks out of these spaces are
$$
                 (0,2,13,11,1,0),\qquad(0,0,2,10,1,0).
$$
This leaves one class at $k=2$. For every shape the incoming and outgoing lower bounds plus the independent current classes exhaust the whole dimension. [All 21 shapes, 17 nonzero minors, 44 columns](columns.log). The direct sum of two simple factors follows by tensor product.

## Passing to the integrated equation

At a point replace the two gauge factors by the free current algebras just proved, leaving the primary fields unchanged. This is a chain map also for the full differential. The first variation sends $B_\eta$ to a nonzero multiple of $D_1+D_2$, and $B_\mu$ to a nonzero multiple of
$$
        D_1\wedge D_1-D_1\wedge D_2+D_2\wedge D_2.
$$
These are precisely the quadratic and quartic disk tensors. Filter by the number of primary fields. The leading differential is $Q_0$, so the map remains a cohomology isomorphism in the rectangle. The map commutes with translations.

To justify integration, resolve the five components of the total momentum by their Koszul complex, giving each exterior letter weight one. The preceding comparison applies with these extra tensor slots. In the opposite order of calculation a positive gauge factor is the first syzygy of the residue field. A closed $r$-form coefficient is the $r$th syzygy. For a tensor of total syzygy order $s$, homology in positive exterior degree $l$ has weight $s+l\le5$ by [successive exact sequences](../../taxonomy/10d-order-three/exchange/primary/modules.md#freeness-of-the-quotient). Symmetry projections are exact. Thus at weight ten only the ordinary quotient by total derivatives remains. Both filtrations are finite. This proves the comparison after integration.

Write $P=D_1+D_2$, $R=D_1-D_2$. With the actual disk constants $\lambda,\tau$ in these currents, the variations are
$$
       \delta B_\eta=\lambda P,\qquad
       \delta B_\mu=\tau(P\wedge P+3R\wedge R).
$$
Replace $B_\mu$ in this calculation by $B_\mu-(\tau/\lambda)B_\eta\wedge P$. This is still a closed four-form. The $P,B_\eta$ jet pairs are now contractible by sending $P$ to $B_\eta/\lambda$ and dividing the extended homotopy by the number of paired factors. This commutes with translations and preserves the exchange symmetry. Only the even two-form $R$ of length two and the shifted odd four-form of length three remain. The former changes sign under exchange.

At length eight the possible multiplicities of the two forms are $(4,0),(1,2)$. The latter is exchange odd. In the former case represent each closed two-form on a nonzero momentum $p_i$ as $p_i\wedge v_i$ for a covector $v_i$. Two further derivatives give six momentum slots. Conservation leaves at most three independent momenta. Each of the two determinants must use exactly three momenta and two $v$ slots. The triple of momenta reduces up to sign to the same fixed triple in both determinants. The product of the two signs from a simultaneous permutation of this triple is one. Symmetrizing the four two-forms now kills each pairing because the two $v$ slots of a determinant are antisymmetric.

At length seven the only case is $(2,1)$. Write the four-form as momentum wedged with a three-form. Five momentum slots must now fit into two determinants with at most two independent momenta. This gives zero. These symbol tests are faithful after balancing. Indeed each closed-form module embeds in the free module of potentials by the Koszul map. Replacing one factor at a time, the possible kernel is a first total-momentum homology with that factor replaced by the preceding syzygy. Its weight is at most five. Thus the tests at weight ten lose no class supported on exceptional momenta.

## Independent computation

[Newton recurrences](audit.py) compute the exterior and symmetric powers separately, then pair their characters. The same 44 columns over $\mathfrak{so}_{12}$ give [all 17 ranks](audit.log) modulo 1013. Counting the determinant square in the integrated free fields by [the exterior resolution](integrated.py) gives $1-2+1=0$ for $(2,1)$ and $1-1=0$ for $(4,0)$. The single class for $(1,2)$ is removed by exchange. [Counts before and after exchange](integrated.log).

Run `./replay.sh` with the dependencies in [the calculation](README.md).
