# All string orders on the propagating threefold fields

Take a complex simple gauge Lie algebra with invariant nondegenerate metric $\kappa$. Suppose its adjoint quartic has the form
$$
 \operatorname{Tr}_{\rm ad}((\operatorname{ad}X)^4)
 =48a\,\kappa(X,X)^2,\qquad a\ne0 .
$$
Define $C_A$ by $\operatorname{Tr}_{\rm ad}(\operatorname{ad}X\operatorname{ad}Y)=C_A\kappa(X,Y)$. For the defining trace on $\mathfrak{so}(8)$ these constants are $1/16$ and $6$.

**Result.** On the flat threefold the integrated holomorphic local obstruction vanishes at every string order on the gauge field and the divergence-free primary vector field, for the interactions below. For a vector $u$ with incoming covector $k$, divergence-free means $u(k)=k(u)=0$. Each internal closed contraction produces exactly such a vector. This restriction also kills the linear term $u_{\rm desc}\partial_\Omega$ of the descendant differential on these holomorphic waves, with $u_{\rm desc}$ the descendant variable. The result includes the pure gauge, mixed and pure vector sectors of this restricted equation. The [minimal extension](minimal.md) treats nontransverse vectors and the first scalar descendant. The theorem here requires no other background fields and concerns the flat patch only.

## Local action and weights

Use the [flat exchange model and orientations](README.md). Let $N=1/(8\pi^3)$ be the geometric loop unit, $\lambda$ the string coupling, $H$ the disk coefficient, $\rho$ the closed pairing coefficient. Use open pairing $\lambda\kappa^{-1}$ and closed pairing $\rho\det(\cdot,\cdot,y)$, with $y$ the current from tail to head. The ordered polarized vertices, each extended by exterior signs, are

| Inputs and incoming momenta | Tensor |
|---|---|
| Gauge $X,Y,Z$ | $\lambda^{-1}\kappa(X,[Y,Z])$ |
| Vector $u$ and gauge $X,Y$ at $p,q$ | $H\,u(q-p)\kappa(X,Y)$ |
| Vectors $u,v,w$ at $k,l,r$ | $\lambda B\det(u,v,w)+\lambda^2 T\,u(l)v(r)w(k)$ |

The last expression uses $k+l+r=0$. Its second term is alternating on these transverse waves by conservation. It is local, with one derivative for each momentum. Antisymmetrizing the polynomial with the usual normalized sum gives a local extension away from transversality. The cubic action on the whole odd master field divides the polarized tensor by $3!$. The coefficients are
$$
 \rho H^2=2aN,\qquad B=2H/\rho,\qquad T=-NH C_A/(12\rho).
$$
The first equality is the [one-loop calibration](README.md). The second fixes the relative normalization of the primary sphere by classical compatibility with the disk. The third is an order-$\lambda^2$ local correction, derived from the mixed box, not an assumption of bare cancellation. The model uses the [type-I primary fields and kernel](https://arxiv.org/pdf/1905.09269#page=28) and [string weights](https://arxiv.org/pdf/1905.09269#page=24). These formulas specify the actual relative normalizations required in the heat prescription.

The integrated cochain of string order $n$ is the coefficient of $\lambda^{n-1}$. For $m$ external vectors, $L$ graph cycles, $c$ internal closed lines, $d$ mixed disks, $v$ spherical cubics of which $t$ are corrections, the incidence and order counts give
$$
 2c+m=d+3v,\qquad
 n=L+c-v+m+t=L+\frac{d+v+m}{2}+t .
$$
The number of holomorphic derivatives is $3L+c+d+3t=3n-2m$. As in the four-open calculation, the only contacts of these cubics have four external slots. In fact a connected $L$-loop top form has $3L+1$ edges and $2L+2$ vertices. All such graph sums are finite at fixed $n$. The coefficient of each graph is the integrated current polynomial times the ordered tail-head sign and
$(-1)^{L+L(L+1)/2}N^L/|\operatorname{Aut}G|$
with the listed tensor and string weights. This includes the one-edge tree. All current polynomials are evaluated before integration.

## Lowest uncancelled coefficient

We derive the needed consistency equation directly. For the same vertices and pairings, assign five labelled external slots and sum connected graphs with $3L+2$ edges and $2L+3$ vertices. Include graphs with two external slots on a terminal cubic. In particular a bridge to such a cubic is allowed. Write $P(y)$ for the full tensor contraction, a polynomial in the edge currents at fixed external waves. A spanning tree has oriented incidence determinant times ordering sign $\sigma$ as in the [kernel conventions](../../../../code/htk/CONVENTIONS.md). With cotree edges $e_1,\ldots,e_L$, take the form
$$
 (-1)^L N^L\sigma P(y)\,d^3y_{e_1}\wedge\cdots\wedge d^3y_{e_L}
$$
times the permutation sign of the local odd words to edge pairs and external labels. Here $d^3y_e$ is the exterior product of the three current differentials. It is closed because every current is affine in the $3L$ displayed components by conservation. Changing a tree changes the determinant of the cotree coordinates by the corresponding orientation sign. On a tight graph this form is exactly the stated geometric convention, since differentiating the cycle equations and passing to cycle-major rows introduces $(-1)^{L(L+1)/2}$ relative to the engine kernel.

For clarity, the [ordered resistance sectors](../../../six-d-Q3/direct-color/README.md) apply also to the new polynomial. On each cube of ratios of successive ordered lengths the tree-current numerator and spanning-tree denominator share the minimal monomial of the denominator. A greedy tree achieves all simultaneous prefix maxima, leaving positive constant term after division. Thus the forms are regular there. Equal-length faces cancel. On a shrinking edge set the surviving trees are maximal forests inside times trees of the quotient. The quotient currents are independent of the inner lengths. The inner sources include the incident quotient currents with precisely their half-edge momentum signs. This gives substitution into every derivative of the inner cochain, including the cubic correction and the closed-edge divergence. The current on a quotient loop is zero.

If the shrinking set has $b$ independent cycles and the outside has $h=L-b$, the face has to have $3b$ inner and $3h$ outer parameters. The outside cotree block is purely outer and the inside block alone can fill the inner variables. Multiple components with edges leave unused relative scales. An omitted edge between vertices in one collapsing component gives a self-loop outside and a zero form. A contributing set is therefore connected and induced, with $3b+1$ edges and $2b+2$ vertices. It gives a four-slot inner cochain and a rooted outside operation on it. On either factor a set supporting $j>0$ cycles must have at least $3j+1$ edges. Indeed its differentiated cycle laws use just the lengths there and kill their common scale, so a violation kills the top form.

The signs can be checked in a face-adapted order. Put the inside edges first. List all inside vertices except their ground, then the outside ordinary vertices, then the inside ground as global ground. With outward boundary orientation the shrinking parameter gives $(-1)^{3b+2}=(-1)^b$. The tree minor is block triangular and moving the inside cotree past $2h+1$ outside tree edges gives $(-1)^b$ again. The two signs cancel and $(-1)^L=(-1)^h(-1)^b$. Move the outside ordinary triples ahead of all inside triples, crossing $2b+1$ triples. This gives one common minus. Move the inside pairs first using the unrooted sign. The remaining sign is exactly the outside action by **forward tail-head** removals on the outside word followed by the inner output. Each inside pair is even, so moving pairs past the outside triples costs no sign. The common minus is immaterial in the zero boundary sum. Closed edges undergo the same permutation because the vector coefficients are odd and the extra determinant pairing is symmetric under simultaneous edge and current reversal.

The symmetry factors also split. First label the vertices, then divide by $(2L+3)!$. Choosing the $2b+2$ inside vertices leaves the product of divisors $(2b+2)!(2h+1)!$. Where edges repeat, labelling all flags and dividing by the local cubic factorials gives the equivalent counting. Each inside output is either an external spectator or bound to exactly one outside spoke. This is the polarized inner cochain followed by the rooted action, including all spoke assignments. A closed spoke gives a transverse vector since its pairing is a determinant with its own momentum. The tensor product of the spoke maps lands in the tensor product of these transverse planes even when the outside tensor does not split. A spoke at zero closed momentum gives zero. Thus a vanishing inner cochain in this restricted sector makes the entire corresponding sum zero.

Consider the additional power of $\lambda$ in the outer operation. Use $d',v',t'$ for its numbers of mixed, spherical and corrected vertices among the $2h+1$ ordinary vertices, $s$ for closed spokes, and $j$ for ordinary external vectors outside. Counting closed incidences as above gives the added exponent
$$
 h+\frac{d'+v'+j-s}{2}+t'.
$$
The ordinary graph after deleting the root is connected. Indeed for each component with the root adjoined the sparsity inequality bounds its edges by $(3V_i-1)/2$ for $V_i$ ordinary vertices there, including the tree case. Summing and using tightness leaves at most one component. Thus there are at least $2h$ nonspoke edges and $s\le h+1$. Positive $h$ gives a strictly positive exponent. The borderline $h=1,s=2$ needs at least one vertex carrying a closed slot. At $h=0$ only one ordinary cubic and one spoke occur. Zero added exponent is possible exactly for an open cubic acting on a gauge slot and a disk acting on a vector slot, both producing two gauge labels.

It follows from Stokes, including the $b=0$ faces, that if all lower string coefficients vanish, the next one is annihilated by the following leading operation. It merges two gauge labels by their Lie bracket and summed momentum, or inserts into a vector slot the closed response of the disk to two gauge labels. The first part is the ordinary classical gauge differential up to a common sign. The latter response at momenta $p,q$ is the vector paired against a covector $z$ by $\rho H\kappa(X,Y)\det(q-p,z,p+q)$, up to the same ordering convention. Its span at fixed nonzero $p+q$ is the entire transverse plane. The argument uses only the consistency equation, with no assumption that the quantum differential already squares to zero.

## Consequences by number of external vectors

All statements below are polynomial identities on conserved transverse waves. It suffices to prove them with the first three momenta independent. On the locus of nonzero individual momenta one can vary the momenta to an independent frame and adjust each vector continuously inside its annihilator. A zero momentum can first be perturbed in the annihilator of its vector and compensated at a nonzero momentum. If all momenta are zero, positive-degree identities follow by homogeneity. The derivative-free cases are tree identities.

Write $\Delta=\det(p_0,p_1,p_2)$. In a frame of three independent covectors, an invariant polynomial with $m$ vector arguments and derivative count $3n-2m$ is $\Delta^{n-m}$ times a linear combination of products with one pairing of each vector with a momentum. This follows by transporting the frame to the unit covectors. The pairings have degree $m$ and the remaining determinant power follows from simultaneous scaling. Only nonnegative powers will be needed below.

**One or three vectors.** A single gauge leg has no invariant linear form. On three gauge legs the graph tensor is invariant under every Lie algebra automorphism, so is a multiple of the antisymmetric cubic. Here is a proof of that uniqueness. Use the invariant metric to obtain an equivariant bilinear map $F$. On a Cartan subalgebra its values must be Cartan-valued by equivariance, and the Chevalley involution acts there by minus the identity. Thus $F(H,H')=0$ on Cartan elements. Apply a root generator $E_\alpha$ to this equality. For some scalar $c_\alpha$ it gives
$$
 F(H,E_\alpha)=-F(E_\alpha,H)=c_\alpha\alpha(H)E_\alpha .
$$
Applying $E_\beta$ to the first expression and comparing the two independent root functionals when $\alpha+\beta$ is a root gives $c_\alpha=c_{\alpha+\beta}=c_\beta$ and $F(E_\beta,E_\alpha)=c_\alpha[E_\beta,E_\alpha]$. Adjacent simple roots have root sum. Connectedness and successive subtraction of simple roots from positive nonsimple roots give one common number, with negative roots covered by the involution. Opposite roots satisfy the same bracket formula by acting on $F(H,E_\alpha)$, and all other pairs vanish by weight. This proves uniqueness.

Alternation against the gauge cubic now requires a symmetric dependence on its three gauge momenta. For $n\ge1$ the only possibility before that symmetry is $\Delta^{n-1}$ times a single vector-momentum pairing. With even determinant exponent, symmetrizing gives the sum of the three gauge momenta, killed by transversality. With odd exponent there is no alternating linear combination of three momenta. The one-vector sector therefore vanishes independently at each order.

**Zero vectors.** At a first possible failure, the one-vector sector is zero, so the leading operation requires ordinary gauge closure. For $n\ge2$ the ten coefficients of the ten bracket insertions are independent polynomials. Indeed take the first three of five test momenta to be the unit covectors, the fourth to have entries $x_1,x_2,x_3$, and the last to balance. Up to signs these coefficients are the $n$th powers of
$$
 1,\quad x_i,\quad 1+x_i,\quad x_i-x_j\quad(i<j\text{ in the last group}).
$$
First compare $x_i x_j^{n-1}$, then $x_i^{n-1}$, $x_i^n$, and finally the constant. Every coefficient vanishes. Hence the tensor vanishes with a bracket in a slot, and simplicity implies it vanishes identically.

**Two vectors.** At a first possible failure, the three-vector sector is zero. Fix vectors $u,v$ at momenta $k,l$ and write $s=-k-l$. The unique invariant bilinear gauge factor is $\kappa(X,Y)$. Let $g(p)$ denote its scalar coefficient at momenta $p,s-p$. Then $g(s-p)=-g(p)$. The ordinary gauge differential on three gauge inputs is the invariant cubic times $g(p)+g(q)+g(s-p-q)$. Closure gives $g(p+q)=g(p)+g(q)$, so polynomiality makes $g$ linear in $p$. But for $n\ge4$ it is divisible by $\det(k,l,p)^{n-2}$, giving zero. The cases $n=2,3$ are the two explicit tests below.

**Four vectors.** Apply the leading operation to three vectors and two gauge inputs. The three-vector gauge cochain is zero. For fixed sum of the two gauge momenta the closed response spans every vector perpendicular to that sum. Thus the four-vector cochain also vanishes.

## Initial values and direct checks

The order count rules out negative orders. At $n=0$ the pure gauge tree gives Jacobi. At $n=1$ the one-loop calibration cancels the gauge box and the closed tree. The first possible two-vector and four-vector terms are at $n=2$ and $n=3$, respectively. The [mixed calculation](mixed-check.md) gives the two remaining initial conditions. For $u,v$ at $k,l$ and gauge inputs at $p,q$, set $\Omega=u(p)v(q)-u(q)v(p)$. With the gauge metric factored out, the coefficients are
$$
 n=2:\quad (-4H^2+2\rho B H)\Omega,
 \qquad
 n=3:\quad \left(-\frac{NH^2 C_A}{6}-2\rho T H\right)u(l)v(k)\det(k,l,p).
$$
Both vanish at the stated $B,T$. This completes induction over all string orders. The direct [order-three four-open exchange computation](README.md) verifies that case separately.

There is also a direct check on **four independent vector polarizations**. Write $R$ for the polarized sum of the three trees joining two corrected sphere tensors with their scalar coefficients removed. For $n=3,4$ the two primary sphere tree and the sum of the two mixed sphere placements vanish. At $n=5$ the only additional graphs are the box of four disks on an open loop and the box of four spheres on a closed loop. At positive loop order external slots occur on different vertices by sparsity, so $d+v\ge4$ and order five requires $L=1$. Every vertex on that box has two internal slots of one species, which forces the same species throughout.

For an ordered box let $s_i$ be the sum of the incoming momenta through vertex $i$ and $x_j$ the normalized lengths. Then $y_i=s_i-\sum_j x_j s_j$. A disk with exterior vector $u_i$ contributes $-2u_i(y_{i-1})$ after removing its scalar. Contracting an ordered spherical tensor with its outgoing closed pairing gives the matrix $y_i u_i^{\mathsf T}-u_i(y_i)I_3$ in the unit frame. The closed loop uses the trace of the four matrices in order. Sum the 24 assignments with divisor $8$ and kernel magnitude $1/6$. For four affine current factors, averaging their products over the normalized simplex gives each ordered choice of corners with multiplicities $m_j$ the weight $\prod_j m_j!/840$. The [exact replay](transverse.py) checks both basis vectors in each of the four transverse planes, hence all sixteen multilinear coefficients. With colour dimension and scalar factors removed the open box is $-R/15$ and the closed box $-R/120$. Eight coefficients of $R$ are nonzero in the [receipt](transverse.json). An [independent replay](../../../../notes/reviews/2026-12-13-transverse.py) uses all 35 nodes of simplex cubature and literal alternating tensors.

To compare with the tree, contraction of the adjoint quartic on one pair gives
$$
 16a(\dim\mathfrak g+2)=\frac56 C_A^2.
$$
Indeed for dual adjoint matrices $E_i,E^i$ the Casimir is $\sum_i E_iE^i=C_A I$. Expanding $\sum_i[E_i,[E^i,X]]=C_A X$ on an adjoint matrix $X$ gives $\sum_i E_i X E^i=C_A X/2$. The symmetric trace averages two adjacent and one separated contractions. In units $NH^4$ the corrected tree has coefficient $\rho T^2/(NH^4)=C_A^2/(288a)=(\dim\mathfrak g+2)/15$, while the sphere box multiplier is $\rho^4 B^4/H^4=16$. Thus the full fifth-order coefficient is
$$
 R\left(\frac{\dim\mathfrak g+2}{15}-\frac{\dim\mathfrak g}{15}-\frac{16}{120}\right)=0.
$$

Run `python3 transverse.py` and `python3 mixed_check.py` for the independent primary tensors. The checks use NumPy and SymPy.
