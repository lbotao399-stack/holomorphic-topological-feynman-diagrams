# Dependence of the eleventh residual on the preceding choices

Compare two [strict Ward solutions](../uniform.md) through order ten at unit cubic coupling with the same [relative first four coefficients](../frame-insertion.md#one-choice-at-order-four). Their order-eleven residuals have equal value on the **frame-free repeated-root cycle** $C_2$. On the other frame-free cycle $C_3$ the argument below leaves two scalar input rows, both of normal index two. The [two-output calculation](prefix-cubic.md) removes their combined contribution as well. In particular agreement through order eight suffices for equality on the whole invertible three-space pencil open, using [vanishing of the three positive-frame coefficients](physical-eleven.md).

This presupposes solved prefixes and does not determine the common value at the repeated root.

## A simultaneous lift beginning at order five

Use the powers of $\lambda$ of [the projected equation](physical-eleven.md#projecting-the-nonlinear-frame-equation). Put $W_j=S'_j-S_j$ and write $\widehat D$ for the linearization at the midpoint $(S'+S)/2$. This midpoint solves through order nine since $W$ starts at order five. The residual difference satisfies
$$
     \widehat D\sum_{j=5}^{10}\lambda^j W_j
          =\lambda^{11}(R'_{11}-R_{11})\pmod{\lambda^{12}}.       \tag{1}
$$
Indeed the midpoint formula is exact on the quadratic bracket, and the error on every contact has at least three differences. We need the square-zero identity only through order six for (1), including changes of representatives.

Lift (1) from integrated symbols through ordinary cochains to supported cochains at $F(0)=0$ using [the grounded operator](../grounded-contact.md) and the [successive lifting argument](physical-higher.md#the-four-projected-equations). Here $T=2j-3$, principal weight is $5T$, and ordinary degree is $T+11$ for an input and $31$ for the output. The integrated lengths are at least thirteen. The [puncture formula](frame.md) gives vanishing in all input degrees except possibly $T=7$ and gives the final comparison isomorphism.

At $T=7$ the puncture in degree eighteen consists of the product of frame primitives of degrees seven and nine with the relative plane class of degree nine and weight fourteen. Its composite frame operation $\Delta_7\Delta_9$ to puncture degree two is injective. Indeed on the associated frame page in [the puncture calculation](frame.md#lifting-both-frame-classes) each of these degrees has only the indicated graded piece. The transgressions acquire the respective pure primitives under left translation by the triangle identity. Successive projection reads the product coefficient. The operation commutes with restriction from ordinary cohomology. Ordinary $H^2(E)_{35}=0$ by [the short-degree check](physical-higher.md#short-global-degrees-used-in-2). Thus $[W_5]$ has zero puncture image and lifts. This is the first input, so no primitive of an earlier equation is required at this exceptional degree.

## Removing the fifth coefficient on the two charts

Use [the fixed completed slices](physical-pencil.md#a-fixed-slice-with-only-three-supports) at the two semisimple spectra, retaining the entire traceless block or ordered spectral parameter. Count by $h$ the nonlinear odd normal modes, by $a$ the scalar linear ghost degree, and put $e=h+a$. The plane weight and degree are
$$
                   w=2(T-R),\qquad n=5+2R-e .
$$
The [degree lists](prefix-eleven.log) for $W_5$ use $R\le8$. At $R>4$ the required $h$ is larger than the number of distinct nonlinear modes of total weight at most $2R$. The remaining possibilities have $R=3$ and
$$
                       (n,w,e)=(7,8,4),\ (10,8,1).
$$

The [normal frame projection](physical-pencil.md#the-first-term-is-locally-exact) of this global supported cocycle excludes $a=1$ at $N=3$ and gives $\delta[P]=0$, hence detection by $HP$. At $e=4,a=0$ the latter needs five distinct nonlinear modes, exceeding weight six. At $e=4,a=3$ take the ambient degree-three frame operation restricted to the double-root subgroup. It detects scalar linear degree three by the nonzero restriction of the quadratic Chern polynomial. The resulting supported class has degree fifteen and weight thirty-five, so the [weight-nine normal calculation](scalar-normal.md#what-the-scalar-test-removes) kills the required degree-seven plane coefficient. At $e=1,a=0$ take the same ambient operation restricted instead to the physical plane group. It detects degree ten at weight eight by [the plane frame map](toric.md#two-consequences-of-the-moving-frame). The resulting degree-seven coefficient vanishes by the same normal calculation. Thus $W_5$ is locally exact on both completed slices.

Subtract the full $\widehat D$-boundary of a primitive there. This changes (1) only by a $Q$-boundary at order eleven. Retain all induced changes through order ten. Transfer by the [regular operator comparison](plane-transfer.md#transfer-by-regular-operators). Each positive operator has $\Delta R\ge0$ and at most $\Delta R$ differentiations on the normal coordinates by [the derivative bound](physical-eleven.md#a-bound-on-the-number-of-normal-derivatives). Thus only $R\le4$ can enter. Passing to ordinary cohomology of the classical slice leaves the following possible free representatives, with no global restriction assumed on the new inputs.
$$
\begin{array}{c|c|c|c|c}
 T & R & n & w & e\\ \hline
 9  &2&9&14&0\\
 11 &4&9&14&4\\
 11 &4&12&14&1\\
 13 &2&9&22&0\\
 15 &4&9&22&4\\
 15 &4&12&22&1\\
 17 &3&11&28&0
\end{array}
$$

## An even-letter bound

At the repeated root use the rescaled traceless coordinate of [the physical calculation](physical-eleven.md#the-degree-three-frame-component). At the distinct resonance take the linear parameter $v$ for which the adjoint action is that of $vPQ$ in the auxiliary Hamiltonian description. Count these coordinates and all $z,U,\Xi$ letters by $J$, so that the number of even normal letters is $J-e$. The classical normal differential increases both $J$ and $e$ by one. The linear ghost acts linearly on the remaining coordinates, the scalar part of the repeated block acts trivially, and the nonlinear differential is quadratic. The plane differential preserves both counts.

Split the normal differential into representatives and pairs homogeneously, and split the plane differential separately. As in [the word calculation](physical-eleven.md#the-degree-three-frame-component) every contribution from a free representative consists of positive operators separated by classical homotopies. A normal homotopy decreases $J$ and $e$ by one, so **both homotopies preserve $J-e$**. A positive operator decreases the number of even normal letters by at most its number of normal derivatives. Therefore on any such word
$$
               (J-e)_{\rm out}\ge (J-e)_{\rm in}
                                             -(R_{\rm out}-R_{\rm in}). \tag{2}
$$
All counts here apply before the final projection. The [semisimple cycle test](two-cycles.md#direct-evaluation-on-a-global-class) after planar projection needs $J=3$, $e=2$, $z=0$, namely two $U$ letters and one $\Xi$.

For the scalar inputs $e=0$, ordinary normal cohomology identifies via $H$ with that of $\ker H$ in exterior degree one. The map preserves $J$. Reduce modulo the quadratic block invariant at $N=2$ or the linear parameter at $N=3$. In exterior degree one the [rational elimination](prefix-eleven.py) gives the following pairs of source dimension and outgoing rank, using the highest-weight kernel with the nilpotent differential at the collision and the charge-zero bracket at the distinct root.
$$
\begin{array}{cc|ccc}
 N&R&J=1&J=2&J=3\\ \hline
 2&2&(0,0)&(1,1)&(0,0)\\
 2&3&(0,0)&(0,0)&(2,2)\\
 3&2&(1,1)&(3,2)&(1,1)\\
 3&3&(1,1)&(4,4)&(6,5)
\end{array}
$$
At the collision a highest weight of charge $q$ on length $\ell$ has $J=q+\ell$ after reduction by [the equivariant description](doubles.md#equivariant-coefficients-at-the-collision). Since the parameter has positive $J$, vanishing up to a given grade lifts by induction in that grade. Thus $J\ge4$ at the repeated root for both indices and $J\ge3$ at the distinct root for $R=3$. By (2) none of these can contribute. Only the two $R=2$ scalar inputs at $N=3$, in $J=2,3$, remain possible.

Finally consider the inputs at $R=4$. Throughout each such word the index is fixed. At fixed index every positive operator differentiates only the plane and, after setting $z=0$, increases plane degree by one. The ideal of $z$ is stable. One can take the contraction respecting this projection on simultaneous normal invariants. Indeed the representatives and operators may be taken equivariant, and a primitive of an invariant boundary may be averaged. On these invariants the quotient projection to $z=0$ splits by including invariant coefficients independent of $z$ as a subcomplex. Split the kernel and this subcomplex separately. Hence the $n=12$ inputs cannot return to $n=12$ after projection to $z=0$. Each surviving word has one fewer homotopy than positive operators, and each homotopy decreases plane degree by at most one.

For $n=9$ we have $J\ge e=4$ initially. Every positive operator involving normal letters at fixed index increases $J$ by at least one, since it has no normal derivatives. The other operators act on the plane alone. With $l>0$ normal-dependent operators at most $l-1$ normal homotopies can occur, because intervening pure plane operations commute with them up to sign and the normal homotopy squares to zero and kills representatives on either side. With $l=0$ no normal homotopy occurs. Hence $J\ge4$ also at the output. This excludes the last fixed-index row and proves the claim.

Run the [degree and rank checks](prefix-eleven.py) with Python 3 and compare standard output with [the transcript](prefix-eleven.log).
