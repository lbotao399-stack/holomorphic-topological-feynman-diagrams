# Products of two spinor bilinears at a root

Use $Q=[\Psi,\Psi]/2$ and $F=\partial A$ as in the [actual source](five-source.md). Consider the two odd forms
$$
                [Q,F,F,F]_4,\qquad [Q,F,F,F,F,F]_6 .
$$
Each is gauge closed with abelian spinors. Its transport is the Lie derivative on the whole form. In particular arbitrary jets of the **whole** form can be taken. The source uses products of two triples or one triple and one quintuple. In the [two lists of types](source-types.md#sections-and-currents), the products with positive relative order account for exactly the physical torsion on sections.

## The pair frame

Pair spinor slots $1,2$ and $3,4$. In the orthogonal four-space of Clifford axes, take the annihilating plane spanned by $e_1+\mathrm i e_2,e_3+\mathrm i e_4$. The traceless operator acting by opposite signs on the two pairs preserves this plane. It therefore represents the corresponding root of the [creation coefficient](axis-local.md#choosing-a-frame). At that point the two creation species correspond to the two pairs. The active symmetric singleton is mixed and the perpendicular plane is spanned by species $11$ and $22$.

To check the bilinear use symmetric Euclidean Clifford matrices $\gamma_i$ in dimension sixteen, with chirality $\chi$. On the two graded copies the vacuum equation for its matrix is
$$
 \gamma_i(1+\mathrm i\chi)+\mathrm i\chi(1+\mathrm i\chi)\gamma_i=0 .
$$
It follows from $\chi^2=1$ and anticommutation. Thus the restriction of this vacuum to two positives is the spin metric times $1+\mathrm i$. Acting by a skew generator on one spinor gives a pure two-creation word, since a skew contraction has no scalar part. Equivalently the two creators on the vacuum give the antisymmetric two-gamma product times the vacuum with the common ladder factor. The second pair obeys the same equation, since its first two factors contribute only the invertible preceding parity operator. On four positives the vacuum multiplier is $(1+\mathrm i)^2=2\mathrm i$.

Under the invariant pairing, contracting a skew matrix with $Q$ is its spin action between the two spinors with the prescribed bracket coefficient. A symmetrized product of three or five skew first jets is skew. Hence a product of the two marked traces is realized by one such word of species $11$ and one of species $22$. Fix its scalar by evaluating the two bilinear identities on the positive components, with the original trace factors. No scalar is changed in the source. The vacuum on four negatives has a different phase and is not used to identify the ungraded paired trace in the hexagon.

## A simple pole

Consider the [shifted derived sections](bundle.md#the-bundle-of-formal-coefficients) on a root chart of coordinate $t$ and the complement of the root. Use the eigenline frame in which the active operator on first jets is $H_i-2tX_i$. Here $H_i$ extends an endpoint and $X_i$ creates the mixed singleton. In the fiber at $t=0$ take the two words just described, including the entire momentum of each pair with its skew letters. Multiply by any polynomial in the momenta of the two products, with arbitrary old current jets as spectators. Denote this coefficient in the frame by $B$ and extend it constantly in $t$.

The fiber gauge differential kills $B$ before evaluation. In fact the sum of the two actions on either spinor pair is ordinary skew substitution on its creation species, preserving the vacuum. This cancels the commutator on the word. Higher derivatives act on the entire invariant product by the product rule. This verification uses only substitution on a path. It holds also in the free module. Only the pair sums occur on the spinors. The four-spinor translation differences therefore have only the active axis and simultaneous diagonal components.

With the complement first, take the overlap coefficient and the local gauge correction on the second chart to be
$$
               B\,\frac{dt}{t},\qquad
               (d_g^{\rm spin} B)\,\frac{dt}{t}.
$$
The correction is regular by the fiber equation. The Čech differential on the two local components takes their difference in the indicated order, and the gauge differential has sign minus in Čech degree one. Thus these two components are a cocycle. Under evaluation to the constant complex with canonical twist take the residue of the overlap component. Regular sections on the root chart have zero residue there, and regular sections on its complement have zero residue by the residue theorem. This chain map evaluates $B$ at the root. It is the same canonical trace as in the bundle comparison.

Modulo derivatives of the old current factors let $P$ be the signed difference of the pair momenta as in the [one-axis calculation](axis-local.md). In the two **whole** pair momenta the added open skew momenta give higher jets on the open words, killed by the exterior projection. By parts the sum of the whole momenta acts on the other inputs. At fixed leading Lie weight, derivatives on a vector would use a preceding weight. Extra derivatives on old currents strictly lower the open spatial degree. Thus at the leading order of the pair difference, say $m>0$, the correction in the projected single-axis complex is the action
$$
                      -2X_i\cdot\partial_P
$$
on the two frozen words times the degree-$m$ polynomial. Here the dot pairs the fresh first derivative with momentum differentiation. Indeed the one-end part on each perpendicular word is zero after exterior projection. The only change in the active action from $t=0$ is its $-2t$ creation coefficient. A higher Taylor action creates a higher jet and disappears. Choosing the paired momentum with its orientation as in that action fixes the sign. The derivative acts injectively on positive homogeneous polynomials. By [the quotient with no empty places](root-torsion.md#filling-the-empty-factors) this is precisely the connecting isomorphism onto the torsion with two frozen words and $\ell=m-1$. At $m=0$ the correction vanishes.

## The physical projection

The determinant-one signed permutations have order $192$ and act transitively on the six roots. The stabilizer of this plane has order $32$. It is generated by the two quarter turns in the paired planes and the exchange $(13)(24)$. Indeed a signed permutation preserving the plane must preserve the two coordinate pairs or exchange them, and within a pair it must preserve the complex structure.

On the simple residue the differential $dt$ cancels the character of $t$. On the vacuum the character of the two-dimensional plane is a determinant to power $-8$ in the creation convention, trivial on the stabilizer. This follows also by multiplying the sixteen Clifford half-angle factors for a quarter turn. A quarter turn in the first plane acts by $-1$ on a species-$11$ word and $+1$ on a species-$22$ word. It fixes the pair momenta. The physical sign is $-1$ for each quarter turn. Thus there must be one word of each species. Exchanging planes sends $P$ to $-P$ and interchanges two odd factors. The required sign of this permutation is positive. The coefficient therefore has exchange parity $(-1)^{m+1}$. For two equal lengths this gives the symmetric square at odd $m$ and the exterior square at even $m$. For distinct lengths it determines one ordering from the other.

These are exactly the relations obtained from integration by parts and exchanging the two odd products at the leading relative order. Projecting from this root to the physical component averages over the other roots as well. The components are supported at distinct points, and the projection on the initial component is the stabilizer projection times $1/6$. Thus it has no further kernel. Equivalently one can polarize the four slots and then alternate before setting the external ghosts equal. The [signed permutation lift](saturation.md#alternation) gives the same projection on four positives.

The section of the residue class is supported at its specified root, since it has only the local correction there. The argument applies with the full jets of the old currents by the [local filtration](axis-local.md#the-local-subcomplex). Descending in open spatial degree is triangular. It gives independent lifts of the indicated torsion in the comparison, and exhausts the physical section term on the first list, where there is no torsion-free contribution. The possible zero-order products require a separate test in sheaf degree one.
