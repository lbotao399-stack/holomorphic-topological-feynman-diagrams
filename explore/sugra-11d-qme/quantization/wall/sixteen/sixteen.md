# The pure gauge term at visible order six

Use one wall and the [positive current conventions](../current.md). Let $H_0$ have sixteen gauge slots, no vector and thirty holomorphic derivatives. Denote by $Q=d_g$ the positive gauge differential, and by $\delta_X$ simultaneous scalar transport by a divergence-free vector $X$. Assume $QH_0=0$ in the actual gauge complex. At one vector, $\delta_X H_0$ is the sum of a gauge boundary from fifteen gauge slots and a polynomial in the quadratic currents with vector coefficients.

Under these hypotheses $H_0$ is a polynomial in the quadratic current $D$ modulo a positive integrated $E_8$ gauge boundary. No surjectivity statement on arbitrary sixteen-letter cohomology is needed.

## From actual colour to formal colour

Use the [quadratic shear bound](../straighten.md) for an integrated, strictly transport-invariant coefficient. For a colour partition $\lambda$ of length $q$ in the sense of total boxes, remove any corner of $\lambda^\top$ and call the result $\nu$. Put $a=(\nu_1,\ldots,\nu_4)$ padded with zeros, and $m=q-1-|a|$. At determinant power six the necessary conditions are
$$
 a_1\le6,\qquad \sum_{i=1}^4\min(2,6-a_i)\le m-1 .
$$
All applications below are to coefficients with strictly positive gauge jets.

Take the [comparison algebra](README.md#colour-map-at-sixteen) with its three Schur generators and its cyclic generators. Its image in the actual colour module at sixteen has only the $(8,4,4)$ cokernel. Project the first hypothesis to that cokernel. Both the current term and the boundary lie in the image, since the comparison is onto at fifteen and commutes with $Q$. Thus the projected sixteen-letter coefficient is strictly transport-invariant. Its shape fails the shear test, so $H_0$ lifts uniquely to the comparison algebra. Each operation here commutes with the translation quotient by splitting on the colour permutation modules.

In the comparison algebra write $K=QH_0$. The one-vector identity lifts there by injectivity at sixteen. Hence $\delta_X K=0$ there, since the current term is closed and $Q$ commutes with transport on diagonal coinvariants. At seventeen the [shape calculation](check18.py) excludes every contribution to $K$ from the three Schur generators, including their products with metrics. In the double octic only
$$
 (15,1,1),\qquad(14,2,1),\qquad(14,1,1,1)
$$
can occur, each once.

For generators other than the double octic, the restriction to formal reflection-even vector traces extends through seventeen as a chain map. Indeed each generator is given by a formal product of cyclic words, hence is invariant under simultaneous inner derivations. This kills its diagonal adjoint relations also after one further substitution. Multiplication by metrics does not mix reflection parities. The cyclic factors alone have the same nonzero triangular single-trace coefficients as at lower lengths. The only reflection-odd product that needs special care is the product of two octics. In particular once this product has been separated, faithfulness at the permitted shapes, with the one exceptional shape treated below, forces the remaining cyclic components of $K$ to vanish.

### Two octics and their first bracket

Before imposing the independent row relations, the length-seventeen space is
$$
 \operatorname{Sym}^8 V\otimes\operatorname{Sym}^7 V\otimes\Lambda^2 V ,
$$
where $V$ is the letter space. At shapes $(14,2,1)$ and $(14,1,1,1)$ the orthogonal trace products at seventeen are faithful. Indeed the first orthogonal relation is the two-column shape $(2^{17})$ on the vector slots, subsequently alternating each pair. Transposition gives shape $(17,17)$ on symmetric pairs, hence the invariants on seventeen copies of the three-dimensional spin-one representation. The three-dimensional orthogonal invariant theorem, with the odd orientation required at odd arity, leaves only three odd rows. Neither of the two displayed shapes has that form.

Consequently the projection from two octics to two cyclic pieces of degree eight descends through the independent row relations at these shapes. It is invertible before imposing these relations. At sixteen letters its only zero scalar was on $(10,6)$, by the [binary projections](README.md#products-and-two-row-projections). At seventeen the corresponding kernel before the relations has first row at most eleven by removing a box and adding a vertical two-strip. Invertibility therefore passes to the quotient at the two required shapes. No other remaining product has cyclic degrees eight and eight.

At $(15,1,1)$ use the projection to cyclic degrees ten and six **before** the independent row quotients. No other generator product contributes this pair of degrees. The [Pfaffian calculation](README.md#products-and-two-row-projections) gives a nonzero multiple of the polarization $A_5B_3$, distributing five of each original row to the ten-block and the other three of each row to the six-block. We check both copies in the prequotient, so there is no need to descend this particular map on a possible Brauer relation.

Alternate three distinct labels $x,y,z$ on the two bracket positions and one marked singleton, setting all remaining labels equal to $x$. Put the marked singleton in the same original row as the bracket, or in the other row. These are highest of the stated shape. The multiplicity in the prequotient is two by Pieri. Test the output containing the bracket on its first-bracket cyclic hook. With bracket $[b,c]$, sum $\Gamma(b,c,w)$ over the choice of a singleton $w$ in that output, evaluating all remaining singletons on $x^*$. Here $\Gamma=x^*\wedge y^*\wedge z^*$. On the other output use $x^*$ throughout. The cyclic hook test kills the adjoint relation by skewness.

Condition on assignment of the bracket to the output of degree $r=10$ or $6$. After omitting the common nonzero row factors the term $[y,z]$ gives $r-1$. The two other cyclic orders each give one precisely when the marked singleton is assigned to that same output. For a singleton in the same original row the conditional probability is $(r/2-1)/7$, and for the opposite original row it is $(r/2)/8$. Thus the matrix and determinant are
$$
 \begin{pmatrix}71/7&41/4\\39/7&23/4\end{pmatrix},
 \qquad \det=17/14 .
$$
The prequotient has two copies and its independent-row quotient has one. The missing copy is an independent-row adjoint relation. Its image under the top cyclic projection is nonzero by the determinant just computed, while its actual rotation evaluation is zero by invariance of the individual octics. It therefore spans the unique orthogonal Brauer relation at this shape. Every formal lift of the actual zero can be made zero in the free cyclic algebra by subtracting that relation in the prequotient. This does not change $K$. Now the invertible two-row test forces the adjusted prequotient component to vanish. The remaining cyclic components vanish by triangularity. The other shear-allowed shapes have no Brauer relation since none has exactly three odd rows. The shear-disallowed shapes were already zero in $K$ itself. Thus $QH_0=0$ in the comparison algebra.

## A transport lift through the relation complex

For the cyclic part the current comparison follows by the hook argument. At length sixteen only a single Schur factor can occur, possibly with cyclic factors. Resolve its diagonal adjoint coinvariants and translations as in exceptional/fifth.md, retaining other factors and their differentials. Let $A_i$ be a first jet. With $T_i$ the total translation and $\iota_z$ insertion of the suspended Lie element $z$, the corrected translation is $T_i-\iota_{A_i}$. The resolution differential is the sum of the Lie chain differential, positive jet differential and corrected translation Koszul differential. Its augmentation takes ordinary integrated coinvariants.

For clarity freeze $X$ as an even test vector. Write $Z=X^i A_i$. Extend the evolutionary variation on positive scalar jets by $\delta_X A_I=T^I Z$ for every nonempty derivative label $I$, differentiating $X$ as a spectator too. Before taking the diagonal coinvariants,
$$
 [Q,\delta_X]=\operatorname{ad}_Z,\qquad QZ=0,\qquad
 [\delta_X,T_i]=0,\qquad \delta_X A_i=T_i Z .
$$
For the first identity restore the undifferentiated gauge letter. The full gauge differential commutes with transport. Its additional inner derivation on positive letters has commutator $-\operatorname{ad}_Z$ with transport. The identities extend to Lie chains with the suspended differential convention of fifth.md. The corrected variation
$$
                  \delta_X-\iota_Z
$$
is a chain map from the zero-vector resolution to the one-vector resolution. In fact $[d_{\rm CE},\iota_Z]$ is the diagonal action and $[Q,\iota_Z]=0$. Its commutator with each corrected translation is $-\iota_{T_i Z}+\iota_{T_i Z}=0$. The insertions commute because the suspended letters are even. On the other cyclic factors the scalar variation already commutes with the differential, translations and coinvariants. The map preserves the augmentation kernel and induces ordinary transport after augmentation.

Filter that kernel by total positive gauge letter count. The differential preserving that count computes ordinary translation homology and Lie homology at fixed colour as in [the current proof](../current.md). Positive translation homology is absent at weight thirty, and at weight thirty-five for the one-vector test. Since the free Lie algebra has homological dimension one, the only remaining term in the kernel is the ordinary integrated action kernel in Lie chain degree one. The [action proof through seventeen](action.md) shows its first possible gauge count is eighteen. Accordingly the connecting obstruction of a sixteen-letter closed cochain lies in degree seventeen and injects into this eighteen-letter term. All later columns have total degree at least eighteen. There is no incoming first-page term of lower degree.

The one-vector identity gives zero transport of the cohomology class in each Schur sector, since its current part has no such factor. Naturality of the connecting homomorphism under the corrected variation implies zero transport of its connecting obstruction. At the leading eighteen-letter term the insertion adds one letter and disappears. Hence the corresponding integrated action-kernel coefficient is **strictly** invariant under ordinary scalar transport. This last statement is at cochain level because there is no incoming term. No assumption of strict invariance of the original sixteen-letter representative entered.

At eighteen letters any other positive cyclic factor would leave fewer than eighteen on the action kernel and was already excluded. For a Schur type $\lambda$, the remaining action domain has character $p_1 s_\lambda[L]$, where $p_1$ marks the distinguished letter. Imposing the quadratic shear bound on these domains leaves the following cases.

| Schur sector | Surviving colour shapes | Independent columns |
|---|---:|---:|
| $(6,6)$ | 4 | 70 |
| $(10,4)$ | 10 | 53 |
| $(5,5,5)$ | 0 | 0 |

The [shape calculation](check18.py) checks the exact multiplicities. The [action test](action18.cpp) uses the [fixed columns](action18.txt) and the same evaluation method as the ten-letter test in action.md. All 123 columns increase the rank modulo 1009. The action kernel therefore contains no permitted leading coefficient. This proves that the connecting obstruction vanishes.

Finally the resolved Schur complex itself has zero degree-sixteen cohomology. The abelian first-jet projection kills $(6,6)$ and $(10,4)$. The sole $(5,5,5)$ factor gives the determinant cube in degree fifteen after the corrected translations, with no degree-one cyclic factor available. Thus every closed Schur contribution in the present sixteen-letter problem is a boundary. The cyclic part reduces to the quadratic current as claimed.
