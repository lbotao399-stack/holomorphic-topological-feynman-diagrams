# Joint algebraic independence of selected holomorphic scalar periods, with the external Hoffman input

## External premises and exact linear algebra

[Brown, *Motivic periods and \(\mathbb P^1\setminus\{0,1,\infty\}\)*, Theorems 1.5 and 3.1 and §3.1](https://www.ihes.fr/~brown/MotivicPeriodsandP1minus3pointsv3.pdf) provides the motivic Hoffman linear basis and the graded polynomial structure of the full ordinary motivic MZV algebra \(H\). Its polynomial generators may be chosen to include \(\zeta^\mathfrak m(2)\) and all \(\zeta^\mathfrak m(2r+1)\), by the odd-single replacement of the one-3 Lyndon generators. Here \(H\) contains the Tate generator \(\zeta^\mathfrak m(2)\); the computations do not use the unipotent quotient \(A=H/(\zeta^\mathfrak m(2))\).

We use the *numerical* \(\overline{\mathbb Q}\)-Hoffman basis from the [OpenAI preprint distributed December 11, 2026](https://github.com/openai/math/tree/main/preprints/Algebraic-independence-of-odd-zeta-values-December-11-2026), scoped precisely to the [Sutherland independently replayed challenge](https://math.mit.edu/~drew/leopoldt/#hoffmanbasis). The numerical words are linearly independent across all weights, including the empty word. The challenge uses increasing indices, so reverse a word to compare with the present strict descending convention. Brown's motivic Hoffman basis plus this external numerical statement imply that the ordinary period map \(H\otimes_{\mathbb Q}\overline{\mathbb Q}\to\mathbb C\) is an injective algebra map. This is an inference from the external theorem, not a new proof of it, not a claim of community consensus, and not a numerical fit.

The exact replay `period_external_hoffman_indecomposable_replay.py` uses all products of a Hoffman word at weight \(j\) and one at weight \(w-j\), for \(2\le j\le\lfloor w/2\rfloor\), hence the full degree-\(w\) decomposable span \(D_w=(H_+^2)_w\) under the injective period map. It shuffles the products, uses the same authenticated ordinary BBV coordinate tables as `period_external_hoffman_rank_replay.py`, and verifies both \(\operatorname{rank}(H_{\mathrm{coord}})=\#\{\text{weight-}w\text{ Hoffman words}\}\) and \(\operatorname{rank}(H_{\mathrm{coord}}+D_w+E_w)=\operatorname{rank}(H_{\mathrm{coord}})\) for **all** tested lower-weight products and appended values \(E_w\). Thus the rational calculation takes place in the full verified Hoffman-coordinate space, not an assumed numerically independent BBV basis. The following ranks are exact:

| Weight | Full decomposable rank | Appended values | Rank after |
|---:|---:|---|---:|
| 8 | 3 | \(P_{6,4}\) | 4 |
| 10 | 6 | \(\mathcal B_{1,1,0}\) | 7 |
| 11 | 7 | \(\zeta(11),\mathcal B_{1,0,1}\) | 9 |
| 12 | 10 | \(\mathcal B_{2,0,0},\mathcal B_{1,2,0}\) | 12 |
| 13 | 13 | \(\zeta(13),\mathcal B_{1,1,1}\) | 15 |

At weight 11 one can choose \(C_{11}\) rather than \(\mathcal B_{1,0,1}\). They have the same one new primitive direction after including the odd single \(\zeta(11)\), as also follows from their exact formulas (both have a nonzero \(\zeta(5,3,3)\) coefficient, all others are lower products or \(\zeta(11)\)). Separately the replay checks quotient ranks modulo **all** ordinary single-zeta polynomial monomials, using even \(\zeta(2k)\) as rational powers of \(\zeta(2)\). This is not a rational-function exclusion on its own.

## Consequence and field extension

In a positively graded polynomial algebra, homogeneous elements independent in each weight of the indecomposable quotient \(H_+/H_+^2\) can be completed to polynomial coordinates. Complete their classes to a basis in each weight. The resulting substitution is invertible by increasing weight, because a weight-\(w\) coordinate is an invertible linear combination of the original weight-\(w\) coordinates plus a polynomial in strictly lower weights. Rational rank certificates remain valid over \(\overline{\mathbb Q}\). Brown's special odd-single generators and the explicit \(\zeta(11),\zeta(13)\) checks therefore show that the six numbers
\[
 P_{6,4},\quad \mathcal B_{1,1,0},\quad \mathcal B_{1,0,1},\quad
 \mathcal B_{2,0,0},\quad \mathcal B_{1,2,0},\quad \mathcal B_{1,1,1}
\]
are jointly algebraically independent with \(\zeta(2)\) and every odd single zeta, over \(\overline{\mathbb Q}\), on the stated external numerical theorem. For any finite selection of the other elements, adjoining \(\pi\) in place of \(\zeta(2)\) gives an algebraic field extension since \(\pi^2=6\zeta(2)\). The transcendence degree is unchanged, so replacement by \(\pi\) retains independence. The infinite statement follows from the finite ones. No unresolved universal slot is included.

## Actual graph realization and pinned q4 rational reconstruction

The value \(P_{6,4}\) is the scalar period of bare \(K_{3,4}\) at \(q=2\) with all scalar indices one. The actual full-hub \(q=4\) five-star graph with lexicographic scalar index vector \((3,3,3,3,3,3,3,3,3,3,3,3,3,1,1,1,1,1)\) has exact expansion \(-C_{11}/1080\) plus a polynomial in \(P_{6,4}\) and the single zetas. Thus these are two individual actual graph periods that are jointly algebraically independent with \(\pi\) and the odd single zetas on the external theorem. The five-star graph can replace \(\mathcal B_{1,0,1}\) in the larger independent set, but cannot be appended in addition as a new direction.

The paired graph tuple and exact coefficient rows in the independently checked eleven-by-eleven q4 full-hub scalar matrix have input SHA-256 `7c2815dac89a25d33fd5c073752de9471b5dee9bec76ddd71cfa72aea303741c`. The replay `period_five_star_graph_realization_replay.py` checks the original exact determinant, computes and verifies \(M^t v=e_j\) for both \(P_{6,4}\) and \(C_{11}\), and pins the graph tuples paired with these exact rational combinations by separate output hash `5145f8ef30698b85585f016309ef71a278eebf389e83e9b2007c693dce7c5863`. Thus either constant itself is a rational combination of the eleven actual convergent graph amplitudes, not just a formal universally allowed generator.

## Third individual graph: highest weight twelve

Take bare \(K_{3,6}\) at \(q=3\), all six position triples \((2,1,1)\). Its complete weight-twelve component is \(-4\mathcal B_{2,0,0}/9009\), with everything else of weight at most eleven. The exact `period_six_star_actual_graph_top_weight_replay.py` verifies at all six ordered anchors that no weight-thirteen ordinary row occurs and that the only formal weight-twelve rows are \(4F^5Y/[3003z\bar z]\) and \(-4F^5X/[3003(z-1)(\bar z-1)]\). Both vanish under complex conjugation on the symmetric cutoff domain. The nonzero moment coefficient and the strict convergence tests are also exact. Filtered triangular substitution therefore allows this third individual graph to replace \(\mathcal B_{2,0,0}\) in the six-element independent family; its unspecified lower-weight remainder does not need to be evaluated.


### A fourth actual graph direction via a rational combination

For \(a=6,5,4\) let \(K_a\) be bare \(K_{3,6}\) at \(q=3\) with \(a\) leaves carrying \((2,1,1)\) and \(6-a\) carrying \((1,2,1)\) in position powers. All proper face inequalities are strict. Let
\[
 H_{\rm graph}=1177K_6-7072K_5+6100K_4.
\]
The same exact plane replay shows that after conjugation and hub-reflection orbit reduction the six ordinary weight-ten cells for these three graphs are proportional to one common raw cell vector, with proportionality constants \(11/90,317/17280,-1/432\). The displayed integer combination annihilates that vector and the weight-twelve \(\mathcal B_{2,0,0}\) coefficient. The ordinary weight-twelve cells vanish by conjugation as before. The complete homogeneous weight-ten part of \(H_{\rm graph}\) is therefore \(-4453\,\mathcal B_{1,1,0}/189\); there are no components of weight above eleven. This exact cancellation does not require individual evaluation of those six ordinary cells.

The weight-eleven part, whatever its ordinary coefficients, lies in the span of \(\zeta(11),C_{11}\) and products of lower weights. Such products are polynomials in the single zeta values and \(P_{6,4}\): the only non-single primitive of lower weight that can enter a product of total weight eleven is the weight-eight direction \(P_{6,4}\) (a weight-ten primitive cannot be multiplied by weight one). This follows either from Brown's graded polynomial structure or from the checked lower-product dimensions. Consequently subtracting a polynomial in the singles and the two earlier actual graph periods (the bare \(K_{3,4}\) and the full-hub \(q=4\) \(K_{3,5}\)) removes the weight-eleven part and can only modify the weight-ten part by a decomposable expression, since \(C_{11}\) is that earlier weight-eleven graph generator plus lower polynomials in those same inputs. No explicit lower-weight subtraction coefficient is needed for this existence argument.

Thus \(H_{\rm graph}\) can replace \(\mathcal B_{1,1,0}\) in the joint independent family on the external theorem. The three earlier individual actual graph periods \(P_{6,4}\), the \(q=4\) full-hub five-star graph, and \(K_6\), together with \(H_{\rm graph}\), are independent over the single-zeta/π field. It follows that **at least one** of the two individual actual graphs \(K_5,K_4\) can be adjoined to those three and retain that algebraic independence: otherwise both would be algebraic over their field and so would their displayed linear combination with \(K_6\). This rational-combination argument alone does not select an individual; the next calculation identifies both alternatives explicitly.


### Identifying the fourth individual graph

The exact `period_six_star_actual_graph_weight10_residues_replay.py` evaluates the six cells of the common weight-ten ordinary vector in both the split and unsplit single-valued Stokes reductions, with the source and ordinary tables pinned. In the order of the six raw cells in the top-weight replay, their \((\zeta(3)\zeta(7),\zeta(5)^2)\) coordinate pairs are
\[
 (-12624,-1440),\quad(-9600,-4800),\quad(9072,-10080),\quad(0,0),
 \quad(4536,-5040),\quad(9072,-10080).
\]
The common ordinary cell coefficients are \((1,-1,1/3,1/2,8/3,-4/3)\), so the complete common ordinary *value* is zero as a rational MZV expression. Hence \(K_5-\tfrac7{12}K_6\) has no weight twelve and weight-ten part exactly \(\tfrac{61}{1296}\mathcal B_{1,1,0}\). Its potential weight-eleven piece is removable by the previously described polynomial in the single zetas and the earlier actual four-/five-star graph periods, without changing that weight-ten indecomposable. Therefore \(K_5\) is an explicit fourth **individual** graph period that joins those three individual actual graphs in algebraic independence over the single-zeta/π field. Likewise \(K_4-\tfrac{29}{60}K_6\) has weight-ten part \(\tfrac{115}{2268}\mathcal B_{1,1,0}\), so \(K_4\) is an alternative choice, not a fifth simultaneous independent graph from this argument.


### Complete scalar formulas and 13-graph reconstruction

The full exact scalar evaluation of the three \(q=3\) bare six-star graphs is now known. Each row uses the previously defined \(K_a\) with \(a\) triples \((2,1,1)\). All unlisted coefficients, including rational, weight ten outside \(\mathcal B_{1,1,0}\), and weight eleven, are zero.

| Generator | \(K_6\) | \(K_5\) | \(K_4\) |
|---|---:|---:|---:|
| \(\mathcal B_{1,1,0}\) | \(-19/189\) | \(-5/432\) | \(2/945\) |
| \(\mathcal B_{2,0,0}\) | \(-4/9009\) | \(-1/3861\) | \(-29/135135\) |
| \(P_{6,4}\) | \(13567/11340\) | \(7627/90720\) | \(-731/22680\) |
| \(\zeta(3)\) | \(-1723/165\) | \(3628/1155\) | \(41/2310\) |
| \(\zeta(3)^2\) | \(120/7\) | \(0\) | \(-12/7\) |
| \(\zeta(5)\) | \(36359/2145\) | \(-97649/15015\) | \(-26953/30030\) |
| \(\zeta(7)\) | \(-9017/286\) | \(3175/1144\) | \(73279/20020\) |
| \(\zeta(9)\) | \(-135172/2079\) | \(-4493/1188\) | \(3202/2079\) |

The complete lower ordinary part was checked by evaluating every additional canonical cell independently with the split and unsplit Stokes formulas against pinned rational BBV data. The weight-ten and eleven certificates above verify the high ordinary cancellations; all six anchors checked the leading weight-twelve part of \(K_6\). An independent direct position-space quadrature uses Feynman parameters for each integer triangle, analytically integrates the parameter with an affine denominator, and integrates the remaining positive graph integrand. It gives respectively \(0.10495883107460324,\ 0.09280657238179868,\ 0.08634480775345088\), against exact-expression numerics \(0.10495883107459667,\ 0.09280657238179440,\ 0.08634480775344556\). Source and exact/independent numerical replays: `period_six_star_actual_graph_full_scalar_replay.py` and `period_six_star_actual_graph_position_quadrature.py`.

Consequently \(\mathcal B_{1,1,0}\) and \(\mathcal B_{2,0,0}\) themselves, not just their primitive directions, are rational combinations of **actual scalar graph periods**: take the eleven full-hub \(q=4\) five-star graph rows and append the \(K_6,K_5\) rows above. The appended two-by-two matrix on \((\mathcal B_{1,1,0},\mathcal B_{2,0,0})\) has determinant \(61/2918916\), so the full 13-by-13 determinant is that factor times the earlier q4 determinant. The exact reconstruction `period_q3_q4_actual_graph_realization_replay.py` verifies \(M^t v=e_j\) for \(P_{6,4},C_{11},\mathcal B_{1,1,0},\mathcal B_{2,0,0}\), outputting all rational graph coefficients. The linked graph tuples, exact original coordinates and reconstruction coefficients are pinned together by SHA-256 `7cccd1e1a4d35e5f31c9b3f7d074ad7cc55c8b3153fc97ba95126586a6fee00b`. This is a graph-only realization with no residue left unevaluated in those rows.


### Exact field generated by the actual graph batches

The rational graph reconstruction supplies more than a linear span. The field generated over \(\mathbb Q\) by the eleven q4 full-hub five-star periods is exactly
\[
 \mathbb Q(\zeta(3),\zeta(5),\zeta(7),\zeta(9),P_{6,4},C_{11}).
\]
Indeed each listed value is a rational combination of graph periods, and the other five coordinates in the exact scalar-period basis are 1 or polynomials in the four displayed single zetas. Appending the two exact q3 six-star graph periods enlarges it exactly to
\[
 \mathbb Q(\zeta(3),\zeta(5),\zeta(7),\zeta(9),P_{6,4},C_{11},
       \mathcal B_{1,1,0},\mathcal B_{2,0,0}).
\]
On the external numerical Hoffman input and the full-product rank certificates, the composita with \(\overline{\mathbb Q}\) have transcendence degrees six and eight, respectively. Their composita with the field generated by \(\overline{\mathbb Q},\pi,\zeta(3),\zeta(5),\ldots\) have relative transcendence degrees two and four, respectively. These are distinct from the numerical linear-span dimensions eleven and thirteen. They do not claim anything about transcendence degrees of unevaluated or broader diagram families.


### Complete polynomial relation ideal for these finite batches

Let \(g\) be the column of the thirteen actual scalar periods in the pinned reconstruction and \(y\) the displayed generator-coordinate column, so \(g=My\) and \(y=M^{-1}g\) exactly. Use zero-based index order
\[
 y=(1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7),\zeta(3)\zeta(5),
     P_{6,4},\zeta(9),\zeta(3)^3,\Omega_{10},C_{11},\mathcal B_{1,1,0},\mathcal B_{2,0,0}).
\]
On the same external numerical Hoffman premise, the full ideal of polynomial relations over \(\overline{\mathbb Q}\), after this invertible rational change of coordinates, is
\[
 \big(y_0-1,\ y_3-y_1^2,\ y_5-y_1y_2,\ y_8-y_1^3,\
          y_9-9y_1y_4+10y_2^2\big).
\]
The five relations come from the explicit scalar formulas. Conversely eliminating \(y_0,y_3,y_5,y_8,y_9\) leaves a polynomial ring in precisely the eight coordinates already shown jointly algebraically independent, so there are no further relations. The same five relations, omitting the last two generators, describe the first eleven graphs. Over the enlarged single-zeta/π field the constant graph coordinates (including the ordinary zeta products) are known and the remaining four generators are algebraically independent, so the ideal there is generated by the nine affine-linear equations fixing these nine known coordinates. This describes only the pinned actual batches, not the global relation ideal of Feynman periods.
