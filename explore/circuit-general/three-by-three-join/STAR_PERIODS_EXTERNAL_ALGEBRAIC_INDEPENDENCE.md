# Algebraic independence of selected graph periods and universal moments, using the external numerical Hoffman theorem

## Exact external premises

[Brown, *Motivic periods and \(\mathbb P^1\setminus\{0,1,\infty\}\)*, Theorems 1.5 and 3.1 and §3.1](https://www.ihes.fr/~brown/MotivicPeriodsandP1minus3pointsv3.pdf) gives the motivic Hoffman linear basis and the positively graded polynomial structure of the **full** ordinary motivic MZV algebra \(H\). Its homogeneous generators can be chosen to include \(\zeta^\mathfrak m(2)\) and every \(\zeta^\mathfrak m(2r+1)\), by the stated replacement of one-3 Lyndon generators with odd motivic single zetas. Here \(H\) includes the Tate generator \(\zeta^\mathfrak m(2)\); we do not work in the unipotent quotient \(A=H/(\zeta^\mathfrak m(2))\), and products involving the weight-two generator are retained throughout.

We use the *numerical* \(\overline{\mathbb Q}\)-Hoffman basis from the [OpenAI preprint distributed December 11, 2026](https://github.com/openai/math/tree/main/preprints/Algebraic-independence-of-odd-zeta-values-December-11-2026), scoped to the actual [Sutherland independently replayed challenge](https://math.mit.edu/~drew/leopoldt/#hoffmanbasis). Its exact basis statement is linearly independent across all weights in the numerical ordinary MZV algebra, including the empty word. The challenge convention is increasing indices, hence reverse tuples to compare with the present strict descending convention. Since the motivic Hoffman words are a basis of \(H\), and their numerical images are linearly independent over \(\overline{\mathbb Q}\) by the external theorem, the ordinary period map \(H\otimes_{\mathbb Q}\overline{\mathbb Q}\to\mathbb C\) is an injective algebra map. This inference uses the external numerical theorem essentially; it is not an independent proof of that theorem, a statement about community consensus, or a numerical relation search.

## Exact indecomposable rank computations

At each weight \(w\), take *all* products of a descending ordinary Hoffman word in weight \(j\) and another in weight \(w-j\), \(2\le j\le\lfloor w/2\rfloor\). Brown's basis and the injective period map imply these span the image of the full decomposable part \((H_+^2)_w\); no restriction to products of single zeta values is made. Shuffle the products, convert through the authenticated ordinary BBV tables, and perform exact rational elimination. The first columns of the following rank tests are the full decomposable spans, not depth truncations:

| Weight | Rank before | Appended ordinary values | Rank after |
|---:|---:|---|---:|
| 8 | 3 | \(P_{6,4}\) | 4 |
| 10 | 6 | \(\mathcal B_{1,1,0}\) | 7 |
| 11 | 7 | **\(\zeta(11)\)** and \(\mathcal B_{1,0,1}\) | 9 |
| 12 | 10 | \(\mathcal B_{2,0,0}\) and \(\mathcal B_{1,2,0}\) | 12 |
| 13 | 13 | **\(\zeta(13)\)** and \(\mathcal B_{1,1,1}\) | 15 |

At weight 11 one can use \(C_{11}\) instead of \(\mathcal B_{1,0,1}\). Both have a nonzero \(\zeta(5,3,3)\) coefficient and differ modulo decomposables only by the two directions \(\zeta(11)\), \(\zeta(5,3,3)\); consequently they are alternatives, not two extra independent generators when \(\zeta(11)\) is retained. This and the displayed rank certificates are in `period_external_hoffman_indecomposable_replay.py`, using the pinned tables and exact expressions from `period_external_hoffman_rank_replay.py`. The same replay checks the less strong polynomial-single-zeta exclusions separately: it appends each specified nested direction to *every* same-weight monomial in ordinary single zetas, including even ones via \(\zeta(2)\). It does not infer absence of rational-function expressions merely from a polynomial-span test.

The calculation may operate on ordinary BBV monomial coordinates without assuming that the table symbols are numerically independent: table identities are exact, all target formal coordinates can be expressed in the numerical Hoffman basis, and the independently checked external theorem gives their actual rank. Thus the established ranks transfer back to the ordinary motivic quotient by injectivity, rather than relying on a motivic lift of each BBV reduction individually.

## Passing from indecomposables to algebraic independence

If a positively graded polynomial algebra has homogeneous elements whose classes in the indecomposable quotient \(H_+/H_+^2\) are linearly independent at each weight, extend their classes at each weight to a basis by adding suitable homogeneous original generators. At fixed weight, the corresponding substitution sends weight-\(w\) polynomial generators to an invertible linear combination of the same-weight generators plus a polynomial in strictly smaller weights. Solving in increasing weight constructs an inverse, so the chosen elements are part of a homogeneous polynomial coordinate system. This argument applies to each finite subset; scalar extension to \(\overline{\mathbb Q}\) preserves all rational ranks.

Use the motivic generators \(\zeta^\mathfrak m(2)\), all motivic odd single zetas, and the selected moments. The bold entries in the rank table are essential, because those two weights already contain a chosen odd single zeta generator. The computed ranks imply that
\[
 P_{6,4},\quad \mathcal B_{1,1,0},\quad \mathcal B_{1,0,1},\quad
 \mathcal B_{2,0,0},\quad\mathcal B_{1,2,0},\quad\mathcal B_{1,1,1}
\]
are jointly algebraically independent over \(\overline{\mathbb Q}\) with all numerical odd single zetas and with \(\zeta(2)\), on the stated external theorem. To replace \(\zeta(2)\) by \(\pi\), for any finite selection of the other numbers let \(K=\overline{\mathbb Q}(\zeta(2),\text{selection})\) and \(L=\overline{\mathbb Q}(\pi,\text{selection})\). Since \(\pi^2=6\zeta(2)\), \(K\subseteq L\) and \(L/K\) is algebraic. They have equal transcendence degree over \(\overline{\mathbb Q}\), so the replacement retains algebraic independence. This handles the full infinite family because algebraic independence is checked on finite subsets.

## Actual graph realization

The value \(P_{6,4}\) is the scalar period of bare \(K_{3,4}\) at \(q=2\) with all scalar indices one. Let \(G\) be the actual \(q=4\) five-star graph with all three hub-only edges and the lexicographic index tuple \((3,3,3,3,3,3,3,3,3,3,3,3,3,1,1,1,1,1)\). Its already certified diagram formula contains \(-C_{11}/1080\) plus lower-weight terms that are polynomials in \(P_{6,4}\) and the single zetas. Therefore *these two individual graph periods* \(P_{6,4}\) and \(G\) are algebraically independent together with \(\pi\) and all odd zeta values under the same external premise, by the same triangular argument. More generally \(G\) can replace \(\mathcal B_{1,0,1}\) in the larger independent set; they should not both be appended.

For an explicit graph-only linear realization, `period_five_star_graph_realization_replay.py` uses the exact eleven-by-eleven q4 full-hub scalar matrix already independently checked by `period_five_stars_weight11_replay.py --rank`. If \(M\) has rows the actual graph periods in the displayed eleven generators, the coefficient vector \((M^t)^{-1}e_j\) reconstructs the \(j\)-th generator as a rational combination of those eleven convergent graph periods. The replay outputs the exact coefficients for both \(P_{6,4}\) and \(C_{11}\), checks \(M^tv=e_j\), and pins the actual input graph tuples and output coefficients by SHA-256 `5145f8ef30698b85585f016309ef71a278eebf389e83e9b2007c693dce7c5863`. The higher universal slots are not asserted to be isolated by themselves from actual graph periods whose ordinary residues remain unevaluated.


### Further individual graph realization at weight twelve

Take bare \(K_{3,6}\) at \(q=3\), with all six ordered position-power triples equal to \((2,1,1)\), hence scalar indices \((1,2,2)\) at each leaf and the standard Gamma normalization. Its highest ordinary homogeneous weight is 12 and its complete weight-twelve component is
\[
 -\frac4{9009}\mathcal B_{2,0,0}.
\]
Indeed the full rational plane reduction gives no weight-thirteen ordinary rows and exactly two formal weight-twelve rows: \(F^5Y/(z\bar z)\) with coefficient \(4/3003\), and \(F^5X/((z-1)(\bar z-1))\) with coefficient \(-4/3003\). Both vanish by complex conjugation on the symmetric strip/disk cutoff: \(F\) changes sign, the real logarithms and same-hub denominators are fixed, and the area measure is invariant. The universal weight-twelve coefficient is \(-4/9009\), while the other universal contributions and remaining ordinary residues have weights at most eleven. This statement and all six ordered anchors are exactly checked by `period_six_star_actual_graph_top_weight_replay.py`. No complete evaluation of the graph's lower-weight part is required.

This is a filtered triangular substitution: a nonhomogeneous graph period with highest weight a nonzero multiple of one of the selected degree-twelve generator directions, and only lower-weight corrections, can replace that homogeneous value in the polynomial-coordinate argument. Thus this individual actual \(K_{3,6}\) graph can replace \(\mathcal B_{2,0,0}\) in the six-moment independent family. In particular the three actual graph periods \(P_{6,4}\) (bare \(K_{3,4}\)), the full-hub \(q=4\) \(K_{3,5}\) witness, and this \(q=3\) bare \(K_{3,6}\) witness are jointly independent with \(\pi\) and all odd zetas on the same external theorem.

The strengthened full-product rank replay verifies at every tested weight not only the selected moment coordinates but \(\operatorname{rank}(H_{\rm coord})=\#\{\text{Hoffman words}\}\) and \(\operatorname{rank}(H_{\rm coord}+D+E)=\operatorname{rank}(H_{\rm coord})\), where \(D\) lists **every** lower-weight Hoffman product and \(E\) the selected inputs. The q4 eleven-graph realization also pins the full paired list of graph tuples and original exact coefficient rows before inversion (input matrix SHA-256 `7c2815dac89a25d33fd5c073752de9471b5dee9bec76ddd71cfa72aea303741c`, with the earlier exact determinant checked independently of the output-combination hash).
