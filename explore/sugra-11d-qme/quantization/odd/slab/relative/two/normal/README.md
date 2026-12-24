# Exactness at relative degree two on all polarizations

Use the [degree-two symbol](../) with equal potentials, evaluated on the square of $k\wedge u$. Let $b_h$ be the strict vector bracket out of $h$ slots. At eight slots the [character calculation](../../dimensions.py) gives dimension $2972197$. The two ranks satisfy
$$
 \operatorname{rank} b_7\ge359727,\qquad
 \operatorname{rank} b_8\ge2612470,\qquad
 2972197-359727-2612470=0 .
$$
Since $b_8 b_7=0$, every closed symbol is a boundary. Polarization restores the bilinear symbol. This includes the coefficients vanishing on the [common three-plane](../planes/).

## Polynomial columns

Use the volume frame $(e_i)^a$ with dual $(e^i)_a$ and set $k=e^4,u=e^5$. The three-vector dual to $k\wedge u$ is $e_1\wedge e_2\wedge e_3$. Take two determinants of five momentum rows and two exterior products each starting with this fixed three-vector. Take $p$ further exterior products each starting with three distinct polarization slots. Append a fourth vector to $q$ products and a fifth to $r$ of those. Each polarization is used once, pairing any unused vector with one momentum. Contract each exterior product with as many momentum rows as its length. Thus the list of momentum determinants, including the first two, has
$$
   2+r\text{ of size five},\qquad q-r\text{ of size four},
     \qquad 2+p-q\text{ of size three}.
$$
Before specializing $k,u$, the two fixed factors use the inverse volume twice. The two full determinants use it twice more. These are unrestricted polynomial symbols of determinant order four. In each slot use the prescribed momentum order $a_i+1$, where $a_i$ is the excess, and alternate the vector slots, keeping those orders. The excesses add to sixteen.

Label a test by $100r+10p+q$. Use $p,q,r$ polarizations along $e_3,e_4,e_5$ respectively, corrected by a horizontal vector in the first two directions to impose transversality. At momentum $l$ the other polarizations are $(-l_2,l_1,0,0,0)$, with $(l_1,l_2)\ne(0,0)$. The successive minimum numbers of slots outside the first four, three and two directions in a nonzero column are
$$
                     r,\qquad q+r,\qquad p+q+r .
$$
For a fixed three-vector the extra slots must be outside the first three directions, and for a product of vector slots each suffix bound follows by exterior degree. On a bracket test the fused polarization lies in the span of its two inputs. Order the tests by increasing $(r,q+r,p+q+r)$. Later columns therefore vanish on every earlier test. In particular the tests entirely on the three-plane come first, including their three-mark tests.

Within a sector assign to the last transverse role of each product its largest available excess, the next largest to the preceding transverse role and so on. The [trial construction](../planes/core.hpp) orders them this way. At each of the three suffixes of transverse directions the ordered list of test excesses cannot exceed the assigned list term by term after sorting. For equality in the three sums the multisets must coincide, since each suffix in each product must realize its maximum. Fusing a horizontal and a transverse slot adds the horizontal excess to the transverse excess on the source. Thus use decreasing total transverse excess, then decreasing excess outside the first three and then outside the first four directions. At equal totals distinct transverse lists do not interact. A column can be deferred until the first allowed fusion by the [same ordering](../planes/maps.hpp).

With slots numbered from zero, insert for $i<j$ the first slot
$$
    \big(z l_i+l_j,\ l_j(X_i)X_j-z l_i(X_j)X_i\big)
$$
with sign $(-1)^{i+j}$. Restore the profile order with the sign of its permutation and extract $z^{a_i+1}$ by the [root calculation](../planes/#bracket-evaluations) modulo seventeen. At the minimum counts, two transverse slots cannot fuse. Two horizontal slots give the horizontal vector at the fused momentum times the determinant of their first two momentum entries. A horizontal and a transverse slot give this same factor on the transverse component. Permutations inside each exterior product have the two cancelling signs from the determinant and the ghost alternation.

In the [two coupled tests](crossing.hpp) the source has one fourth-direction mark, at most one fifth-direction mark and no third-direction mark. The target adds one third-direction mark. For the fourth-direction role sum over the surviving fourth-direction components. Keep the full polarization in remaining pairings, with both terms of the fused vector. The [literal computation](../planes/literal.hpp) expands all determinants and all permitted permutations, with all sixteen units for coefficient extraction. It agrees in [6066 comparisons](diagonal.log), including 1129 nonzero values, and [262 crossing comparisons](trial.log), including 237 nonzero values.

## Rank increments

The [schedule](branch.table) and its [character computation](branch.cpp) prescribe trial sizes. Only the total dimension from the independent character calculation is required. In particular the outgoing test at $111$ uses $301966$ columns, one fewer than the allocation. The final ranks concern the full bracket, without a spanning assumption on the trial columns.

| Sector | Allocation at eight slots | Incoming | Outgoing increment |
|---|---:|---:|---:|
| [Three-plane](../planes/) | 155542 | 32166 | 123376 |
| [001](base1.log) | 156870 | 39205 | 117631 |
| [011 with 001](joint11.log) | 473226 | 77046 | 396214 |
| [021](o21.log) | 142482 | 7777 | 134705 |
| [002](o2.log) | 209783 | 37120 | 172663 |
| [012](o12.log) | 504574 | 51390 | 453184 |
| [022](o22.log) | 49675 | 0 | 49675 |
| [013](o13.log) | 68628 | 3449 | 65179 |
| [101](base101.log) | 160106 | 28166 | 131938 |
| [111](o111.log) | 301967 | 29127 | 272840 |
| [111 with 101](fixed111.log) | | | 2 |
| [121](o121.log) | 27073 | 0 | 27073 |
| [102](o102.log) | 265809 | 31128 | 234681 |
| [112](o112.log) | 352815 | 18635 | 334180 |
| [113](o113.log) | 27856 | 524 | 27332 |
| [202](o202.log) | 45555 | 3349 | 42206 |
| [212](o212.log) | 28810 | 645 | 28165 |
| [213](o213.log) | 1426 | 0 | 1426 |
| Total | 2972197 | 359727 | 2612470 |

For every successive block use the [kernel restriction inequality](../planes/#joint-ranks). The incoming probes and outgoing probes are independent. The incoming ranks guide the allocation of later samples. They enter the rank sum only once.

* At $001$ the [retained kernel](joint.cpp) has 58 rows. Carry them into $011$ and compute the [joint rank](stream.hpp). The gain against the two allocations is
$$
 156870-39205-117631=34=77046+396214-473226 .
$$
In particular $396214$ is an increment on the earlier kernel and the new columns together.
* At $101$ retain 26 kernel rows. In $111$ restrict to probes of total transverse excess at least ten. The [matching calculation](match.cpp) takes exactly the first two blocks of the ordinary calculation with the same generator state. The $883+7417=8300$ columns exhaust all trials at excess eleven and ten. Every later column vanishes on these probes. On the same 4562 rows the rank of these columns is 4291 and the rank after adjoining the retained rows from $101$ is 4293. On the union with the ordinary probes the quotient by the ordinary image surjects onto its restriction to these rows. Hence the additional two ranks hold even after including all later $111$ columns. They supply $160106-28166-131938=2$.

The [integer bounds and lifting argument](../planes/#joint-ranks) apply unchanged. Each tested rank is a lower bound over the rationals by a minor. The modular kernels enter only in these bounds. To obtain a primitive, split the rational map $b_7$ on its image by independent columns, then extend scalars to the coefficient field. No momentum is inverted.

## Returning to the interaction

Take the closed quadratic coefficient after [relative degree three](../../three/#one-primitive-and-its-lower-terms). Solve the degree-two symbol by the rank identity above. If the three-plane primitive has already been subtracted, apply the same identity to the remainder. For the seven-vector primitive $f$ with $f(k;u,v)=f^{be}(k)u_bv_e$, use the two field strengths $F,G$ as in the [two-momentum lift](../../four/lift.md) and subtract the differential of
$$
                  -\frac16 F_{ab}G_{ce}
                      \frac{\partial^2 f^{be}}{\partial k_a\partial k_c}.
$$
All sums in its transport correction (3) are empty. The resulting degree is at most one. The [marked-vector calculation](../../marked/bracket/) now applies to the changed coefficient. The [scalar generator](../../marked/connecting.md#return-to-the-physical-coefficient) must be included in the simultaneous change.

Run `python3 -IB replay.py` with SymPy, C++20 and Accelerate or CBLAS. The [driver](replay.py) rebuilds the tables, direct comparisons and ranks. Use `--check` for transcript arithmetic or `--part` with `tables`, `literal`, `incoming`, `outgoing` or `joint` to rebuild one part.
