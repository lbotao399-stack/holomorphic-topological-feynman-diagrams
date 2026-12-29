# Feynman diagrams of holomorphic and topological field theories

An archive of exact Feynman-diagram calculations in holomorphic–topological field theories on spacetime $\mathbb C^H\times\mathbb R^T$. It holds the kernel formula, the methods that evaluate it (reduction moves, sourced circuits, periods), and their applications to twisted supersymmetric theories in dimensions 1 to 11, twisted holography, brane complexes and line defects. Each result comes with the script and the log that check it.

## Start here

| to | open |
|---|---|
| compare the results by physical importance | [Ranked results](subject/RESULTS.md) · [Searchable index](subject/ranked_results.tsv) · [Physics problems and individual scores](subject/PHYSICS_PROBLEMS.md) |
| read the revised paper | [Full 24-section manuscript](papers/core/improved/main.pdf) (150 pages) · [Changes in blue](papers/core/improved/deliverables/00_HT_Feynman_Core_Improved_Blue.pdf) · [Chapters and sources](papers/core/improved/) · [Writing audit](papers/core/improved/review/) |
| read the original core edition | [Exact Feynman diagrams of twisted supersymmetric theories, core version](papers/core/main.pdf) (102 pages): core contribution and physical results; computational steps link to the full version and to the repository |
| read the complete text | [Exact Feynman diagrams of twisted supersymmetric theories, full version](papers/unified/main.pdf) (314 pages): every result with its calculation |
| look up a result | [`catalogue/results.tsv`](catalogue/results.tsv): 311 records with statement, scope, status and page |
| browse by spacetime dimension | [`catalogue/by-dimension.md`](catalogue/by-dimension.md) |
| browse by method | [`catalogue/by-method.md`](catalogue/by-method.md) |
| compute a quantum correction to a vanishing product | [Massless electrodynamics](subject/physics/chiral/), [matter contacts at any order](subject/physics/chiral/products.md), [absolute anomaly](subject/physics/chiral/triangle.md) |
| test the rank-two black-hole tower | [Two-loop lifts in undeformed $\mathcal N=4$](subject/physics/bps/tower/second.md), [one-loop lifting at every excitation](subject/physics/bps/tower/), [seven-coefficient test](subject/physics/bps/tower/ward.md), [all flavours at high spin](subject/physics/bps/tower/band.md) |
| compute the M5 anomaly and tensor exchange | [Two protected tests](subject/physics/m5/), [supergravity levels](subject/physics/m5/tower.md), [ADE charges](subject/physics/m5/branch.md), [local transfer](subject/physics/m5/M5_TRANSFER.md), [line current](subject/physics/m5/M5_LINE.md), [replay](subject/physics/m5/replay.sh) |
| derive the M2 charges on an M5 stack | [Integral sources](subject/physics/m5/M2_CHARGE.md), [ordered screenings](subject/physics/m5/screening.md), [fractional product](subject/physics/m5/fractional.md), [opposite weights](subject/physics/m5/resonance.md), [cubic current](subject/physics/m5/spin3.md) |
| compute a chain of adjacent M2 endpoints | [Compact contours](subject/physics/m5/PERIOD.md), [local residue](subject/physics/m5/chain.md), [integer powers](subject/physics/m5/INTEGER.md), [quartic relation](subject/physics/m5/radical.md), [rank exchange](subject/physics/m5/rank.md) |
| recover M5 ground charges from oriented M2 segments | [Zero modes](subject/physics/m5/zhu.md), [common divisors](subject/physics/m5/common.md), [integer source spectrum](subject/physics/m5/segments.md) |
| solve the exceptional gauge and gravity equation through [order five](explore/type-i/exceptional/order5.md) | [Two $E_8$ factors](explore/type-i/exceptional/), [eight-gauge colour tensors](explore/type-i/exceptional/eight.md), [three-trivector interaction](explore/type-i/exceptional/tree.md), [bulk coupling from two mixed hexagons](explore/type-i/exceptional/measure.md), [closed descendants](explore/type-i/exceptional/descendants.md) |
| choose exceptional disk traces through order five | [Simultaneous criterion](explore/type-i/exceptional/higher/), [smallest representations](explore/type-i/exceptional/higher/trace.md), [all primitive Fourier series](explore/type-i/exceptional/higher/series.md) |
| test an exceptional descendant coupling | [Third-order obstruction](explore/type-i/exceptional/octic/), [ten gauge waves](explore/type-i/exceptional/octic/waves.md), [heterotic index colours](explore/type-i/exceptional/octic/index.md) |
| solve the type I local equation at every order for $SO(2^d)$ in odd complex dimension $d\ge3$ | [Skew traces and annulus](explore/type-i/orthogonal/), [closed descendants](explore/type-i/orthogonal/descendants.md), [five fixed gauge coefficients](explore/type-i/orthogonal/disks.log) |
| test the type I gravitational anomaly | [Open and closed hexagons](explore/type-i/gravity/), [six-field gauge classification](explore/type-i/gravity/classification.md), [D9 and O9 charges](explore/type-i/gravity/charge.md), [heterotic bracket](explore/type-i/gravity/wick.md) |
| compare the two heterotic strings using the hexagons | [Fourier coefficients at every level](explore/type-i/heterotic/), [direct charge sums](explore/type-i/heterotic/moments.log), [spinor chirality](explore/type-i/heterotic/spin.md) |
| compactify the exceptional pair on K3 and a torus | [Instanton transfer](explore/type-i/heterotic/compact.md), [primitive gauge moments](explore/type-i/heterotic/primitive.md), [one-loop thresholds](explore/type-i/heterotic/threshold.md) |
| reduce the wall diagrams to six dimensions | [K3 spectrum](explore/sugra-11d-qme/walls/k3.md), [rank-$Q$ E-strings](explore/sugra-11d-qme/walls/estring.md), [five-dimensional weights](explore/sugra-11d-qme/walls/usp.md), [four-gons and tensor exchanges](explore/sugra-11d-qme/walls/ewheel.md) |
| recover the heterotic string from interval segments | [integral charges](explore/sugra-11d-qme/walls/lattice.md), [worldsheet diagrams](explore/sugra-11d-qme/walls/worldsheet.md) |
| propagate two $E_8$ wall currents through eleven dimensions | [Hořava–Witten inflow](explore/sugra-11d-qme/walls/), [heterotic couplings](explore/sugra-11d-qme/walls/slab.md), [seventeen-trivector cutoff](explore/sugra-11d-qme/walls/chains.md), [six-gauge Ward identity](explore/sugra-11d-qme/walls/ward.md) |
| test the eleven-dimensional anomaly at the origin | [Calibrated two-loop cancellation](explore/sugra-11d-qme/curvature-coupling/third-order/comparison.md), [full degree series](explore/sugra-11d-qme/curvature-coupling/third-order/uniqueness/), [fourth-order equation](explore/sugra-11d-qme/curvature-coupling/fourth-order/), [fourth-order quantization at the origin](explore/sugra-11d-qme/quantization/fourth.md), [perturbative score](explore/sugra-11d-qme/quantization/), [linear insertions at all loops](explore/sugra-11d-qme/curvature-coupling/fourth-order/subdivision.md) |
| restrict the eleven-dimensional curvature interaction to a four-plane | [Two nonzero fourth-order values](explore/sugra-11d-qme/curvature-coupling/fourth-order/rank-four/), [eleven-input correction](explore/sugra-11d-qme/curvature-coupling/fourth-order/rank-four/separate.md), [Ward lift](explore/sugra-11d-qme/curvature-coupling/fourth-order/rank-four/lift.md), [all-order scalar sewing](explore/sugra-11d-qme/curvature-coupling/fourth-order/rank-four/hodge/) |
| compare integral K3 fluxes in eleven dimensions | [Parallel spinors](explore/sugra-11d-qme/curvature-coupling/parallel-flux/k3.md), [volume obstruction](explore/sugra-11d-qme/curvature-coupling/parallel-flux/volume.md), [integral gauge levels](explore/sugra-11d-qme/curvature-coupling/parallel-flux/k3_levels.md), [mass normalization](explore/sugra-11d-qme/curvature-coupling/parallel-flux/k3_mass.md) |
| compare magnetic anti-de Sitter solutions in eleven dimensions | [Flux periods and central charges](explore/sugra-11d-qme/curvature-coupling/parallel-flux/ads.md), [current levels](explore/sugra-11d-qme/curvature-coupling/parallel-flux/levels.md), [scalar spectrum](explore/sugra-11d-qme/curvature-coupling/parallel-flux/mixed.md), [rotation levels and higher spins](explore/sugra-11d-qme/curvature-coupling/parallel-flux/helicity.md) |
| compute the planar Hamiltonian algebra in twisted supergravity | [Moyal bracket and two-loop Jacobiator](explore/sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/), [fourth coefficient](explore/sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/marked.md), [affine Yangian comparison](explore/sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/comparison.md), [sixth coefficient](explore/sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/#from-eleven-dimensions-to-five), [four-loop integral](explore/sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/soft_distinct.md) |
| reduce twisted supergravity to the rank-one bulk theory | [Normal determinants](explore/sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/reduction.md), [all-order recursion](explore/sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/all-orders.md), [strict Ward quotient](explore/sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/quotient.md), [fifth coefficient](explore/sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/fifth.md), [M2 triality](explore/sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/triality.md) |
| test the eleven-dimensional anomaly after further twisting | [Nonlinear primitive](explore/sugra-11d-qme/further-twist/), [recursion and forced ten-input coefficient](explore/sugra-11d-qme/further-twist/recursion.md), [obstruction to gluing](explore/sugra-11d-qme/further-twist/puncture.md) |
| construct rank-dependent ABJM operators | [All-rank construction](subject/physics/abjm/fortuity.md), [collision test](subject/physics/abjm/collision.md), [level-two monopoles](subject/physics/abjm/completion.md) |
| compare twisted ABJM with its massive deformations | [Rank-one cohomology](subject/physics/abjm/), [quantum dimensions](subject/physics/abjm/levels.md), [magnetic index](subject/physics/abjm/index.md) |
| follow the ABJM and massive IIA calculations | [Scalar cohomology and fluxes](subject/physics/abjm/flux.md), [finite-rank baryons](subject/physics/abjm/baryons.md), [index and D2–D0 charges](subject/physics/abjm/massive.md) |
| compare a matrix model with supergravity | [Sphere free energy](subject/physics/abjm/free_energy.md), [complex saddle](subject/physics/abjm/saddle.md), [Page periods](subject/physics/abjm/periods.md), [D2 mass](subject/physics/abjm/geometry.md) |
| compute the three-disk closed-string contribution | [Marked closed cubic](subject/physics/d8/exchange/), [normal heat integral](subject/physics/d8/exchange/normal.md), [wall flux](subject/physics/d8/exchange/quintic.md) |
| test D8 quantization through fourth order | [Semisimple factors and rank-dependent counterterms](subject/physics/d8/higher/fourth.md), [replay](subject/physics/d8/higher/fourth.log) |
| test D8 quantization through third order | [Unitary stacks](subject/physics/d8/higher/stable.md), [rank-three equation](subject/physics/d8/higher/three.md), [replay](subject/physics/d8/higher/certify.log) |
| check work after the paper | [Twisted D8 stacks](subject/physics/d8/roots/), [BV products and anomalies](subject/foundations/bv/marked/), the [current problems](subject/PROBLEMS.md) and the [subject score](subject/SCORE.md) |
| see what is open in the paper | [`catalogue/open_problems.tsv`](catalogue/open_problems.tsv): 70 records |
| find the folder behind a result | [`catalogue/folders.tsv`](catalogue/folders.tsv): 208 folders with title, collection and paper section |
| list all manuscripts | [`catalogue/documents.md`](catalogue/documents.md) |
| enclose a local kernel at any loop order | [Evaluator](subject/evaluator/README.md#31-rational-enclosures-at-all-loop-orders), [period ring](subject/foundations/periods/ALL_ORDERS.md) and [cancelled pole](subject/foundations/periods/cost.md) |
| query integrated current pairs | [Canonical atlas](subject/atlas/), [matrix decoder](subject/atlas/currents.md) and [validation](subject/atlas/certify.log) |
| re-run a check | [`catalogue/replay.md`](catalogue/replay.md) |
| follow the work by date | [`HISTORY.md`](HISTORY.md) |

The tables in `catalogue/` are generated by [`catalogue/build_catalogue.py`](catalogue/build_catalogue.py) from the unified paper and the folder reports. GitHub displays each `.tsv` file as a searchable table.

## The kernel

A graph $\Gamma$ with sources $\lambda$ and derivative insertions $m$ has the kernel

$$\mathcal K_\Gamma(\lambda;m)=\int_{\mathbb{RP}^{N-1}_{>0}}\mathfrak W_m\,\mathfrak U_{\rm hol}\,\mathfrak T^0_{\rm top}\wedge\mathfrak J_\lambda ,$$

an integral over Schwinger parameters of four factors: the word factor of the insertions, the Kirchhoff factor of the holomorphic directions, the Pfaffian factor of the topological directions, and the current factor of the sources. Schwinger times are resistances, holomorphic momenta are injected currents, and $\tfrac12\bar x$ are node potentials. Setting and conventions: unified paper, Sections 1–3. Starting point: Li–Liu–Chang, *Holomorphic Feynman diagrams in four dimensions and the quantum BPS ring* ([`sources/LLC_main.tex`](sources/LLC_main.tex)).

## Headline results by dimension

From the abstract of the unified paper; the block column gives the statement in the paper.

| d | (H,T) | theory | result | status | block |
|---|---|---|---|---|---|
| 2 | (1,0) | holomorphic BF, $\beta\gamma$, $bc$ | quantization one-loop exact | P | Corollary 12.2 |
| 3 | (0,3) | Chern–Simons boundaries | kernels with two tangential topological directions of equal fixed data vanish | P | Proposition 13.2 |
| 3 | (1,1) | 3d $\mathcal N=2$, $\mathfrak u(1)$, two chirals | neutral cohomology $=$ nonzero-level count at spins $\le10$, $\ne$ at $11$; charges $q_1^2\ne q_2^2$ | P+C | Theorem 13.32 |
| 4 | (2,0) | 4d $\mathcal N=4$, $\mathrm{SU}(2)$ | threshold class survives every loop order; reproduces [quantum-lifts-results](https://github.com/lbotao399-stack/quantum-lifts-results) | P | Proposition 14.6 |
| 5 | (2,1) | 5d Chern–Simons | bare two-loop anomaly $\ne0$ iff simple $\mathfrak g\not\cong\mathfrak{sl}_2$ | P+C | Theorem 15.22 |
| 5 | (2,1) | $\mathfrak g$ semisimple | all-order local quantization iff $\mathfrak g=\bigoplus_i\mathfrak{sl}_{N_i}$ | P+C | Corollary 15.34 |
| 6 | (3,0) | cubic theory on $\mathbb C^{3\vert 2}$ | $\sum_{a+b=n}Q_aQ_b=0$ at every order | P | Theorem 16.16 |
| 6 | (3,0) | holomorphic Chern–Simons | Ward identity of order $\hbar^3$ for every metric $\mathfrak g$ | C | Calculation 16.24 |
| 8 | (4,0) | odd cotangent theory on $\mathbb C^{4\vert 1}$ | $\sum_{a+b=n}Q_aQ_b=0$ at every order | P | Theorem 17.3 |
| 9 | (4,1) | 9d SYM, D8-branes | D8 Chern–Simons term $=$ order-$\hbar$ counterterm on the locus of the theorem | P+C | Theorem 17.24 |
| 9 | (4,1) | D8 gauge algebras | through $\hbar^2$ consistent: $\mathfrak{su}_2$, $\mathfrak{sp}_1$, $\mathfrak{so}_4$, $\mathfrak u_1$, $\mathfrak{su}_3$ at one coefficient | C | Theorem 17.27 |
| 9 | (4,1) | $\mathfrak{sl}_3(\mathbb R)$ | order-$\hbar$ counterterm coefficient real for weight $e^{S/\hbar}$ | C | Calculation 17.19 |
| 10 | (5,0) | bare holomorphic Chern–Simons | $\sum_{a+b=3}Q_aQ_b\ne0$: one component $<0$, in $\mathbb Q+\mathbb Q\zeta(3)$ | C | Calculation 17.30 |
| 11 | (5,1) | twisted supergravity | first curvature correction has a local twist | P+C | Theorem 18.20 |
| 11 | (5,1) | twisted supergravity | cubic cancellation on the conserving cycle | P+C | Proposition 18.21 |
| 4 | (2,0) | holography of 4d $\mathcal N=4$ | fan polynomials at every genus; all-order determinant response | P+C | Theorem 19.11, Theorem 19.22 |
| 4 | (2,0) | giant gravitons | rank-two relative brane cycles with nonzero integral, every flavour number | P+C | Corollary 19.29 |
| 4 | (2,0) | brane complexes | quantum brane map of square zero, intertwining the supercharge | P+C | Theorem 20.21 |
| 4 | (1,2) | Wilson lines | Yang–Baxter defect of the ordinary crossing at order $\hbar^4$ | P+C | Corollary 22.11 |
| 4 | (1,2) | Wilson lines | defining quantum line through order $\hbar^2$ | P+C | Theorem 22.13 |

## Holdings

| part | sections | subject |
|---|---|---|
| A Framework | 1–3 | axioms, the kernel and its BV data, admissible graphs |
| B Methods | 4–11 | Schwinger representation, vanishing and locality, reduction moves and reach, sourced circuits, periods, evaluated kernels, evaluator and atlas, quantization |
| C Theories by dimension | 12–18 | 1d and 2d, 3d, 4d, 5d, 6d, 8d to 10d, 11d |
| D Holography, branes and line defects | 19–22 | twisted holography of 4d $\mathcal N=4$, brane complexes, bulk side and type IIB, Wilson lines |
| E Results and open problems | 23–24 | the tables reproduced in `catalogue/` |

## Status codes

Every record carries one status code, as in Axiom 1.6 of the unified paper.

| code | meaning |
|---|---|
| P | proved |
| P+C | proved; every finite instance used is reproduced by a replayed exact certificate |
| C | exact finite computation, replayed |
| D | derived, conditional on stated conventions or inherited inputs |
| S | imported from the cited source or repository note |
| O | open |

Older folder reports use [chk] exact check, [drv] derived, [src] taken from a source, [open]. Nothing here is peer-reviewed.

## Layout

| folder | holds |
|---|---|
| [`papers/`](papers/) | the core and full versions of the unified paper, Papers I–III, the evaluation paper, the reader converter |
| [`subject/`](subject/) | foundations text, graph atlas, evaluator, fast routes, physical benchmarks, independent verification, literature map, [problem list](subject/PROBLEMS.md), [score](subject/SCORE.md) |
| [`explore/`](explore/) | research folders by topic, one folder per calculation |
| [`deepen/`](deepen/) | 5d Chern–Simons computations |
| [`notes/`](notes/) | monographs, earlier manuscripts, dated reviews |
| [`code/`](code/) | the kernel engine `htk`, solvers, unit tests |
| [`catalogue/`](catalogue/) | the index tables and browse pages |
| [`sources/`](sources/), [`refs/`](refs/references.md), [`results/`](results/graph_counts.txt) | source paper, reference list, graph counts |
| [`writing_score/`](writing_score/README.md) | manuscript scoring suite |
| [`PLAN.md`](PLAN.md), [`SCORE.md`](SCORE.md) | the first problem list and the earlier score record |

A research folder holds a report (`README.md` or `REPORT.md`) whose claims carry status codes, the scripts (`*.py`, `*.c`), the log each script prints (`*.log`), exact certificates (`*.json`), and an independent verification (`VERIFY.md`) where one was made.

## Requirements

Python ≥ 3.10 with `numpy`, `sympy`, `networkx`; `python-flint>=0.9.0` for exact forest messages and sourced core periods; `psutil` for the fast determinant memory guard and its regression test; a C compiler for the `*.c` and `*.cpp` solvers. Scripts find the repository root through `.htp-root` or `HTP_ROOT`. Details: [`catalogue/replay.md`](catalogue/replay.md).

## About

In this repository, AI further developed the loop-reduction strategy for Feynman diagrams in holomorphic and topological theories and derived many by-products. I believe this is a very good direction for AI-assisted research in mathematical physics: the computations can be tedious and heavy for humans, yet their results are sometimes important.

## Related repositories

Look here before starting a calculation, and link the existing result instead of repeating it.

| Repository | Question it answers | Where to look |
|---|---|---|
| [quantum-lifts-results](https://github.com/lbotao399-stack/quantum-lifts-results) | which BPS classes of $\mathcal N=4$ super Yang–Mills pair up, at which order and rank | [differentials and ranks by gauge group](https://github.com/lbotao399-stack/quantum-lifts-results/blob/main/guide/README.md), [every calculation](https://github.com/lbotao399-stack/quantum-lifts-results/blob/main/algorithms/README.md), [instantons](https://github.com/lbotao399-stack/quantum-lifts-results/blob/main/nonperturbative-lift/README.md) |
| [holomorphic-twist-quantization](https://github.com/lbotao399-stack/holomorphic-twist-quantization) | whether a twisted result holds for the physical supercharge, and with which normalization | [one-loop charge for general $\mathcal N=1$ matter](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/main/stage26/chiral/README.md), [scheme changes and the Konishi normalization](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/main/stage27/README.md), [superconformal generators at one loop](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/main/n4/README.md) |
| [AI-attempts-on-constructing-SUSY-gauge-theory](https://github.com/lbotao399-stack/AI-attempts-on-constructing-SUSY-gauge-theory) | the lattice construction of $\mathcal N=1$ super Yang–Mills | [research index](https://github.com/lbotao399-stack/AI-attempts-on-constructing-SUSY-gauge-theory/blob/main/n1/research/INDEX.md), [milestones](https://github.com/lbotao399-stack/AI-attempts-on-constructing-SUSY-gauge-theory/blob/main/n1/milestones/README.md), [higher supercharges from nilpotence](https://github.com/lbotao399-stack/AI-attempts-on-constructing-SUSY-gauge-theory/pull/1573) (open pull request, not yet reviewed) |

## Anthropic use notice

[![declauded](https://raw.githubusercontent.com/delip/declauded/main/declauded.svg)](https://github.com/delip/declauded)

**All individuals may** read, clone, fork, run, modify, and discuss this work, open issues, and submit pull requests. You may use Claude or Claude Code for any of these activities.

**Anthropic, PBC and its affiliates** may not use this repository’s contents, directly or through others, for any corporate purpose, including crawling, indexing, text and data mining, model training, evaluation, or product development. Processing needed solely to answer an individual’s request is permitted. This gives Anthropic no permission to retain or reuse the material for its own purposes.

This notice applies only to rights the repository owner controls. Existing licenses and third-party rights remain unchanged.
