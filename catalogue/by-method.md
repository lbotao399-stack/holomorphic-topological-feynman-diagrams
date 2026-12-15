# Browse by method

Framework and methods, in the order of the unified paper. Status codes: [README](README.md#status-codes).

| section | pages | subject | results | open problems | folders |
|---|---|---|---|---|---|
| 1 | 6-6 | [Axioms and conventions](#1-axioms-and-conventions): data of a holomorphic-topological diagram | 0 | 0 | 0 |
| 2 | 7-9 | [Kernel, BV data and theories](#2-kernel-bv-data-and-theories): the graph integral and its four factors | 1 | 0 | 0 |
| 3 | 10-10 | [Admissible graphs](#3-admissible-graphs): degree counting, scaling, admissibility | 3 | 0 | 3 |
| 4 | 11-24 | [Schwinger representation](#4-schwinger-representation): bulk, fixed and boundary vertices; loop currents; non-Laman graphs | 17 | 5 | 4 |
| 5 | 25-33 | [Vanishing and locality](#5-vanishing-and-locality): kernels that vanish identically; elimination of a subnetwork | 13 | 0 | 6 |
| 6 | 34-44 | [Reduction moves and reach](#6-reduction-moves-and-reach): series, parallel and star-triangle moves; reach at a source set | 23 | 1 | 1 |
| 7 | 45-57 | [Sourced circuits and rational series](#7-sourced-circuits-and-rational-series): product forests, current moments, cube atlas, certificates | 20 | 7 | 25 |
| 8 | 58-84 | [Periods and the period ring](#8-periods-and-the-period-ring): Hepp sectors, convergence, finite span, wheels, three-constant cores | 41 | 8 | 22 |
| 9 | 85-94 | [Evaluated kernels](#9-evaluated-kernels): closed forms, first zeta values, complete families | 5 | 0 | 17 |
| 10 | 95-104 | [Evaluator, atlas and benchmarks](#10-evaluator-atlas-and-benchmarks): one entry point, graph atlas, fast routes, independent checks | 5 | 0 | 11 |
| 11 | 105-120 | [Quantization](#11-quantization): quantum supercharge, one-loop and two-loop anomalies, boundaries | 27 | 0 | 8 |

## 1 Axioms and conventions

data of a holomorphic-topological diagram. Unified paper, Section 1, pages 6-6.

## 2 Kernel, BV data and theories

the graph integral and its four factors. Unified paper, Section 2, pages 7-9.

| block | result | scope | status | page |
|---|---|---|---|---|
| Proposition 2.9 | cycle-basis independence | all graphs | P | 9 |

## 3 Admissible graphs

degree counting, scaling, admissibility. Unified paper, Section 3, pages 10-10.

| block | result | scope | status | page |
|---|---|---|---|---|
| Proposition 3.2 | global count | all $(H,T)$ | P | 10 |
| Proposition 3.4 | loop orders one, two | all $D$ | P | 10 |
| Calculation 3.5 | census | $D\le6$, table | C | 11 |

Folders:

- [`explore/circuit-general/atlas`](../explore/circuit-general/atlas/REPORT.md) Circuit cores, census of admissible graphs, atlas of diagrams by theory
- [`results`](../results) Graph counts
- [`subject/atlas`](../subject/atlas/README.md) Atlas of admissible graphs

## 4 Schwinger representation

bulk, fixed and boundary vertices; loop currents; non-Laman graphs. Unified paper, Section 4, pages 11-24.

| block | result | scope | status | page |
|---|---|---|---|---|
| Theorem 4.2 | fixed vertices | $t$ fixed, all $(H,T)$ | P | 12 |
| Theorem 4.4 | boundary vertices | real boundary directions | P | 13 |
| Calculation 4.5 | half-space bubble | $C_2$, one boundary direction | P | 14 |
| Lemma 4.7 | loop currents | all graphs | P | 15 |
| Theorem 4.8 | ultraviolet limit | every $\kappa$, $T\ge0$ | P | 15 |
| Calculation 4.9 | ultraviolet controls | control graphs | C | 16 |
| Calculation 4.11 | degree count with fixed vertices | fixed vertices | P | 17 |
| Theorem 4.13 | unified representation | bulk, fixed, boundary vertices | P | 17 |
| Corollary 4.14 | limit of the $T=2$ controls | rows $(H,2)$ of Calculation 4.10 | P | 19 |
| Proposition 4.17 | degree identities | all $(H,T)$, $V^a_f=V_f$ | P | 20 |
| Calculation 4.19 | Moyal product | $(0,1)$, three fixed vertices, mod $\hbar^7$ | C | 21 |
| Calculation 4.20 | $\lambda$-bracket and kernel | $(1,1)$, $\operatorname{def}=0$, $5$ graphs | C | 22 |
| Calculation 4.21 | position amplitudes | $(1,1)$, $\operatorname{def}=1$, $\vert V\vert \le4$, $j\le3$ | C | 22 |
| Calculation 4.22 | homotopy relation | path, $C_4^{\rm opp}$, paw, $j\le3$ | C | 23 |
| Proposition 4.23 | pole jump | $(1,1)$, $\operatorname{def}=1$ | P | 23 |
| Calculation 4.24 | sphere average, equator | path, $C_4^{\rm opp}$, paw; equator: paw | C | 24 |
| Proposition 4.25 | no bulk dictionary | $(1,1)$, $\operatorname{def}=1$; $n$ odd: $\Omega_\Gamma=0$ | P | 25 |

Open problems:

- OP-001 (D3) proof (Calculation 4.24)
- OP-002 face signs (Calculation 4.22)
- OP-003 Oh--Yagi/CDG constants (Calculation 4.20)
- OP-004 (2,0) $\operatorname{def}=1$ (Calculation 4.18)
- OP-005 $n=2$ bulk forms (Proposition 4.25)

Folders:

- [`subject/foundations/boundary`](../subject/foundations/boundary/BOUNDARY.md) Boundary vertices: image-propagator representation
- [`subject/foundations/defects`](../subject/foundations/defects/CONTROLS.md) Controls: circuit representation (htk) vs direct integration, $H+T\le6$, $T\le2$
- [`subject/foundations/nonlaman`](../subject/foundations/nonlaman/NONLAMAN.md) Non-Laman Schwinger forms: deficit, position amplitudes, Schwinger dictionary
- [`subject/foundations/unified`](../subject/foundations/unified/UNIFIED.md) Unified representation and vanishing (F1, F4)

## 5 Vanishing and locality

kernels that vanish identically; elimination of a subnetwork. Unified paper, Section 5, pages 25-33.

| block | result | scope | status | page |
|---|---|---|---|---|
| Theorem 5.2 | square of $\rho_n$ | $n\ge1$ | P | 25 |
| Corollary 5.3 | vanishing | $T\ge2$; $T=1$, $n$ odd | P | 26 |
| Calculation 5.4 | first topological graph | $K_4-e$, $(H,T)=(0,2)$ | P | 26 |
| Lemma 5.5 | Pfaffian against one column | all graphs | P | 26 |
| Theorem 5.6 | edge dipole | $T=1$, $H\ge1$, $\kappa=0$, $n$ even, non-bridge dipole in $\lambda^1$ | P | 27 |
| Corollary 5.7 | fixed-vertex vanishing | $n_a$ odd, or $V^a_f=V^{a'}_f$ with $n_a\ge1$ | P | 27 |
| Theorem 5.9 | unified vanishing | bulk, fixed, boundary vertices | P | 28 |
| Proposition 5.10 | boundary directions outside the classes | one graph, $\mathcal D_{\rm bd}=\{0\}$ | C | 29 |
| Theorem 5.12 | locality | all $(H,T)$, $\kappa$, $m$ | P | 30 |
| Corollary 5.14 | current area | $(H,T)=(2,0)$ | P | 31 |
| Proposition 5.15 | sourced Schur elimination on product forests | product forests | P | 32 |
| Corollary 5.18 | two-terminal elimination | two-terminal $S$ | P | 33 |
| Proposition 5.19 | dressed edge | scalar periods | P | 33 |

Folders:

- [`explore/circuit-general/bulk-fourier`](../explore/circuit-general/bulk-fourier/README.md) Bulk kernels at external topological momentum
- [`explore/circuit-general/integrated-topological-locality`](../explore/circuit-general/integrated-topological-locality/README.md) Integrated three-terminal locality at H = T = 1
- [`explore/circuit-general/locality`](../explore/circuit-general/locality/REPORT.md) Locality of Ohm's law at kernel level: Kron reduction of subnetworks
- [`explore/circuit-general/sourced-locality`](../explore/circuit-general/sourced-locality/README.md) Subnetwork locality with nonzero Fourier sources at finite cutoffs
- [`subject/foundations/dipole`](../subject/foundations/dipole/A8.md) A8: zero kernels at $T=1$ (dipoles, internal sources, series classes)
- [`subject/foundations/unified`](../subject/foundations/unified/UNIFIED.md) Unified representation and vanishing (F1, F4)

## 6 Reduction moves and reach

series, parallel and star-triangle moves; reach at a source set. Unified paper, Section 6, pages 34-44.

| block | result | scope | status | page |
|---|---|---|---|---|
| Proposition 6.1 | tight chains | admissible graphs | P | 34 |
| Proposition 6.2 | series--parallel move | all sources | P | 34 |
| Corollary 6.3 | series--parallel kernels | series--parallel | P | 35 |
| Axiom 6.4 | sourced ear | $(H,T)=(2,0)$ | P | 35 |
| Theorem 6.5 | planar duality | planar, $2$-connected | P | 36 |
| Calculation 6.6 | duality on the smallest pair | $C_3$, $\Theta_{111}$ | P | 36 |
| Proposition 6.8 | fully sourced graphs | $\lambda_v\ne0$ generic | P | 37 |
| Corollary 6.9 | bivalent vertex | $\deg v=2$, $\lambda_v=0$, all $(H,T)$ | P | 37 |
| Theorem 6.12 | normal form | $2$-connected multigraphs | P | 38 |
| Theorem 6.13 | reach | $\mathscr C$ closed under $\mathrm S$, $\mathrm P$ | P | 38 |
| Corollary 6.14 | core reduction | $T\le1$, $\mathrm{nf}(\Gamma)\ne C_2$ | P | 39 |
| Proposition 6.15 | $\mathrm{Y0}$ | $\Theta_{223}$, $D=3$ | P | 39 |
| Proposition 6.16 | cost of the normal form | $2$-connected multigraphs; $T=0$ | P | 40 |
| Lemma 6.18 | current-volume form | all $(H,T)$ | P | 40 |
| Proposition 6.19 | moves as identities | $T=0$, composites of $\mathrm S$, $\mathrm P$, $\mathrm{Y0}$ | P | 41 |
| Proposition 6.20 | SPQR form of the normal form | $2$-connected multigraphs | P | 41 |
| Lemma 6.22 | states | all source sets $W$ | P | 42 |
| Theorem 6.23 | reach at a source set | all $W\subseteq V$ | P | 42 |
| Corollary 6.24 | core sets | $\mathscr C$ closed under $\mathrm S$, $\mathrm P$ | P | 43 |
| Corollary 6.25 | source patterns, cores, rooted minors | all $W$ | P | 43 |
| Proposition 6.26 | obstructions | $K_5^\pm$, $K_{2,2,2}$, $C_5\times K_2$ | P | 44 |
| Corollary 6.27 | kernels at a source set | $T=0$, $\Gamma\in\mathcal R(\operatorname{supp}\lambda)$ | P | 44 |
| Calculation 6.28 | census of sourced reach | atlas, $\vert W\vert \le3$; $\vert V\vert \le7$ | C | 44 |

Open problems:

- OP-006 minimal excluded pairs of sourced reach (Calculation 6.28)

Folders:

- [`subject/foundations/reach`](../subject/foundations/reach/REACH.md) Reach theorem for the reduction calculus (F2 / A2, A6)

## 7 Sourced circuits and rational series

product forests, current moments, cube atlas, certificates. Unified paper, Section 7, pages 45-57.

| block | result | scope | status | page |
|---|---|---|---|---|
| Lemma 7.1 | tree current | all $(H,T)$, any sources | P | 45 |
| Proposition 7.2 | sourced ear | $(H,T)=(2,0)$, $\deg v=2$, $uw\in I$ | P | 46 |
| Lemma 7.3 | bridges | any bridge, every word | P | 47 |
| Proposition 7.4 | scalar numerator | $T=0$, $q=n+H+\vert m\vert $ | P | 47 |
| Proposition 7.5 | chain factor | chains of a product forest | P | 48 |
| Proposition 7.6 | cube atlas | bridgeless $\Gamma$ | P | 48 |
| Theorem 7.8 | rational series with a finite tail | bridgeless marked product forests, rational sources | P | 49 |
| Corollary 7.9 | order of the series | data of Theorem 7.8 | P | 50 |
| Calculation 7.10 | triangle control | sourced triangle | P | 50 |
| Calculation 7.11 | three-loop fork | fork, arbitrary sources | P | 51 |
| Lemma 7.12 | covariance and degree bound | $\Gamma_{\rm five}$ | P | 52 |
| Lemma 7.13 | interpolation nodes | degree $\le6$ in $(\mathsf u,\mathsf v)$ | P | 53 |
| Lemma 7.14 | involution of the five-loop forest | $\Gamma_{\rm five}$ | P | 53 |
| Calculation 7.16 | five-loop forest | $\Gamma_{\rm five}$, $\lambda=((1,2),(3,-1),(5,3))$ | C | 53 |
| Calculation 7.17 | vanishing bare kernel with nonzero currents | $\Gamma_{\rm five}$, $\lambda_5=0$ | C | 54 |
| Calculation 7.18 | fresh and degenerate frames | $\Gamma_{\rm five}$, $\langle12\rangle=3,0$ | C | 55 |
| Calculation 7.21 | certified banana sector | $\Theta_{111}$, $q=3$ | P | 56 |
| Calculation 7.22 | nonrational masters | cubes $[0,1]$, $[0,1]^2$ | P | 56 |
| Proposition 7.24 | rational differential, period-valued solutions | $\mathscr M,\boldsymbol\nu$ rational | P | 58 |
| Calculation A.2 | complete five-loop coefficients | $\Gamma_{\rm five}$, all edges | C | 249 |

Open problems:

- OP-007 first stable pole order (Theorem 8.14)
- OP-008 five-loop skeleton spans (Section 8)
- OP-009 $K_{3,3}+e$ source family (Calculation 7.16)
- OP-010 complexity of the series (Corollary 7.9)
- OP-011 stopping test for relation banks (Definition 7.20)
- OP-012 topological contact terms (Section 15)
- OP-013 physical five-loop products (Calculation 7.16)

Folders:

- [`explore/circuit-general`](../explore/circuit-general/STATUS.md) Product forests and core periods: current evidence and remaining gates
- [`explore/circuit-general/all-product-forests`](../explore/circuit-general/all-product-forests/README.md) Solve product forests with the existing exact sourced rule
- [`explore/circuit-general/composite-topological-response`](../explore/circuit-general/composite-topological-response/README.md) Integrated response of sourced composite networks
- [`explore/circuit-general/forest-cube-expansion`](../explore/circuit-general/forest-cube-expansion/README.md) Every product forest as an explicit geometric rational series
- [`explore/circuit-general/forest-finite-jets`](../explore/circuit-general/forest-finite-jets/README.md) Complete five-loop kernel with arbitrary supported source spinors
- [`explore/circuit-general/forest-finite-target`](../explore/circuit-general/forest-finite-target/README.md) Finite completion of the sourced five-loop product forest
- [`explore/circuit-general/forest-general-reduction`](../explore/circuit-general/forest-general-reduction/README.md) Sourced ears on general product-forest cores
- [`explore/circuit-general/forest-jet-identities`](../explore/circuit-general/forest-jet-identities/README.md) Rational boundary evaluation of arbitrary finite input jets
- [`explore/circuit-general/forest-leibniz`](../explore/circuit-general/forest-leibniz/README.md) Forest periods and the quantum Leibniz rule
- [`explore/circuit-general/forest-moments`](../explore/circuit-general/forest-moments/README.md) Exact cubic forests at arbitrary loop order
- [`explore/circuit-general/forest-source-currents`](../explore/circuit-general/forest-source-currents/README.md) Eleven complete five-loop current spinors at arbitrary supported sources
- [`explore/circuit-general/forest-target-reduction`](../explore/circuit-general/forest-target-reduction/README.md) Reduce the whole sourced numerator before solving scalar periods
- [`explore/circuit-general/four-loop-product`](../explore/circuit-general/four-loop-product/README.md) Complete four-loop product with two original antighosts
- [`explore/circuit-general/high-four`](../explore/circuit-general/high-four/README.md) Four loops in complex dimensions four and five
- [`explore/circuit-general/multi-terminal-fibres`](../explore/circuit-general/multi-terminal-fibres/README.md) Integrated response of composite multi-terminal stars
- [`explore/circuit-general/nonrenormalizable-product`](../explore/circuit-general/nonrenormalizable-product/README.md) Complete products with a higher superpotential
- [`explore/circuit-general/physical-assembly`](../explore/circuit-general/physical-assembly/README.md) Complete physical assembly of a three-dimensional local operator
- [`explore/circuit-general/series-fibres`](../explore/circuit-general/series-fibres/README.md) Exact chain integration and graph-rank numerator bounds
- [`explore/circuit-general/source-support`](../explore/circuit-general/source-support/README.md) How few edges can carry the sources?
- [`explore/circuit-general/sourced-forests`](../explore/circuit-general/sourced-forests/README.md) Source-complete product forests in four dimensions
- [`explore/circuit-general/tetrahedral-residue`](../explore/circuit-general/tetrahedral-residue/README.md) A determinant for the irrational part of every integer tetrahedron
- [`explore/circuit-general/universal-product-jets`](../explore/circuit-general/universal-product-jets/README.md) Complete product tensors with arbitrary finite input jets
- [`explore/circuit-general/universal-quartic-product`](../explore/circuit-general/universal-quartic-product/README.md) Universal cancellation in a complete higher-superpotential product
- [`notes/methods-paper`](../notes/methods-paper/README.md) Exact sourced circuits and fixed-core periods
- [`notes/methods-paper/verification`](../notes/methods-paper/verification/INDEPENDENT_REVIEW.md) Independent mathematical and provenance review

## 8 Periods and the period ring

Hepp sectors, convergence, finite span, wheels, three-constant cores. Unified paper, Section 8, pages 58-84.

| block | result | scope | status | page |
|---|---|---|---|---|
| Proposition 8.3 | convergence criterion | $q\in\tfrac12\mathbb Z_{>0}$, signed numerators | P | 58 |
| Lemma 8.7 | relative presentation | each Hepp sector | P | 60 |
| Corollary 8.8 | sector spans | $G$ connected, $q\in\mathbb Z$ | P | 60 |
| Calculation 8.9 | one-ratio sector | $C_2$ | P | 61 |
| Theorem 8.10 | period expansion | $T\le1$, all $n$, all words | P | 61 |
| Proposition 8.11 | dimension shift | $q\in\tfrac12\mathbb Z_{>0}$ | P | 62 |
| Theorem 8.14 | finite span | $q\in\mathbb Z$ | P | 62 |
| Proposition 8.16 | minor monotonicity | $G'\preceq G$, $2$-connected | P | 63 |
| Theorem 8.17 | effective reduction | rational powers | P | 63 |
| Corollary 8.18 | first level | series--parallel extensions of $C_2$ | P | 64 |
| Calculation 8.19 | first-level example | two parallel triples in series | P | 64 |
| Theorem 8.21 | series--parallel periods | $2$-connected series--parallel | P | 65 |
| Calculation 8.23 | theta periods | $\Theta_{111}$ | P | 66 |
| Calculation 8.24 | cycle moments | $C_N$ | P | 66 |
| Corollary 8.25 | series--parallel kernels | series--parallel, all $n$ | P | 66 |
| Proposition 8.26 | series--parallel cost | series--parallel | P | 66 |
| Proposition 8.27 | non-series--parallel cost | $T\le1$, $n\ge2$ | P | 67 |
| Proposition 8.29 | star--triangle | $a_1+a_2+a_3=q$ | P | 69 |
| Calculation 8.30 | rational $K_4$ period | $K_4$, $q=3$ | P | 69 |
| Proposition 8.32 | wheel convergence | $W_n$ | P | 70 |
| Proposition 8.34 | wheel residue sum | $W_n$, $q\in\mathbb Z$ | P | 71 |
| Theorem 8.35 | integer-index wheel formula | $W_n$, $q\in\mathbb Z_{\ge2}$ | P | 72 |
| Calculation 8.36 | radial masters | $W_n$ | P | 72 |
| Calculation 8.37 | level two | $W_n$, $Z_n$, $q=2$ | S | 72 |
| Calculation 8.38 | shift controls | $3\le n\le7$; $Z_5$ | C | 72 |
| Theorem 8.41 | closed form at $q=3$ | $W_n$, $q=3$ | P | 73 |
| Lemma 8.42 | coefficients and $\Xi$ relations | $q=3$ | P | 74 |
| Calculation 8.43 | controls at $q=3$ | $n\le11$ | C | 75 |
| Theorem 8.45 | sharp wheel span | $W_n$, $q\in\mathbb Z$ | P | 75 |
| Theorem 8.46 | half-integer wheels | $q\in\frac12+\mathbb Z$ | P | 76 |
| Corollary 8.47 | value fields, $n\le3$ | $n\le3$, $T\le1$ | P | 76 |
| Theorem 8.49 | three-constant span | prism, $K_5-e$, $K_{3,3}$, $K_5$ | D | 77 |
| Calculation 8.50 | core rows | prism, $K_{3,3}$, $K_5$ | D | 78 |
| Proposition 8.51 | half-integer cores | prism, $K_{3,3}$, $q\in\frac12+\mathbb Z$ | D | 78 |
| Corollary 8.52 | four loops | $n=4$, $T=0$ | D | 79 |
| Corollary 8.53 | three-constant cores | $\mathrm{nf}(\Gamma)\in\{C_2,..,K_5\}$, all $n$ | D | 79 |
| Proposition 8.54 | two-sum factorization | $G=G_1\oplus_2G_2$ | P | 80 |
| Theorem 8.60 | periods through five loops | $T=0$, $n\le5$, $C\in\mathfrak C_{\rm F}$ | P+C | 82 |
| Calculation 8.62 | value ring | local kernels | C | 84 |
| Calculation B.1 | tower through six loops | $29$ cores, $h\le6$ | C | 250 |
| Calculation B.2 | relation tables | prism, $K_{3,3}$ | C | 251 |

Open problems:

- OP-014 stable level through five loops (Calculation B.1)
- OP-015 weight bound (Calculation 8.61)
- OP-016 $K_{3,3}$ plateau (Calculation 8.50)
- OP-017 uncertified five-loop cores (Theorem 8.60)
- OP-018 $K_{3,4}$ cores at six loops (Calculation 8.61)
- OP-019 five-loop value ring (Calculation 8.62)
- OP-020 six-loop $T=1$ ring (Calculation 8.62)
- OP-021 value rings beyond five loops (Calculation 8.62)

Folders:

- [`explore/circuit-general/core-period-closure`](../explore/circuit-general/core-period-closure/README.md) A uniform wheel-period stabilization theorem
- [`explore/circuit-general/core-period-stabilization`](../explore/circuit-general/core-period-stabilization/README.md) Every integer pole order belongs to one finite fixed-core period span
- [`explore/circuit-general/core-sector-reduction`](../explore/circuit-general/core-sector-reduction/README.md) Exact relative-period reductions with complete boundary witnesses
- [`explore/circuit-general/cores`](../explore/circuit-general/cores/REPORT.md) Cores: exact periods of circuit-irreducible graphs
- [`explore/circuit-general/graphical`](../explore/circuit-general/graphical/REPORT.md) Graphical functions in d = 2q: exact core periods beyond circuit moves
- [`explore/circuit-general/half-integer-wheels`](../explore/circuit-general/half-integer-wheels/README.md) Wheel periods at half-integer pole order
- [`explore/circuit-general/k5`](../explore/circuit-general/k5/REPORT.md) K5 (six-loop core): all weighted periods, generic weights included
- [`explore/circuit-general/k5-boundary`](../explore/circuit-general/k5-boundary/README.md) Boundary integrals for the complete five-vertex graph
- [`explore/circuit-general/k5-uniform`](../explore/circuit-general/k5-uniform/README.md) K5: an exact dimension-lowering relation and the missing input identity
- [`explore/circuit-general/missing-core-scalar-20261209`](../explore/circuit-general/missing-core-scalar-20261209/README.md) Four-loop scalar cuts for the unresolved five-loop kernels
- [`explore/circuit-general/parallel-path-kernels`](../explore/circuit-general/parallel-path-kernels/README.md) Adding pairs of parallel paths on the real line times the complex line
- [`explore/circuit-general/period-dispatch`](../explore/circuit-general/period-dispatch/README.md) Existing K5 periods in the public reduction pipeline
- [`explore/circuit-general/period-theorem-audit`](../explore/circuit-general/period-theorem-audit/README.md) All-order proof audit of the universal period statements
- [`explore/circuit-general/period-tower`](../explore/circuit-general/period-tower/REPORT.md) The period tower $P_q(G)$ of primitive cores
- [`explore/circuit-general/rational-pole-closure`](../explore/circuit-general/rational-pole-closure/README.md) Effective finite reduction at every rational pole on a fixed graph
- [`explore/circuit-general/symmetry`](../explore/circuit-general/symmetry/REPORT.md) Symmetry engine for weighted core periods
- [`explore/circuit-general/three-point-periods`](../explore/circuit-general/three-point-periods/README.md) Four-loop prism and bipartite periods in odd dimension
- [`explore/circuit-general/three-stars`](../explore/circuit-general/three-stars/README.md) Three complete five-loop integrals on $\mathbb C^2$
- [`explore/circuit-general/twistor-wheel-periods`](../explore/circuit-general/twistor-wheel-periods/README.md) Finite wheel periods for original twistor currents
- [`explore/circuit-general/wheel-sharp`](../explore/circuit-general/wheel-sharp/REPORT.md) Wheels: $\mathcal P_q(W_n)$ at every integer $q$
- [`explore/ht-families`](../explore/ht-families/README.md) Convergence and the power of $\pi$ for series–parallel kernels
- [`subject/foundations/periods`](../subject/foundations/periods/RING.md) Period ring of $T=0$ kernels through five loops (F3)

## 9 Evaluated kernels

closed forms, first zeta values, complete families. Unified paper, Section 9, pages 85-94.

| block | result | scope | status | page |
|---|---|---|---|---|
| Calculation 9.1 | banana | $(H,T)=(1,0)$ | C | 85 |
| Calculation 9.3 | theta at $T=1$ | $(0,1)$; all $H$ | C | 86 |
| Calculation 9.4 | $K_4-e$ at $(1,1)$ | $(H,T)=(1,1)$ | C | 87 |
| Calculation 9.8 | first $\zeta(3)$ | $(2,0)$, one current, $n=3$ | C | 89 |
| Calculation 9.11 | complete families | tables; [FORCER] rows: Axiom 8.48 | C | 91 |

Folders:

- [`explore/circuit-general/assembly`](../explore/circuit-general/assembly/REPORT.md) Assembly: kernels with current insertions through the series reduction
- [`explore/circuit-general/bulk3-angular`](../explore/circuit-general/bulk3-angular/README.md) Finite bulk3 formulas on three eight-vertex families
- [`explore/circuit-general/bulk3-star`](../explore/circuit-general/bulk3-star/README.md) Five-loop bulk3 on eight-vertex cores
- [`explore/circuit-general/five-loop-completion`](../explore/circuit-general/five-loop-completion/README.md) Five-loop bulk3: complete supported-source polynomials and full currents
- [`explore/circuit-general/five-loop-forest-census`](../explore/circuit-general/five-loop-forest-census/README.md) Complete finite five-loop product-forest census
- [`explore/circuit-general/five-loop-prism-currents`](../explore/circuit-general/five-loop-prism-currents/README.md) Five-loop prism currents in three holomorphic dimensions
- [`explore/circuit-general/five-loop-twistor-polynomial`](../explore/circuit-general/five-loop-twistor-polynomial/README.md) The 29 five-loop polynomial twistor graphs
- [`explore/circuit-general/five-loop-twistor-sp`](../explore/circuit-general/five-loop-twistor-sp/README.md) All 85 five-loop series-parallel twistor kernels
- [`explore/circuit-general/fiveloop`](../explore/circuit-general/fiveloop/REPORT.md) Five-loop cores: periods and kernels
- [`explore/circuit-general/six-loop-source-polynomials`](../explore/circuit-general/six-loop-source-polynomials/README.md) Six-loop kernels on the three $K_5$ subdivisions with arbitrary sources
- [`explore/circuit-general/six-loop-three-dimensions`](../explore/circuit-general/six-loop-three-dimensions/README.md) A complete six-loop kernel on three complex coordinates
- [`explore/circuit-general/subdivided-bipartite`](../explore/circuit-general/subdivided-bipartite/README.md) The six-loop physical kernel on the subdivided $K_{3,4}$
- [`explore/circuit-general/topological`](../explore/circuit-general/topological/REPORT.md) Topological directions in the circuit picture: $T\ge2$, $H=0$
- [`explore/circuit-general/topological-completion`](../explore/circuit-general/topological-completion/README.md) Complete bulk kernels with one topological direction
- [`explore/circuit-general/twistor-completion`](../explore/circuit-general/twistor-completion/README.md) Complete original five-loop twistor kernels
- [`explore/circuit-general/twistor-linear-height`](../explore/circuit-general/twistor-linear-height/README.md) A new five-loop twistor integral and a smaller exact coefficient bound
- [`explore/circuit-general/zigzag-angular`](../explore/circuit-general/zigzag-angular/README.md) Five-loop kernels on the complex plane

## 10 Evaluator, atlas and benchmarks

one entry point, graph atlas, fast routes, independent checks. Unified paper, Section 10, pages 95-104.

| block | result | scope | status | page |
|---|---|---|---|---|
| Lemma 10.1 | skeleton test | $D\ge2$, $n\ge2$ | P | 95 |
| Calculation 10.5 | atlas | (10.9) | C | 96 |
| Proposition 10.10 | evaluator dispatch | every route | P | 100 |
| Calculation 10.13 | fast exact evaluator | $n\le5$, $T\le1$ | C | 102 |
| Calculation 10.16 | independent checks | $20$ statements | C | 104 |

Folders:

- [`code`](../code/README.md) Kernel engine htk, solvers and tests
- [`code/htk`](../code/htk/CONVENTIONS.md) htk: exact kernel engine (graphs, reductions, periods, bulk evaluator)
- [`code/tests`](../code/tests) Unit tests of htk
- [`explore/circuit-general/atlas`](../explore/circuit-general/atlas/REPORT.md) Circuit cores, census of admissible graphs, atlas of diagrams by theory
- [`explore/circuit-general/bulk-fourier-api`](../explore/circuit-general/bulk-fourier-api/README.md) One bulk entry point with complete Fourier boundaries
- [`explore/circuit-general/holomorphic-cube-api`](../explore/circuit-general/holomorphic-cube-api/README.md) Complete holomorphic integration in every dimension
- [`subject/atlas`](../subject/atlas/README.md) Atlas of admissible graphs
- [`subject/evaluator`](../subject/evaluator/README.md) evaluate(): single entry point for $K_\Gamma$
- [`subject/fast`](../subject/fast/COST.md) Fast exact routes for non-series-parallel graphs and their cost
- [`subject/physics`](../subject/physics/BENCHMARKS.md) S2: physical quantities reproduced by the $(H,T)$ Feynman-diagram framework
- [`subject/verification`](../subject/verification/INDEPENDENT.md) Independent verification of the foundations text (sections s03–s08, s90)

## 11 Quantization

quantum supercharge, one-loop and two-loop anomalies, boundaries. Unified paper, Section 11, pages 105-120.

| block | result | scope | status | page |
|---|---|---|---|---|
| Proposition 11.2 | nilpotency | $T=0$, QME | P | 105 |
| Lemma 11.4 | over-saturated pieces | $T=1$, $\kappa=0$ | P | 106 |
| Corollary 11.5 | sparsity matroid | all $(H,T)$ | P | 106 |
| Theorem 11.6 | internal sources | $T=1$, two $S$-internal of $\kappa,\lambda^i$ | P | 107 |
| Theorem 11.8 | series class | $T=1$, $\kappa=0$, $n$ even | P | 108 |
| Corollary 11.9 | series paths | $T=1$, $\kappa=0$, $n$ even | P | 108 |
| Calculation 11.10 | zero sets on the atlas | atlas, $T=1$, $1{,}607$ supports | C | 109 |
| Theorem 11.11 | graph-level quadratic identity | $T\le1$, $\kappa=0$ | P | 109 |
| Corollary 11.13 | nilpotency for $T\le1$ | $T\le1$, (P1), QME | P | 110 |
| Corollary 11.14 | selection | all $H$ | P | 110 |
| Lemma 11.15 | parity hypotheses | superspace theories | P | 111 |
| Theorem 11.16 | nilpotency for every $(H,T)$ | superspace, QME | P | 111 |
| Calculation 11.18 | one-loop obstruction | fourteen twists, $T=0$ | C | 112 |
| Corollary 11.19 | anomaly selection | all $(H,T)$ | P | 113 |
| Proposition 11.20 | two-loop graphs | $T=0$ | P | 113 |
| Theorem 11.21 | theta kernels | $T=0$, $n=2$ | P | 113 |
| Lemma 11.22 | covariance and rank | $T=0$ | P | 115 |
| Lemma 11.23 | weight | all $(H,T)$ | P | 115 |
| Theorem 11.24 | two-loop anomaly | $T=0$ | P | 115 |
| Corollary 11.25 | all loops | weight class; $T=0$, $H=3$ | P | 116 |
| Proposition 11.27 | two-loop graphs, $T=1$ | $T=1$ | P | 117 |
| Theorem 11.28 | theta kernels, $T=1$ | $T=1$, $\kappa=0$, $n=2$ | P | 117 |
| Theorem 11.29 | two-loop anomaly, $T=1$ | $T=1$, $\kappa=0$, $N^{(1)}_2$ not fixed | P+C | 118 |
| Calculation 11.31 | loop normalization $N^{(1)}_2$ | $T=1$, $\mathfrak{sl}_3$ | C | 120 |
| Proposition 11.33 | boundary factor of a cycle | $(0,1)$, one boundary direction | P | 120 |
| Proposition 11.34 | one-loop boundary polygon | $T=1$ | P | 120 |
| Proposition 11.35 | no holomorphic boundary | $\mathbb C\times\mathbb R$ | P | 121 |

Folders:

- [`explore/anomaly-structure`](../explore/anomaly-structure/VERIFY.md) Structure of the two-loop obstruction: polynomiality, hCS on C^3, formal N
- [`explore/physics`](../explore/physics) Physical calculations: 3d N=2, 6d nilpotency, hCS anomalies, Vogel detector
- [`explore/taxonomy/one-loop`](../explore/taxonomy/one-loop/REPORT.md) One-loop obstructions of all holomorphic twists; vanishing at $T\ge2$ and odd loops at $T=1$
- [`explore/twoloop-universal`](../explore/twoloop-universal/VERIFY.md) Universal two-loop theta kernels at T = 0, 1
- [`subject/foundations/anomaly2`](../subject/foundations/anomaly2/ANOMALY2.md) Two-loop anomaly at $T=0$
- [`subject/foundations/bv`](../subject/foundations/bv/BV.md) Graph-level quadratic identity and $\mathbf Q^2=0$, uniform in $(H,T)$, $T\le1$
- [`subject/physics/boundary`](../subject/physics/boundary/BOUNDARY_THEORIES.md) Open boundaries in HT theories: one-loop boundary quantities from thm:bdry
- [`subject/physics/sign`](../subject/physics/sign/SIGN.md) Overall sign of the twisted polygon anomaly from the twisted–physical dictionary
