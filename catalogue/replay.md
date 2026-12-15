# Replay

Every result in the catalogue comes with a script and a log in its folder. The commands below re-run the main checks; a command with a full path runs from the repository root, and a bare script name runs inside the listed folder. Blocks of the unified paper carry their own replay line (`check:`) with the script path.

## Main checks

| result | folder | command |
|---|---|---|
| complete arbitrary-supported-source polynomials for all eleven original five-loop first-current spinors, including degenerate frames | `explore/circuit-general/forest-source-currents` | `python3 explore/circuit-general/forest-source-currents/run_checks.py` |
| fixed-core stabilization theorem, all-sector factorization, signed numerators, and relative boundary controls | `explore/circuit-general/core-period-stabilization` | `python3 explore/circuit-general/core-period-stabilization/run_checks.py` |
| all-loop wheel scalar span at $q\ge\max(3,n-1)$, exact base range, and uniform factorial inequality | `explore/circuit-general/core-period-closure` | `python3 explore/circuit-general/core-period-closure/verify.py` |
| complete scalar reduction witnesses, independent symbolic differentiation, and production budget controls | `explore/circuit-general/core-sector-reduction` | `python3 explore/circuit-general/core-sector-reduction/run_checks.py` |
| universal sourced forest reduction, compact direct-current series, every topology through six loops, and complete integrated census through four loops | `explore/circuit-general/all-product-forests` | `python3 explore/circuit-general/all-product-forests/run_checks.py` |
| complete rational product evaluator for arbitrary finite input jets, full rank-two/rank-three tensors, and mixed-input controls | `explore/circuit-general/universal-product-jets` | `python3 explore/circuit-general/universal-product-jets/run_checks.py` |
| corrected source-simplex identity, every time face, and independent complete original-period controls | `explore/circuit-general/forest-jet-identities` | `python3 explore/circuit-general/forest-jet-identities/run_checks.py` |
| complete five-loop source polynomial, bounded tree/basis planner, and shared original-row witnesses | `explore/circuit-general/forest-finite-jets` | `python3 explore/circuit-general/forest-finite-jets/run_checks.py` |
| complete four-loop product, every symbolic charge/source coefficient, and independent Wick/current controls | `explore/circuit-general/four-loop-product` | `python3 explore/circuit-general/four-loop-product/run_checks.py` |
| complete finite five-loop kernel, directly summable 1,039-row proof, and independent annihilator controls | `explore/circuit-general/forest-finite-target` | `python3 explore/circuit-general/forest-finite-target/run_checks.py` |
| full quartic tensor, representation-level period cancellation, and arbitrary-degree pure-W classification | `explore/circuit-general/universal-quartic-product` | `python3 explore/circuit-general/universal-quartic-product/run_checks.py` |
| exact sourced-star logarithm and two independent complete rational integrations | `explore/circuit-general/forest-general-reduction` | `python3 explore/circuit-general/forest-general-reduction/check_sourced_star.py` |
| complete abelian and nonabelian higher-superpotential products, with all-source cancellation and full color/Wick controls | `explore/circuit-general/nonrenormalizable-product` | `python3 explore/circuit-general/nonrenormalizable-product/run_checks.py --examples` |
| sourced-ear reduction, complete physical forests through eleven loops, and sourced four/five-loop Ward identities | `explore/circuit-general/forest-general-reduction` | `python3 explore/circuit-general/forest-general-reduction/run_checks.py --examples` |
| exact source-target period reduction, all seventeen residual terms, and independent lower-level relation controls | `explore/circuit-general/forest-target-reduction` | `python3 explore/circuit-general/forest-target-reduction/run_checks.py --dimension-shift` |
| complete current-word Ward identities, full-spinor lifts through nineteen loops, and exact weighted-period combination reduction | `explore/circuit-general/forest-leibniz` | `python3 explore/circuit-general/forest-leibniz/run_checks.py --examples` |
| cubic forest local moments, source-complete series-parallel forest dispatch, and 128-loop fan Taylor coefficients | `explore/circuit-general/forest-moments` | `python3 explore/circuit-general/forest-moments/run_checks.py --examples` |
| arbitrary retained sources, exact bracket cancellation, five/six-loop quartic kernels, and nineteen-loop higher-valence moments | `explore/circuit-general/sourced-forests` | `python3 explore/circuit-general/sourced-forests/run_checks.py --examples` |
| exact series fibres, graph-rank support bounds, full-source determinant contraction | `explore/circuit-general/series-fibres` | `python3 explore/circuit-general/series-fibres/run_checks.py --examples --periods` |
| certified reciprocal reconstruction; complete six-loop K5 family fixtures | `explore/circuit-general/series-fibres` | `python3 explore/circuit-general/series-fibres/run_checks.py --reciprocal --k5-family` |
| determinant quantum source responses, auxiliary gauge contact, bulk scalar kernel, and spin selection | `explore/twisted-holography-N4/quantum_bulk_effects` | `python3 explore/twisted-holography-N4/quantum_bulk_effects/run_checks.py` |
| all boundary $Q_n$, bulk particle channels, and composite Ward targets | `explore/twisted-holography-N4/boundary_bulk_all_orders` | `python3 explore/twisted-holography-N4/boundary_bulk_all_orders/run_checks.py` |
| further twist, delayed genus-four bulk response, and higher-genus Ward tests | `notes/twisted-sugra-bulk-tests` | `python3 notes/twisted-sugra-bulk-tests/run_checks.py` |
| generic $K_5$ | `explore/circuit-general/k5` | `python3 test_q3.py`; `python3 check_ref.py` |
| 6d $(Q^2)_{\hbar^3}$, $(Q^2)_{\hbar^4}$ | `explore/physics/6d-nilpotency` | `python3 run_nilp.py 3 so5 b,b,b,b c,c,c,c,g1,g2 3 13`; `python3 run_nilp.py 4 so5 b,b,b,b,b c,c,c,c,c,g1,g2 2 23 --prime 2147483629` (~8 min) |
| hCS on $\mathbb C^3$ | `explore/physics/anomalies` | `python3 zeta3_identity.py`; `python3 check_sl23.py`; `python3 assemble_n3.py` |
| 3d $\mathcal N=2$ | `explore/physics/3dN2-supercharge` | `python3 test_q2.py u1q 4 1`; `python3 test_q4.py u1 6 60` |
| 11d two-loop defect | `explore/sugra-11d-qme/collaboration/current_complex` | `cd mixed_integration && python3 six_conserving_nodes.py --verify-exact`; `python3 one_loop_lift.py` |
| Ohm locality | `explore/circuit-general/locality` | `python3 check_locality.py`; `python3 check_locality_T1.py` |
| 5d CS, order $\hbar^4$ (trees + marked theta graphs) | `deepen/o3/higher_orders` | `python3 order_four.py` |
| one-loop anomalies of all holomorphic twists; vanishing theorems | `explore/taxonomy/one-loop` | `python3 supertrace.py`; `python3 -W ignore c4_s3.py`; `python3 -W ignore c4_s4.py` |
| 9d $[O_2]$, $\mathfrak{sl}_2$ exact, $\mathfrak{sl}_3$ counterterm | `explore/taxonomy/cs-class` | `python3 small_N.py 2 3`; `python3 o2_9d_slN.py 9` |
| holomorphic engine: LLC check, 4d N=2 lifts | `explore/taxonomy/qn-holomorphic` | `python3 n4_llc_check.py`; `python3 a_run_lifts.py 4dN2 sl2 fund 2 0 --flavour 1` |
| holomorphic–topological engine | `explore/taxonomy/qn-ht` | `python3 check_h1_vs_3dN2.py`; `python3 test_nilp.py 3d_su2N8 3 1` |

## Requirements

Python ≥ 3.10 with `numpy`, `sympy`, `networkx`; `python-flint>=0.9.0` for exact forest messages and sourced core periods; a C compiler for the `*.c` / `*.cpp` solvers. Scripts find the repository root through `.htp-root` or `HTP_ROOT`.

## Not included

Not included: intermediate data above 0.5 MB (pickles, SQLite, binary caches, the BCOV path-integral cache), apart from final period tables and complete exact certificates; copies of other authors' papers. `code/holography/census_io.py` and `explore/twoloop-universal/*formscheck*.py` call separate local projects.

## Resource limits

Long jobs in `subject/` run under `subject/atlas/guard.py --rss <MB> --wall <s> -- <command>`, which stops a job that exceeds its memory or time limit.
