# Independent exact tensor cross-validation

The antecedent three-stars proof in GitHub commit 403924702da7049956d761ae986c74abd5cc41fb already establishes the whole four-generator scalar span at every integer q ≥ 3. The tensor route is an independent evaluation method, not priority for either the span or the existence of an exact evaluator. The shipped q3–q5 reference tables also contain the q3/q4 controls. The q6 witness was evaluated from scratch by both methods, without reading any q6 target coefficients.

The repository's triangle/plane algorithm evaluated the q6 index tuple (1,5,1,1,1,3,5,3,5,5) in the script's explicit edge order. It produced 3256 combined plane rows, no residual diagonal terms, and coefficients -8813712709/9415255449600, 2400641/1362160800, -109/210210 in (1,zeta(3),zeta(3)^2), exactly matching the negative-polynomial-line tensor-chain route. To run in a pure-SymPy environment, the exact replay below substitutes a SymPy multivariate QQ adapter for unavailable FLINT and uses the published ordinary simple-pole table (rather than recomputing its primitive). Both q3 controls and the q4 IBP control printed the expected values, and q6 agreed term by term. Python exit 0.

Tensor-screen census extension: q7 has 186052 labelled positive Schwinger index tuples with two nonnegative endpoint deficits; 184318 have a sufficient-arm certificate and all 1734 (150 graph symmetry orbits) of the remaining pass an exact screened tensor reduction. For q8, the counts are 665554, 655664 and 9890 (849 orbits) respectively. Pure-Fraction sparse polynomial replay exited 0. This is finite evidence through q8, not a proof of all-q coverage and not a new zeta constant.

## Reproduction

From the repository root:

```sh
node explore/circuit-general/k33e-nonpositive-stars/period_tensor_q78_enumerate.js explore/circuit-general/k33e-nonpositive-stars/period_tensor_q78_replay.py
python3 explore/circuit-general/k33e-nonpositive-stars/period_tensor_q78_replay.py
python3 explore/circuit-general/k33e-nonpositive-stars/period_tensor_historical_replay.py explore/circuit-general/three-stars
```

The enumerator recomputes positive integer tuples and compares every raw exceptional orbit and multiplicity against the Python data, rather than just comparing totals. The induced-set convergence gate is sufficient: split an edge subset into connected components and compare each proper component to its induced graph; a connected proper subset spanning all six vertices passes directly from the total degree and strict positivity. The Python replay checks every exceptional orbit by explicit rational polynomial reduction, with the reference exponents and topology held fixed. The historical replay imports the existing triangle/plane routines from the supplied path and uses the established ordinary simple-pole table, not fitted target values. Its output is independently compared to the tensor-chain formulas in [TENSOR_CHAIN.md](TENSOR_CHAIN.md).
