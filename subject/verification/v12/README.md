# Independent review of the foundations, v12

Independent AI review of commit `15b8ec4d6eb324acbf64342cbb59eae8d5b0c54f`. All calculations in this directory use new local routines. None imports the evaluator, the graph engine, the previous verification libraries or the original check scripts.

| Statements reviewed | Derivation | Finite evidence |
|---|---|---|
| 4.1, 4.4, 4.7, 4.10, 6.1–6.2, 9.31, 9.40 | [Complementary minors, scalar integration by parts and dyadic bounds](heat.md) | [471 scalar integrations, 90 contact controls and 52,704 ordered heat selections](heat.log) |
| 5.2–5.9, 9.26–9.29 | [Exterior rank and the Pfaffian column in an orthonormal frame](vanishing.md) | [Both reflecting-wall coefficients from 64 images](heat.log) |
| §3, sourced reach in §7, boundary cycles and 10.9–10.10 | [Chordal completion and signed incidence ranks](graphs.md) | [3,960 source patterns, 2,044 image choices and 126 rooted classes](graphs.log) |
| 6.4, 7.3, 7.24, §8 through 8.21 with the stated imports | [Monomial convergence, costs and Fubini reduction](periods.md) | [18 core classes and all ten proposed unramified orders](periods.log) |
| 9.4–9.12, 9.33–9.41 | [Closed forms, Wick signs, reduction, marks and transport](bv.md) | [4,624 collapse channels and 84 signed composite identities](bv.log) |
| 9.13–9.23 | [Theta determinant, cubic parity, commuting Cartan inputs](cubic.md) | [81 Wick signs, 18 trace coefficients, 625 determinant tests and a nonzero trace-metric example](cubic.log) |

## Findings at the reviewed revision

* In 7.9 applying the forward star map twice does not invert it. The inverse divides the product of the other two triangle resistances by the sum of all three. The projective identity survives.
* In 8.11 the homogeneous linear determinant at $T=1$ applies before Gaussian averaging. Averaging lowers the degree by $n/2$. The printed auxiliary evaluation counts are consistent with this interpretation.
* In 9.18 and 9.23 an ordinary odd cubic and even pair satisfy the superspace hypotheses of 9.11 at odd $D$. The even-$D$ vanishing calculations are identities of alternating tensors. Identifying such a cubic with a BV interaction requires the correct parities.
* In 10.10 excluding degree-one roots on the wall loses 28 of the 126 admissible rooted classes in range. The tangential square kills the additional classes as well.

## Replay

Use Python 3.10 or newer with assertions enabled. Only the period check needs an extra dependency, python-flint 0.9.0. It reads the published edges and proposed orders from [RING.md](../../foundations/periods/RING.md). From the repository root run

```bash
set -e
set -o pipefail
d=subject/verification/v12
for check in bv cubic graphs heat periods
do
    python3 -B "$d/$check.py" | cmp - "$d/$check.log"
done
```

All five outputs were replayed byte for byte. The period check took 121 seconds in its first run with peak memory of 108 MB. These are finite reproducibility checks. The arbitrary-size arguments and their hypotheses are in the linked notes.

The review retains the imported hyperlogarithmic integration axiom in 8.16, the external wheel and three-point inputs where cited, and the source conventions for physical pairings. It does not extend the ten Fubini certificates to the eight excluded cores. The all-orders period construction, evaluator implementation, external paper benchmarks and D8 physics have separate review scopes. This is independent AI verification only. No external human referee is represented.
