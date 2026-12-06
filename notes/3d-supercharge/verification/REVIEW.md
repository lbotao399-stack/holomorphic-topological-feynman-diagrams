# Internal review of the spin-five calculation

Two internal reviews checked the explicit lifted product, the distinction between relative and absolute operators, the count of dual fields in the convergence argument, and the Chern–Simons comparison. The manuscript states the perturbative spectrum at fixed spin, zero monopole charge and zero level. At other levels its result concerns classical graded dimensions.

| Manuscript calculation | Replayed result |
|---|---|
| Two-loop integral, §2 | All 756 stored source polynomials, covering 17,856 coefficient slots. Current conservation also holds for two degree-seven insertions. |
| Absolute complex, §4 | All 30,272 classical columns rebuilt with the original Wick rules. The square cancels on every column. All 64 cohomology representatives and their two-loop images have been checked. |
| Lifted product, §4.1 | The diagonal projection of the image has the claimed coefficient. The two constant-ghost products reproduce the absolute rank-one arrows at charges three and six. |
| Relative complex, §4.2 | The constant gauge action was checked on 2,136 neutral cochains without constant ghosts. All 488 invariant columns pass the commutator check. The outgoing ranks are 3 and 1. The 32 absolute survivors have explicit closed lifts. |
| Level comparison, §5 | The polynomial chain inclusions, Smith factors and maximal-minor identities agree with the saved certificate. Four independent full-matrix evaluations agree, including the pure double-trace point. |
| Four-loop normalization, §6 | All 55 original-edge moments at degrees zero through two were reintegrated. Two independent Wick rows fix both coefficients and reproduce the direct tadpole magnitude. |

The LaTeX build resolves all references and citations. All ten rendered pages were inspected, including both graph figures and both rank tables. The following SHA-256 digests identify the reviewed files.

```text
de136c2220033023a96b08f8219ec0648edde1dcd814b73bf1304fae1328fe32  paper.tex
7724a3b2bd7a12c30c5bc124f9167c0d43d2a4129a4dff01beee89f678b75d51  paper.pdf
```

[Manuscript and replay commands](../README.md)
