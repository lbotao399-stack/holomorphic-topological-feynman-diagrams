# Independent review of the two-loop quantum line

9 December 2026. Internal mathematical and computational review; this is
not external peer review.

The reviewed result is the defining-representation straight Wilson line
in four-dimensional Chern--Simons theory, with the stated span cutoff,
full regulated propagator and zero first-derivative coupling. It is
accepted through the second-order derivative coupling and the complete
cubic crossing. No all-order diagram calculation is claimed.

## Original integral and finite prescription

The primary formula in Costello--Witten--Yamazaki I, equation (8.33),
explicitly pairs the six line orderings into three pairs. Its factor two
is therefore removed when the six original colors are retained
individually. Appendix E, equations (E.14)--(E.15), gives the three
positive scalar integrals with prefactor \(1/(4\pi^4)\) after converting
the complex volume form to the real one.

The middle scalar is independently evaluated by Feynman parameters and
by the four real radial chambers. They both give

\[
\frac1{36}+\frac1{12\pi^2}.
\]

The sum of all three is \(1/12\). Reflection and the separate parameter
integral give \(1/36-1/(24\pi^2)\) for each outer scalar. The exact
positive-series bounds check the middle integral without using its
claimed closed value as an integration input.

The six original color contractions give the complete anomaly

\[
\left(\frac{N^2}{72}+\frac{N^2}{24\pi^2}+\frac1{12}\right)[t_a,t_b].
\]

All trace terms cancel between their actual reflected domains. The
universal finite term is derived by an associative-algebra identity
followed by the adjoint Casimir contraction. The calculation does not
assume that an arbitrary representation admits a quantum line.

## Completeness of the variation

The regulated outer convolution has only the one-form
\(x\,dy-y\,dx\). Its product with the propagator from the same point
vanishes identically, for every positive Schwinger parameter. This
checks the adjacent-point faces before removing cutoffs.

The remaining graph census includes the two four-cycle attachment
types and the five-vertex graphs that the primary paper discards only
cohomologically. The latter have a full-degree product annihilated
by the common weighted Euler vector, hence zero before integration.
The triangle needs the complete propagator: the nonzero gauge-only
control detects omission of ghost terms.

For the four-cycle span face, the common Wilson translation must be
retained. Translating all bulk horizontal coordinates removes its
differential from the propagators; the external delta-supported field
supplies it. After integrating that translation, the full six
two-forms and the two scalar holomorphic inputs have exactly the
required degree. This resolves the possible error of taking a
line-contracted one-form on each edge prematurely.

The two full exterior polynomials reduce, after Wick contraction, to
determinants whose columns include the constant vector and both
grounded Green columns. Their exact linear dependence proves zero
at every positive parameter. Both endpoint orders and every external
vertex pair are retained. Contracted-edge terms also vanish by the
same full-form degree argument or by the full triangle identity.

## Coupling and crossing

The additional classical variation of
\(\hbar^2\gamma\partial_z^2A\) is
\(-2\hbar^2\gamma[\partial_zc,\partial_zA]\). The independently
integrated anomaly therefore determines

\[
\gamma=\frac{N^2}{144}+\frac{N^2}{48\pi^2}+\frac1{24}.
\]

Inserting it into either end of the original single exchange gives

\[
\frac1{z^3}
\left(\frac{N^2}{36}+\frac{N^2}{12\pi^2}+\frac16\right)
\left(P-\frac IN\right).
\]

This cancels exactly the earlier recorded difference between the
ordinary crossing and determinant fusion. Fusion is used only for
this final comparison. The complete six-permutation Yang--Baxter
calculation vanishes through order four; omission of the new coupling
restores the original nonzero tensor.

## Replay and bounded credit

The main session separately reran the full verifier successfully.
It checked all 29,334 finite matrix entries, the arbitrary-rank colors,
the independent scalar reductions, the regulated exterior contacts,
all attachment types, 64 generic Gaussian identities and 192 exact
grounded-matrix identities. The deterministic receipt is
[checks.json](../../explore/line-defects/4d-cs-crossing/quantum-line/checks.json).
The proof and replay are in the
[quantum-line directory](../../explore/line-defects/4d-cs-crossing/quantum-line/README.md).

Award **A4 +1/8**, from 3.625 to 3.75, for the independently derived
quantum coupling and the resulting complete cubic quantum crossing.
There is no repeated credit for the earlier ordinary graphs, no A1
credit, and no manuscript or external-review credit. Higher orders,
other defect families and the original finite-closure gates remain open.
