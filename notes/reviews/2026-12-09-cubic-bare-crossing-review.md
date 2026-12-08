# Independent review: the complete ordinary cubic Wilson crossing

Reviewed the two new derivations in
`explore/line-defects/4d-cs-crossing/individual-bulk/`, their two exact
replays, the earlier original-propagator calculation in `cubic-trace.md`,
and the all-angle exchange result. Both replays passed independently on
2026-12-09 (Asia/Shanghai). No fusion equation was used to fix an integral.

## Endpoint chambers and scalar normalization

The line-contracted propagator numerator is independent of the tangent
endpoint coordinate. Thus the old elimination of those coordinates can
be repeated with the ordering indicators retained. In particular, it
does not lose numerator terms that were odd only in the unrestricted
integral. Integrating the common endpoint coordinate leaves the stated
independent noises with variances `1/(2Af)` and `1/(2Bg)`.

The eight displayed covariances follow from the original two-dimensional
Gaussian matrix. The signed quadratic Gaussian moment follows by two
integrations by parts, including the two diagonal delta-derivative terms.
The simultaneous sign reversal kills the single-sign terms and gives the
factor `1/4` in each chamber. The vertex-label factor `1/2!` cancels the
two equivalent labeled chambers, giving one of each stated coefficient.

As an independent normalization check, at a perpendicular crossing the
two normal/tangent Gaussian pairs separate. The product of their signed
first moments is exactly `-sqrt(ABfg)/[C(k+Af)(k+Bg)]`. The remaining
original integral reduces to

\[
-\frac1{8\pi^2z^3}\,
2\int_0^1\frac{-v\log v}{1+v}\,dv
=\frac1{z^3}\left(\frac1{48}-\frac1{4\pi^2}\right).
\]

This check uses neither the angular correlation marginal nor fusion.
The original-measure rational enclosures at two acute angles and their
reflections also passed. The general proof retains a uniform integrable
bound for every fixed transverse angle; the endpoint limits use bounded
convergence in the final normalized correlation measure.

## Full colors and the remaining topologies

Expanding the two cubic commutators and contracting the inverse trace
pairing gives `2P-2NI` and `(2-N^2)P-NI`. Each has full trace
`-2N(N^2-1)`. Combining these with the two chambers recovers the earlier
traced result exactly, including at a perpendicular crossing.

The complete propagator-form convention is supported by Costello,
Witten and Yamazaki, *Gauge Theory and Integrability, I*,
[arXiv:1709.09993v2](https://arxiv.org/pdf/1709.09993v2), equations (4.5),
(8.26) and Section 8.5.1. The latter explains the matching geometric and
field/color signs. It is essential here to retain the whole propagator
form and its endpoint form degrees.

All internal numerators have the common weighted relative Euler vector
in their kernel. On a triangle their product would be a top form in six
relative partial-form directions. Horizontality therefore forces zero;
polynomiality extends the identity across the coincidence locus.
At each bulk vertex with one external gauge field, the internal degree
is two. There are exactly three compatible sectors: the gauge loop and
the two oriented ghost loops. Their individually nonzero exterior
coefficients cancel. This establishes a full field-valued zero before
color contraction, rather than a trace-level cancellation.

For the four-vertex graph, five propagators have degree ten in nine
relative directions. This gives zero before integration. Finite heat
cutoffs preserve the numerator, so the proof does not replace a
singular limiting integral by an unregulated zero. The exact replay
rejects omission of the ghost terms at all five nonzero gauge controls.

The cubic order relation `m+v=6`, the vanishing of parallel propagators,
tadpoles, same-line double attachments and normalized vacuum components
exhaust the remaining ordinary graphs. The finite enumeration agrees
with the analytic classification. No additional ordinary cubic
topology can supply the residual below.

## Scope and independent Yang--Baxter diagnostic

The directly integrated ordinary crossing differs from determinant
fusion by

\[
z^3[\hbar^3](R-R_{\rm bare})
=\left(\frac{N^2}{36}+\frac{N^2}{12\pi^2}+\frac16\right)
\left(P-\frac IN\right).
\]

Its full trace is zero. Consequently the former trace agreement could
not establish equality of the two untraced operators. The new result
correctly retains this distinction. CWY Sections 8.1 and 8.2.1 identify
the quantum modification of Wilson jet couplings as a separate issue.

Dividing the bare permutation coefficient by its identity coefficient,
then shifting to the framed spectral variable, gives
`hbar/u -(N^2/36+N^2/(12pi^2)+1/6)hbar^3/u^3` through cubic order.
Substitution in the scalar permutation Yang--Baxter relation gives
the reported nonzero fourth-order tensor defect. Unknown fourth-order
two-line coefficients cannot change that diagnostic, since the scalar
relation is quadratic and starts at order two.

The proposed second-derivative line coefficient is explicitly a
necessary matching value. It has not been independently computed from
the quantum gauge variation and earns no credit as a completed quantum
line counterterm. The accepted new result is the complete ordinary
cubic graph calculation, including the individual ordered bulk
integrals and their full color operator.

No scientific defect was found in that bounded claim.
