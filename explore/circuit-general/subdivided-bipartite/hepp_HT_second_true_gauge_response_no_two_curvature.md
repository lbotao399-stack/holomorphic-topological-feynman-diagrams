# Second true gauge response: independent two-curvature words cancel

Work in the same oriented finite-cutoff HT wheel algebra with ordinary color matrices and smooth compact sources. This note is algebraic and only needs the graded differential and cyclic trace; it does not assume a flat source or assert a full boundary cutoff theorem for this response. Fix a degree-one connection V with curvature C=dV+V², write D=d+[V,·]_graded, and take fixed even gauge parameters F,G. A true variation is δ_G V=D G, not an arbitrary perturbation by a two-form. Its curvature changes covariantly, δ_G C=[C,G], and Bianchi gives DC=0.

Let P be the integrated heat propagator, K=dP, and L=(I+PV)^(-1)P=P(I+VP)^(-1). Then L is odd and
H:=D L=I+A+E,    A:=L C L,    E:=(I+PV)^(-1)(K−I)(I+VP)^(-1).
This follows by differentiating the resolvent (the same identity behind the single bulk-curvature Ward splitting). At finite cutoff the source-dependent first gauge response of the log wheel, divided by the shared normalization, is U_F+Str(E F), where U_F=Str(A F); a source-independent formal Str F is omitted. Compact localized graded traces permit integration by parts with D, since the extra graded color commutator has trace zero.

## Explicit second-response algebra

Let X=L G L, an even operator. Direct variation gives δ_G L=−L(DG)L. By differentiating X,
δ_G L = D X − H G L + L G H.
Write W_A=−A G L+L G A and W_E=−E G L+L G E. The latter formula separates into D X+[L,G]+W_A+W_E. Differentiate U_F with F fixed. The [L,G] terms and δ_G C combine to [A,G] exactly.

The terms containing D X combine, by D integration by parts and DC=0, to
Str((H C X−X C H)F+(X C L−L C X)DF).
The explicit terms involving W_A in the two propagator positions are
Str((W_A C L+L C W_A)F)
=Str((L G A C L−L C A G L)F).
The part of (H C X−X C H) containing A is A C X−X C A = L C A G L−L G A C L, the EXACT opposite. Thus the putative pair of independent two-curvature/two-scalar words cancels before any time limit or orientation relation. In particular one cannot keep the term from differentiating the effective homotopy and drop the matching term from Bianchi/integration by parts.

An explicit expression for the remainder is
δ_G U_F =
Str(([A,G]+[C,X])F+(X C L−L C X)DF)
+Str((E C X−X C E+W_E C L+L C W_E)F).
The first line is linear in the explicitly named curvature and involves DF as a degree-one vertex, not another curvature. The second line has one curvature and an explicit heat defect. The omitted derivative of the first-response heat term is also entirely a heat defect: δ_G E=−L(DG)E−E(DG)L, by differentiating its two resolvents. These algebraic formulas concern finite positive cutoffs; setting E to zero is conditional on the relevant heat-defect limits in a specified analytic class.

For independent fixed parameters F,G the actual gauge vector fields also obey [δ_F,δ_G]V=D[F,G], by the derivation rule and Jacobi. This provides the matching antisymmetric second-response consistency relation. Along a genuine finite gauge orbit the curvature is conjugated, not supplied as an independent variation. In particular a direct (not integrated-by-parts) expansion of any number of such orbit derivatives of the single-curvature first response still contains one explicit C; a second one manufactured by resolving a covariant derivative must not be mistaken for a freely inserted curvature. The exact cancellation displayed above is the rigorous second-response statement.

The two-curvature/two-scalar compact trace in hepp_HT_two_curvature_reversal_selfdual_limitation.md is an independent orientable source diagnostic and can be nonzero. It is not generated as an uncanceled contribution by this second gauge response. This distinction uses Bianchi/covariance, not a new color symmetry or a claim about physical anomaly freedom. Wall-dependent source terms and analytic cutoff limits for general second variations are outside this note.
