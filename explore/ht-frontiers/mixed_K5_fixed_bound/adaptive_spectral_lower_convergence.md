# A monotone convergent adaptive lower for the fixed mixed K5 period

This is a real, global-in-the-limit lower-bound construction for the
already audited positive spectral expansion of canonical input
2244343341. It does not use the complex tube, extrapolate a previous
grid result, or claim a newly implemented adaptive endpoint.

For a spherical mode n retained in the accepted direct lower,
the positive weight splits into three one-site measures, and the
three pair factors have affine Lorentz arguments. For ordinary pair
factors use positive multiples of
\[
 F_n(A,B)=H(1-A,B)^{-n-1},\qquad H(q,c)=q+\sqrt{q^2-c^2}.
\]
For the half edge the corresponding factor is
\[
 G_n(A,B)=\mathbb E_{\rm arcsine}\!
       [t^n H(1-tA,tB)^{-n-1}] .
\]
All factors are positive in the interior of their domain. The
larger context, normalization, and positivity of the mode expansion
are those of the [archived variance lower](ht_mixed_K5_spectral_directional_variance_lower_v2_replay_20261221.cjs), not an assumption of
positivity for every HT diagram.

**Exact local convexity, no Hessian numerics.** On the Lorentz cone
\(q>|c|\) the positive homogeneous function
\(\sqrt{q^2-c^2}\) is concave (its Hessian is negative semidefinite
with radial kernel). Therefore \(H\) is positive concave,
\(-\log H\) is convex, and each ordinary pair factor is log-convex.
For the half edge each fixed-t integrand is log-convex in the same
affine variables. Positive integration preserves log-convexity
by Hölder, so \(G_n\) is log-convex as well. The product of all
three pair factors, as a function of the six pair arguments
jointly, is log-convex and hence convex. No independence of the
pair arguments is assumed: shared vertices generally make them
correlated.

For a product of three site cells \(C_1\times C_2\times C_3\)
let \(m_i\) be the exact one-site mass and \(Z\) the six joint
affine pair arguments under normalized conditional site measures.
The basic enclosure of the associated nonnegative integral is
\[
 L(C_1,C_2,C_3)=m_1m_2m_3\,F(\mathbb E Z).
\]
This is Jensen for the **joint** product. Independence of the
three conditional site draws is used only to compute each pair
mean: the pair dots are products of site first moments, as in the
accepted exact replay. Thus refinement in any site coordinate only
requires updated one-site means and masses, not multivariate moments
of each pair edge. For truncated approximate moments use directed
intervals and the previous monotone pair evaluation (no statistical
confidence).

**Monotone adaptive increase.** Split any product leaf into finitely
many disjoint product children; by the law of total expectation,
their normalized mean vectors average back to the parent mean.
Apply the convexity of F at those vectors. The sum of their exact
basic Jensen bounds is at least the parent's basic bound.
Outward arithmetic might hide a small improvement; keep the maximum
of the certified parent and the downward-rounded sum of certified
children. Existing optional Hessian credits are also valid lower
bounds but are not claimed to be individually monotone under
refinement; keeping the parent's certified value handles this
without unsafe subtraction. To incorporate optional credits and
avoid overlap, maintain a tree of disjoint domain leaves, and
propagate max(parent credit, sum of child certificates) upward.
Different modes can be refined independently because their overall
weights are nonnegative. This supplies a mathematically safe
budget scheduler: e.g. prioritize a likely large child-parent
gain by a cheap midpoint estimate but credit only the directed
one-site calculations. No global full-grid finer contraction is
intrinsic to a locally targeted update.

**Convergence guarantee.** First restrict to compact interior site
sets where the one-site densities are integrable. A sequence of
nested product partitions with mesh tending to zero makes
conditional means converge pointwise (or a.e. for the measures)
to the actual pair arguments; on compact subsets of strict
Lorentz interior the functions above are continuous. Sets of exact
degenerate collisions have zero site product measure. If necessary
ignore any cell where continued finite arguments cannot yet be
enclosed; every strictly interior point is eventually covered.
The basic directed moment error can be sent to zero by local
microquadrature. Positivity and Fatou imply convergence from below
of the monotone exact Jensen sums to each compact mode integral.
Exhausting site space by compact sets and increasing the number
of included nonnegative modes gives convergence to the positive
spectral sum by monotone convergence. Finite global mass of an
unweighted original site is not required; the full physical
integral is finite by the separately audited upper. This is an
adaptive convergence proof for the fixed real lower, not a
numerically measured convergence rate or a claim that a specific
finer implementation has completed.
