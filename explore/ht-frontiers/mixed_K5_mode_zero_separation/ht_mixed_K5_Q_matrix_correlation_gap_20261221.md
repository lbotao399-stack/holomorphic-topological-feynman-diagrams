# Rank-eight projected mode-zero contraction: a priori correlation-gap test

This note concerns the corrected canonical fixed mixed \(K_5\), with
ordinary edges x-y and x-u and half edge y-u. It gives a finite sufficient
test and a small-cell diagnostic, not a new whole-period endpoint.

## Finite test, no six-dimensional integration and no signed eigenvectors

Normalize each positive site-cell measure to mass one (restore the product
of masses at the end). For any positive separated pair envelopes \(E_{ij}\)
used as upper bounds, let \(T_{ij}:L^2(\mu_j)\to L^2(\mu_i)\) have kernel
\(E_{ij}\). Define \(S_{ij}=\|T_{ij}\|_{\rm HS}^2=\int E_{ij}^2\), and
\[
 e_{ij}=\tfrac12\left(S_{ij}^2-\operatorname{tr}
                  (T_{ij}T_{ij}^*)^2\right).
\]
These are the sum of the eigenvalues and the second elementary symmetric
function of the eigenvalues of \(T_{ij}T_{ij}^*\), respectively. Thus
\(\|T_{ij}\|_{\rm op}^4\le S_{ij}^2-2e_{ij}\). For any edge \(i j\),
the trace inequality gives
\[
 \int E_{xy}E_{yu}E_{ux}
 \le (S_{ij}^2-2e_{ij})^{1/4}(S_{ik}S_{jk})^{1/2}.
\]
Indeed \(|\operatorname{tr}ABC|\le\|A\|_{\rm op}\|BC\|_1\le
\|A\|_{\rm op}\|B\|_{\rm HS}\|C\|_{\rm HS}\), and the trace-square of the
positive matrix bounds its largest eigenvalue squared. This also follows
from the exact identity \(e_{ij}=\tfrac14\mathbb E[(E(X,Y)E(X',Y')-
E(X,Y')E(X',Y))^2]\), with independent primed site variables.

If \(U_{ij}\) instead denote the stronger directed pair-*square* bounds for
the actual kernels, the new sufficient comparison is
\[
      (S_{ij}^2-2e_{ij})(S_{ik}S_{jk})^2
                   < (U_{ij}U_{ik}U_{jk})^2.
\]
Use only directed endpoints in this test; e.g. form the trace-square
directly for the first factor rather than subtracting rounded numbers.
In exact arithmetic one may use \(\min(S_{ij},U_{ij})\) in the ordinary
Finner comparator; the same sufficient test applies after replacing its
right-hand factors accordingly. The actual signed Q trace may beat Finner
even if this sufficient test fails: the latter sees nonseparability of one
edge but not mismatch of their dominant site directions.

For a rank-r pair representation \(E_{ij}=\phi_i^TQ_{ij}\phi_j\) and
\(M_i=\int\phi_i\phi_i^T\), form \(Z=Q_{ij}M_jQ_{ij}^T M_i\).
Then \(S=\operatorname{tr}Z\) and \(\operatorname{tr}(TT^*)^2
=\operatorname{tr}Z^2\), including singular Gram matrices. Cache \(M_i\)
once per site cell and \(Q_{ij}\), \(Z\) or scalar diagnostics once per
pair of site cells. This costs \(O(r^2(n_x+n_y+n_u+
n_xn_y+n_yn_u+n_un_x))\) storage and no triple-cell evaluations for the
certificate's pair quantities. In this fixture the interpolation Q is
diagonal; both \(QM_jQ^T\) and the trace of \(Z^2\) after dense multiplication
can be evaluated without any spectral solve. The final triple visit is
still needed, but two pair products can be cached or streamed. In particular
for upper-only evaluation the screening cap or existing Finner charge may
be used on every triple where full interval trace is not worth evaluating;
either is a separately justified upper on identical support. This is not a
guarantee of reduced worst-case total work.

## What gives a second-order gain on genuinely small off-diagonal cells?

Suppose all actual pair factors \(k_{ij}\) extend positively with bounded
third derivatives to a neighborhood of the current center triple,
away from any angular collision or rim. For shrinking independent cell
laws choose centers at their *actual weighted means*, write
\(\xi_i=p_i-\mathbb E p_i\), set
\(\Sigma_i=\mathbb E \xi_i\xi_i^T\), and \(|\xi_i|\le h\).
At the centers define \(g_{ij,i}=\nabla_i\log k_{ij}\). Exact continuum
Finner has the following local leading relative slack:
\[
 \log\frac{\prod_{i<j}(\mathbb E k_{ij}^2)^{1/2}}
               {\mathbb E(k_{xy}k_{xu}k_{yu})}
 = \frac12\sum_i (g_{ij,i}-g_{ik,i})^T\Sigma_i
                    (g_{ij,i}-g_{ik,i}) +O(h^3).
\]
The implicit constant is uniform on compact collision/rim-separated sets
with fixed positive lower bounds and derivative bounds; it does not
require symmetric site distributions. To verify, Taylor expand each
\(k_{ij}/k_{ij}(0)=1+\ell_{ij}+q_{ij}+O(h^3)\),
where \(\ell_{ij}=g_{ij,i}\cdot\xi_i+g_{ij,j}\cdot\xi_j\).
The Finner logarithm contributes \(\sum \mathbb E q_{ij}
+\tfrac12\sum\mathbb E\ell_{ij}^2\); the joint logarithm contributes
\(\sum\mathbb E q_{ij}+\sum_{a<b}\mathbb E\ell_a\ell_b\).
Cross terms between distinct sites are zero by weighted centering and
product measure. Collecting terms on each common site yields the formula.

Consequently true Finner slack is strictly order h² if a common-site pair
of log gradients has a nonzero difference and \(\Sigma_i/h^2\) is bounded
below there. Moment/rounding refinement alone is *not* a proof the rank-8
scheme beats directed Finner: the pointwise corner envelope bias itself
is ordinarily order h². To guarantee a win for a proposed refinement rule,
certify that its total same-support excess relative to exact joint trace
has leading coefficient below this covariance expression (or certify the
finite test above, or directly compare the upper outputs). Conversely,
rank one is not a no-gain obstruction: if \(E_{ij}=a_{ij,i}a_{ij,j}\),
all single-edge \(e_{ij}=0\), but differing common-site factors give strict
Finner slack by scalar Cauchy--Schwarz and generally the same h² term.
If all common-site log gradients match, the h² diagnostic vanishes; no
second-order win follows. This explains why a rank-only screen can miss
exactly the useful off-diagonal correlation effect.

An explicit uniform finite remainder follows simply by bounding the
third-order directional derivatives of the normalized edge functions along
the cell segments, expanding products with the bound on each such Taylor
remainder, and using \(|\log(1+v)-v|\le v^2/(2(1-|v|))\) for |v|<1.
No such remainder, archived replacement, or new period endpoint is
asserted here. The separate midpoint-moment fixture gives a finite
verified actual example rather than relying on this local diagnostic.
