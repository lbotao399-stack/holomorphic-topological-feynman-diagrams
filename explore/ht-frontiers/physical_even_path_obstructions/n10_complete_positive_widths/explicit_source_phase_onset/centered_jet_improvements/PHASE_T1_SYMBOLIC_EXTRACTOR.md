# Single-output signed extractor for the pure quadratic linear-source jet

Use the notation in README.md, except use \(\ell\) for the number of mixed pairs and keep \(b\) as the old return resistance. For \(k=1\) form only
\[
G_{\ell,1}(b)=\frac{-(-1)^\ell 2^\ell}{b^\ell(a+bd)^5}\sum_{\rm signed\ masks}
 \mathrm{marked}_{2\ell}(b)\, [\Lambda]\mathrm{currents}(b,\Lambda).
\]
Thus \(G\) here already has the \(Q=-F\) convention and the reduced pairing sign/count; do **not** apply those factors again. The sole packets required are \(g_{\ell,n}=[b^n]G_{\ell,1}\) for \(0\le\ell\le4\), \(n=\ell,\ell+1,\ell+2\): at most 15 signed packets. Valuation gives \(n\ge\ell\) on the linear-source channel, and higher powers do not reach the target after return integration. All signs are retained before any absolute envelope or division. The original two-jet method retains the first two of these per sector, but the archived combined linear-jet tensors alone do not record every individual packet and do not contain the third one.

For one raw \(b^n\) term use \(s=bJ/(1+bJ)\), \(J=d/a\). The compact form includes \(s^n(1-s)^{r+1/2+6-n}ds\), so the cleared Beta multiplier, before normalizing by powers of \(r\), is
\[
 n!\,(r)_{\rm fall,\ell}\prod_{j=0}^{5-n}(r+3/2+j).
\]
The product is empty for \(n=6\). This is exactly obtained also by binomially expanding the compact \((1-s)^{6-n}\) against the separate compact Beta buckets. The raw pure source multiplication by \(r s_{\rm src}\), followed by \(r^{-7}\), gives initial \(t^{n-\ell}\), so the quadratic coefficient is extracted by
\[
 W_{\ell,n}=n!\,e_{2+\ell-n}(-0,-1,\ldots,-(\ell-1),3/2,5/2,\ldots,13/2-n).
\]
The positive-shift list is understood as \(3/2+j\), \(0\le j\le5-n\); the negative list is empty for \(\ell=0\). The independently expanded compact-bucket identity is checked in t1_symbolic_extractor_weights.py. In each row by increasing \(n\), the exact table is:
\[
\begin{pmatrix}
925/4&35/2&2\\
235/2&24&6\\
79&39&24\\
-33/2&24&120\\
-222&-540&720
\end{pmatrix}.
\]
Consequently the single old numerator to integrate in the same measure and normalization as the existing two-jet release is
\[
\mathcal N(\mathbf x)=\sum_{\ell=0}^4\sum_{n=\ell}^{\ell+2}
 W_{\ell,n}\,a^{4-\ell+n}d^{6-n}g_{\ell,n},
\qquad
T_1=10^{28}\int_{(0,\infty)^4}\frac{\mathcal N(\mathbf x)}{a^{23/2}d^7}\,d^4\mathbf x.
\]
This follows by the same denominator clearing as the first-jet proof: \(a^{4-\ell}\) times the raw bucket factor \(a^n d^{6-n}\). A factor 4 can clear all rational weights; divide the final directed result by 4 if using that factor.

## Implementation plan (no degree search and no new integral run)

1. Keep formal source only modulo \(\Lambda^2\); propagate the old adjugate/current recurrence already checked by drift_jet_suffix.cjs. On a marked mask, differentiate only the single distinguished-return branch if applicable. Factor out the ordinary compulsory \(b\)'s before truncating. Keep order at most two in the remaining \(b\) variable, using ordinary truncated convolution in place of the previous two-coefficient product. There are three integer registers per source degree instead of two. For each sector collect \(N_i=[b^{\ell+n_0+i}]\sum\mathrm{sg}\,\mathrm{marked}\,[\Lambda]\mathrm{currents}\), where \(n_0=\ell\) and \(i=0,1,2\); equivalently form the three coefficients of the signed sum after division by \(b^{2\ell}\). Include the sign/count exactly once.
2. Divide this jet by \((a+bd)^5\). Before the common sign/count, the third coefficient is \((a^2 N_2-5ad N_1+15d^2 N_0)/a^7\), following \((1+x)^{-5}=1-5x+15x^2+O(x^3)\); the first and second are already checked recipes. Apply the weight table and sum **before** bounding or integrating. Use exact divisibility assertions. Future held-out checks can replay at eight b values and compare only this signed projected stack; no production source grid is needed for those tests.
3. If future integration is authorized, the same direct old-degree bound applies: \(g_{\ell,n}\) is separately degree at most \(6+\ell\), so \(a^{4-\ell}g_{\ell,n}\) has degree at most 10. Aggregate into the seven raw n buckets first; interpolate those degree-10 buckets on **one** old-geometry lattice (11^4 points if no recoverable third-jet cache), multiply on the exact control grid by \(a^n d^{6-n}\), and add. Do not interpolate the degree-16 final numerator directly on a 17^4 lattice. Both the original and the finite signed sum use the already pinned denominator and degree-16 moment layout, so no new Gaussian moment tensor is needed. Only one output and one certified envelope are required, not a joint all-source or all-loop grid. No claim is made that the published first-jet aggregate uniquely reconstructs these missing third-order packets, nor that no other archived raw stack might contain them.
