# Universal signed hexagonal sixth prefactor: the lower-phase terms vanish

This completes the signed physical leading coefficient at hexagonal geometric ties of the equal-norm reflection-odd scalar torus family. Notation and fixed-shape scope are as in hepp_HT_torus_reflection_universal_hex_minimal_S6.md. In particular \(P=|a+b|^2,Q=|a-b|^2\) are scalar source norms in the normalized reciprocal frame, \(p=(a+b)_x,q=(a-b)_x\), and \(d=\kappa(a-b)\).

The complete distinct-node S6 lower phase polynomials are
\[
[K^0]S_6=-\frac{5005}{4096}\kappa pq,\qquad
[K^2]S_6=\kappa pq\left[\frac{46585}{216}(p^2+q^2)-\frac{554995}{5184}(P+Q)\right].
\]
This adds to the exact \(K^4\) coefficient in hepp_HT_torus_reflection_top_Watson_harmonics_general.md and determines the full S6. By the same angular calculation as S4/S5, the terms written here have only spins two and four and **vanish in the full three-pair hexagonal sum**. No use of transcendence is needed for the resulting universal signed coefficient. The same sparse QQ(i) replay is extended to weighted order \(r^{12}\), with the variance exponential using the square root through \(r^{14}\). For m2 the relative h² factor means one must retain its internal order \(r^8\) at S6. Its lower K sectors receive only the unshifted multiplier and its first \(u=\rho^2\) derivative; the \(u^2\) multiplier enters only K⁴ and was included independently in the top-phase proof.

Thus for a nonmatching-source hexagonal shortest shell with all three pairs unmatched, the signed physical contrast is
\[
C(\rho;Q_\mathrm{Gram})\sim
-\frac{1093\kappa\pi}{11664\lambda^{9/2}}
\sqrt{PQ}(3P-Q)(P-3Q)\sin(6\theta)
\,\rho^{13/2}e^{-2\pi\lambda/\rho}.
\]
Here \(\theta\) is the reference reciprocal angle in the source-eigenaxis frame used in the top harmonic proof; each of the three shell pairs gives the same sine. Nonmatching means \(P\ne3Q,Q\ne3P\). The sine does not vanish for a fully unmatched geometric hexagonal shell, because its vanishing would make the exchange reflection a lattice mirror. For the nonmatching two-pair square the already completed S4 formula similarly gives
\[
C(\rho;Q_\mathrm{Gram})\sim
\frac{121\kappa\pi}{243\lambda^{5/2}}
\sqrt{PQ}(P-Q)\sin(4\theta)
\,\rho^{9/2}e^{-2\pi\lambda/\rho}.
\]
On the matching-source axes the exact cyclic averaged kernel vanishes, and on all other nontrivial shells the nonzero leading signed coefficient is the earlier S2 sum over first unmatched reciprocal pairs. This classifies the leading real contrast throughout the stipulated reflection-odd family. It does not assert a general hierarchy at arbitrary higher Watson orders.

## Standalone exact lower-phase S6 replay

Standalone [exact lower-jet replay](verify_reflection_hex_signed_S6.py).