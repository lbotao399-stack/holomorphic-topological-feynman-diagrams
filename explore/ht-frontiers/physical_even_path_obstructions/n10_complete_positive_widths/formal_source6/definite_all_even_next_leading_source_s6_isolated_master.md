# Isolating the next leading complete all-even source coefficient with a two-b lattice

Use the normalized \(Q=-F\) convention. Work with the **pure** source polynomial \(R_r(\xi)=\sum S_k(r)\xi^k\), before cube averaging; raw ξ is the original charge-unit variable. Since \(\deg S_6\le1\), the coefficient of z⁶ in \(\mathcal R_\infty(z)\) is \(S_6(1)-S_6(0)\). This reduces to an isolated formal r=0 coefficient plus the already certified pure r=1 coefficient; there is no new all-r source lattice. The r=0 symbol means evaluation of the normalized degree-one **coefficient polynomial** only, never a claim about a physical zero-path graph.

At r=0 only the s=0 (no mixed old/new match) sector survives \((r)_{\underline s}\). The sixth pure source degree has compact return terms \(\theta^5 C_5+\theta^6 C_6\) by formal valuation and degree bounds. Use the actual r=1 s=0 original signed no-mixed matching formula to represent this r-independent sector after the pairing/parity removal: its new–new physical covariance is \(-\theta\), and the r-independent extra minus in \(Q=-F\) means this r=1 sign is the one needed. There is no hidden \((-1)^r\) factor in the formal extension.

Let \(D=a+bd\) and \(\theta=ba/D,Q_0=a/D\). The original raw b numerator B after the exact common \(bD^5\) division (pure coefficient; no \(\Lambda\)-moment or denominator 1260 enters) satisfies
\[
 B(b)=b^{-1}D^{13-5}(\theta Q_0)(C_5\theta^5+C_6\theta^6)
     =a^2D^6(C_5\theta^5+C_6\theta^6).
\]
Hence
\[
 B(b)=b^5 B_5+b^6 B_6,\quad C_5=B_5/a^8,\quad
 C_6=(B_6-(d/a)B_5)/a^8.
\]
Values at b=1,2 yield \(B_6=B(2)/32-B(1)\) and \(B_5=2B(1)-B(2)/32\). The replay checks b=3 held out on a deterministic subset of the original 8^4 exact old nodes, and separately checks the covariance construction at the independent compact q=θJ=1/2 point. This b degree is proved symbolically; additional samples verify implementation only.

The formal r=0 Beta-cleared factors at compact powers 5 and 6 are \(5!(0+3/2+6)=900\) and \(6!=720\). Thus the pure sixth coefficient density contributing \(S_6(0)\) is exactly
\[
 a^{-3/2}(900 J^{-6}C_5+720J^{-7}C_6)
 =\frac{720 a B_6+180 d B_5}{a^{7/2}d^7}.
\]
For the physical r=1 s=0 contribution, the first compact factor is \(1020\) instead of 900, producing raw \(300dB_5+720aB_6\) over the same denominator. This equals the independent original-b Beta formula multiplied by the verified \(\mathcal D(1)=(5/2)_7\): at ν=19/2, its raw weights satisfy \(\mathcal D(1)B(6,7/2)=300\) and \(\mathcal D(1)B(7,5/2)=720\). This is one independent normalization check, alongside actual r=1 full pure source coefficient anchored to the original tensor.

To compare the previously integrated r=1 coefficient in \(t=\xi/1000\), multiply this raw density by \(1000^6\): its integral is \(S_6^{(t)}(0)\). The physical r=1 input is \(S_6^{(t)}(1)=\mathcal D(1)r_6^{\rm old}\), where \(r_6^{\rm old}\) is the pure sixth coefficient of the complete r=1 stripped tensor. Then \(S_6^{(t)}(1)-S_6^{(t)}(0)\) is the scaled source limiting coefficient when its argument is \(\xi/(1000r)+y/1000\); divide by \(1000^6\) for the coefficient of raw z⁶ in the earlier definition.

The degree cap \(\deg_{X_i}B_5,B_6\le7\) follows from the original own-width ledger, D^5 univariate degree, and the fully signed s=0-only identity (it follows coefficientwise from the fourth-degree falling-factorial signed cancellation in r). The numerator \(720aB_6+180dB_5\) has individual degree at most 8. This carries the same compact Jacobi exponent \(7/2+7-8-2=1/2\). For use with the already certified numeric runner one can multiply by \(a^5\) and retain the exact degree-13 over \(a^{17/2}d^7\) common convention; determinant alignment or lower-degree simultaneous proof remains exact. This is an arithmetic finite master calculation, not prediction of full scaled source root topology by itself.


## Completed exact certificate and two coordinate conventions

The isolated original signed lattice was fully evaluated and reconstructed. Nodes solved from b=1,2; b=3 was independently held out on fixed samples in every slab, and the compact q=1/2 covariance/source construction separately checked at three old out-of-grid points and slab checkpoints. The complete original **r=1** pure sixth-source numerator compared at three actual old raw coordinates with independently matched original all-sector B5,B6 and the exact Beta factors \(300,720\) after \(\mathcal D(1)=11486475/128\); all three matched. Formal r=0 compact tensor SHA256 e3e8090d88bc8be72f6460e2ec157fee1db10c021724d9df56506e2f2efa9c71. Its own positive-paired cap is less than \(2.530380\times10^{-6}\) in the normalized absolute physical density units. Full tensor Gaussian directed integration uses the previously checked 74×79×79×90 nodes with analytic and arithmetic error separately multiplied by this cap. Exact formal coefficient receipt SHA256 a7e811efd5a5bf7474f66bd52122a3318b34d2dd096636134389b6ad96d7f627.

The directed result in \(t=\xi/1000\) units is
\[
 S_6^{(t)}(0)\in[4.6355975523,4.6471374926]\cdot10^{-9},\qquad
 S_6^{(t)}(1)\in[5.7102784094,5.7256183274]\cdot10^{-9}.
\]
Hence the coefficient of \(z_t^6\) in the pure limiting polynomial with **dimensionless** \(z_t=\xi/(1000r)+1/(1000g)\) is strictly positive, in \([1.0631409169,1.0900207751]\cdot10^{-9}\). The coefficient of \(z^6\) with raw \(z=1000z_t=\xi/r+1/g\) is this divided by \(1000^6\), i.e. in \([1.0631409169,1.0900207751]\cdot10^{-27}\). Sign convention is exclusively \(Q=-F\) as audited; r=0 is not a physical graph.

Together with the independently enclosed negative leading coefficient in dimensionless convention \(\ell_7^{(t)}\in[-2.9583854970,-2.8618644491]\cdot10^{-7}\), the exact rational comparison bounds the **centroid of all seven algebraic roots with multiplicities**, in raw pure z units, in \((0.5133,0.5442)\). This is \(-1000s_6^{(t)}/(7\ell_7^{(t)})\) by Vieta. It is a real coefficient invariant averaging **all seven algebraic roots**, not a mean or a count of positive real source roots. In particular no extra positive actual fixed-r or scaled limiting root is inferred from the centroid alone.

Standalone exact SHA-pinned arithmetic check `source6_compare.py --pure-r1 pure_lambda_small_certificate.json` consumes the independently verified formal small receipt and the existing pure source small receipt; it recomputes the analytic/IEEE rational error budgets before the S6 difference and centroid enclosure. The relative replay README lists original signed 8^4 slab regeneration, 2-b exact heldout controls, formal merging, the independent physical r=1 normalization anchors, and paired-envelope/certified integral stages. This is substantially smaller than a generic new multi-r source lattice.
