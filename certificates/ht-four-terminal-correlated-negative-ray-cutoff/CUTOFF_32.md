# Public finite-part dependency and stronger negative sign cutoff at phase 32

This note pins the actual finite-part normalization and removes the global branch/old-minimum dependencies from the previously verified negative tail proof. Same moderate physical patch as before: \(11/10\le b\le6/5\), \(0<q\le1/2\). On it the corrected source is negative for **every phase \(\xi\le-32\)**. The stronger comparison \(S(s)<C\) is still only proved for s≥320 by the earlier theorem.

Pinned public Git commit `fef2e8cfaa1cd13179d52d6e44e8a0a65ab08596` on `research/ht-kernel-frontiers-20261220`. In repo directory `explore/ht-frontiers/four_terminal_discriminant_wall/`, exact formulas are in `GLOBAL_Q_FIBER_FINITE_PART_ATLAS.md` (blob e78911d43e22c93ce9de3f48a819d658e88512fc) and `PHYSICAL_FINITE_PART_EXACT_POSITIVE_PREFACTOR.md` (blob 32fff6711cbb616eb4fa3885b57c2f701eeb29ef). Their portable replays are `verify_global_q_fiber_finite_part_atlas.py` (blob d862931f84aef4e356679a1e0f54fe64b101f0dc) and `verify_physical_finite_part_exact_positive_prefactor.py` (blob 4a8de60a8e0c1309fe194581afdc85089d143879). All four paths were actually fetched at this immutable commit.

For this restricted q chart, neither branch monotonicity, the actual C crossing bracket at b=6/5, nor any finite root census is needed. Write the published reduced quartic P_C=A_new+B_new m. On \(q\in[0,1/2],z\in[5/6,1]\), use bidegree (2,4) Bernstein controls (rows increasing q index, columns increasing z index) of the literal published polynomials. Independent exact rational BigInt substitution and power-to-Bernstein conversion gave:
\[
B=\begin{pmatrix}
-38599/1296 & -605/18 & -341/9 & -128/3 & -48\
-39193/2592 & -9793/576 & -1031/54 & -257/12 & -24\
-181/24 & -2455/288 & -259/27 & -43/4 & -12
\end{pmatrix},
\quad
P_C|_{m=1/2}=\begin{pmatrix}
-6655/864 & -1573/144 & -44/3 & -19 & -24\
-15389/5184 & -597/128 & -1447/216 & -73/8 & -12\
-719/648 & -1135/576 & -329/108 & -35/8 & -6
\end{pmatrix}.
\]
Concretely substitute q=u/2, z=(5+v)/6 and transform a power coefficient p_{kl} to control at (i,j) with weight binom(i,k)/binom(2,k) times binom(j,l)/binom(4,l), summed k≤i,l≤j. Since m(q)≥1/2 by monotone tilting and B<0, all q/z in the box give P_C≤−719/648. The earlier negative-tail f_j convention is the U_j convention divided by x^j and multiplied by (1+z)^3/(1+z−q)^2. Therefore the exact normalization identity for its asymptotic C simplifies to \(C=M(q)P_C\), \(M=\mathbb E_{\rm arc}(1-qx)^{-1/2}\ge1\). In particular \(C\le -719/648\) in precisely the normalization used in the signed correlated asymptotic bounds; the bound is not transferred across an untracked scale.

Use the exact gamma subtraction identity and residual bounds (79,109,1,1/5) in the cutoff-320 proof. The signed baseline difference is already strictly negative for s≥8. On x≤1/2 the absolute residual contribution is at most (2945/16)s^(-3/2). On x≥1/2 and s≥32 the polynomial inequality improves to \(956/5+(561/5)s+(8/5)s²+(1/5)s³<(3/8)s³\). The function s^(9/2)e^(−s/2) decreases for s≥32. Thus the outer absolute remainder is less than \((3/8)32^{9/2}(3/8)^{16}s^{-3/2}<\tfrac12 s^{-3/2}\), using e>8/3 and the exact squared comparison \(3^{34}<2^{55}\). The total positive error is then less than \(185s^{-3/2}\). For s≥32 this is at most \(185/(32\sqrt{32})<185/176<719/648\). Hence S(s)<0 and so does the actual normalized physical source. No bounded-phase root statement or narrowing of the global first-discriminant interval follows. No new density, source, or CPU7 batch was launched.


Run `python3 finite_part_sign_replay.py` to reproduce the exact quartic controls and cutoff constants, and `python3 replay.py` for the full correlated module. Both were independently replayed.
