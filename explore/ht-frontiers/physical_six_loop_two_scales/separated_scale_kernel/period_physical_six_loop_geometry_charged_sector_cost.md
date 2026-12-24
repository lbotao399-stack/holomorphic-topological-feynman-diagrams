# Geometry-charged conditioned cost: deep incomparable corners are jointly rare

This gives a new signed-error certificate for omitting a class of conditioning-hostile sectors, using the actual graph's positive absolute envelope rather than a new shape grid. Same-corner comparable shells retain rank 144 at \(10^{-6}\) relative scale error by the prior whitening theorem. The remaining sectors still require valid quadrature or separate error certification; no full-period sign is claimed.

## Effective corner implies a witnessed pair of physical small times

In any star its effective triangle conductance \(a_{ij}=c_ic_j/\sum c\) obeys \(a_{ik}/a_{ij}=t_j/t_k\) and \(a_{jk}/a_{ij}=t_i/t_k\). If the branch's normalized effective triangle is \(\tau\)-deep at corner ij (\(z_{ij}\ge1-\tau\)), one of its two leaf stars supplies at least half of the dominant raw conductance. Both other conductances of that star are bounded by the branch's two subdominant conductance sums. Consequently for at least one leaf among the two,
\[
 \max(t_i,t_j)/t_k \le \eta(\tau)=2\tau/(1-\tau).
\]
Label this leaf and its opposite port k as the witness. In the globally ordered projective-time sector, \(P_j\) is the increasing prefix, and \(x_j\) is minus the log of the adjacent-time ratio. Then
\[
 \log(t_k/\max(t_i,t_j))=\sum_j x_j\,1_{\{P_j\text{ contains the two small edges and excludes the opposite one}\}}.
\]
This is a more specific prefix activity than the generic branch min/max activity.

## Critical gap for different corners, from physical top-forest rank

In the exact cycle-aware max-chart envelope, the independent log rates are \(\alpha_I(P)=\{3\operatorname{rank}(P)-|P|-|I\cap\operatorname{cyc}(P)|\}/2\), where I is the actual top forest and cyc(P) the nonbridge edges. Since \(I\cap\mathrm{cyc}(P)\) is independent, this rate is at least \([3\operatorname{rank}(P)-|P|-\operatorname{rank}(\mathrm{cyc}(P))]/2\). The standard prior lower bound \(\alpha_I\ge1\) also holds. The attached graph-only enumeration of all proper masks verifies that when the two different-corner witnesses are simultaneously active the sharper minimum is \(3/2\), regardless of chart or conditional top forest. Moreover the only prefix sizes that can have this minimal value in the different-corner simultaneous case are 7,9,11 (16,8,24 masks respectively), so a chain contains at most three minimal-rate double-active prefixes. In contrast equal-corner witnesses can overlap at \(\alpha=1\); e.g. the four-edge common-port cycle through leaves 5 and 7. The distinct-corner qualifier is essential.

Take two different-corner witnesses, and give each prefix weight \(w=0,1,2\) for its activity in the two witnesses. If both witnesses satisfy the extreme depth constraints \(\tau_A,\tau_B\), their summed log gaps exceed
\[
 L=\log\frac{1-\tau_A}{2\tau_A}+\log\frac{1-\tau_B}{2\tau_B}.
\]
For \(\tau_A,\tau_B<1/3\), this is positive. Tilt by \(\lambda=3/4\) in \(\sum_j w_j x_j\). For each noncritical prefix, the relative cost against its normalized envelope mass is \(\alpha/(\alpha-\lambda w)\). Critical prefixes have \(w=2,\alpha=3/2\) and, after the rescaling \(y_j=w_jx_j\), are rate-\(3/4\) independent variables; keep their Erlang bound rather than tilting through a pole. With at most three critical variables, the conditional probability is bounded by
\[
 e^{-\lambda L}\,[1+\lambda L+(\lambda L)^2/2]\prod_{\text{noncritical}}\frac{\alpha}{\alpha-\lambda w}.
\]
This bound also holds for no critical variable via ordinary Chernoff. To check the conditional bound, condition on the other log variables and use the normalized Gamma tail for the sum of the critical variables; if that other sum already exceeds L, the exponentially tilted upper bound is at least one. Bounding dependency-free by prefix sizes via the graph masks gives a product no greater than \(D_*=4194304/15\). This comparatively loose closed factor costs no sector-specific dynamic program and integrates against the existing global physical absolute mass bound \(M<1.184\cdot10^{12}\). There are 24 possible ordered witness pairs with different corners. Thus the whole discarded signed mass is bounded absolutely by
\[
 24 M D_* e^{-3L/4}\,[1+(3/4)L+((3/4)L)^2/2].
\]
This charges **all** pairs of distinct deep corners at unequal depths, not only those of the same radial size. With equal \(\tau=10^{-k}\), even k, take \(e^{-3L/4}<3\,10^{-3k/2}\) and \((3/4)L<(7/2)k\). This gives certified error below 0.039 at k=16, \(4.9\cdot10^{-5}\) at k=18, and \(6.1\cdot10^{-8}\) at k=20. In particular deeply ill-conditioned but mutually incomparable different corners can be removed much earlier than a scheme insisting on a separate similar extreme-shape bound for each branch.

## Same-corner band and cost interpretation

Fix deep threshold \(\tau\) and radial-shell factor R=9/8 as in the whitened comparable-sector theorem. Label a depth by \(j\ge0\) when \(t_\mathrm{shape}=1-z_\mathrm{dominant}\in(\tau R^{-(j+1)},\tau R^{-j}]\). Same-corner shell pairs with \(|j_A-j_B|\ge d\) force one depth ≤\(\tau R^{-d}\); the single witness then forces physical branch min/max ratio ≤\(\eta(\tau R^{-d})\). Therefore *all* of those far-shell cases together can be charged to the existing one-branch sharp absolute tail at that \(\eta\). Keeping a d-band of n populated deep shells costs at most \(n(2d-1)\) ordered shell pairs per corner instead of \(n^2\). The diagonal same-shell moments use rank 144, and for a shell offset j one may use the previously proved projective-relative norm bound \((\sqrt{\chi}+1/\sqrt{\chi})^2\le(R^{j+1}+2+R^{-(j+1)})/(1-\tau)^2\) to choose the whitened binomial/rationalized fallback. The different-corner tail above accounts separately for the genuinely incompatible deep pair class. Moderate/deep mixed or wider angular sectors are not automatically small by this calculation and must be retained or separately certified. This is a quantitative geometry-based charge and a conditioned sector-count theorem, not an elapsed-time estimate or evaluated approximation.

## Independent exact graph check (Python standard library)

Standalone [exact replay](period_physical_six_loop_geometry_charged_sector_cost_replay.py).

## Stronger graph-mask path charge (no physical partition or numerical integration needed)

The product of sizewise maxima overestimates costs that cannot occur on the same nested prefix chain. For each of the 24 witnesses, use one four-entry state per edge mask to maximize the rational tilt product for each possible count j=0,1,2,3 of actual critical prefixes. At a double-active prefix with graph lower bound d=3 allow either the critical transition (count increment and multiplier 1) or a noncritical transition (no increment and multiplier at most 4); this conservatively covers every actual valid top partition. At other prefixes the forest-rank lower bound gives the usual multiplier. Consider all final masks of size 12. Comparing scaled integers with a common denominator proves exact maxima, without computing signed amplitudes or looping over physical shape samples. For each witness select the largest of its four maxima times the corresponding Gamma polynomial \(1,1,1+\lambda L,1+\lambda L+(\lambda L)^2/2\), then sum over the witnesses and multiply by \(M e^{-\lambda L}\).

This yields strictly stronger certified distinct-corner omitted masses for equal depth \(\tau=10^{-k}\):
- k=14: <0.050.
- k=16: <\(6.4\cdot10^{-5}\).
- k=18: <\(8.1\cdot10^{-8}\).
- k=20: <\(1.0\cdot10^{-10}\).

These stronger values take about a few seconds in the exact standard-library replay, do not require even the 141 physical top-partition representatives, and leave the comparable same-corner shell rule unchanged. Code below is an addendum to the preceding graph setup (retain its E, full, rank arrays and witness list).

Standalone [exact replay](period_physical_six_loop_geometry_charged_sector_cost_replay_2.py).