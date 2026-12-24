# All unlogged bare masters as exact positive sums of undeformed strict graphs

The fixed-letter bare masters and the diagonal masters with no inserted logarithms admit a stronger realization than the decorated q2 Gram construction. Every such nontrivial master is, up to an explicit global rational sign and scale, a finite positive integer-weighted sum of genuine convergent graphs with only positive integer position powers. These are complete scalar equalities, with no lower homogeneous components.

## Simplex degree lift

Fix integer \(q\ge2\) and hub distances \(A,B,C\). Let \(\mathcal S_q(\beta)\) be the three-arm position star in \(2q\) dimensions normalized with \(d^{2q}x/\pi^q\), and let \(\widetilde{\mathcal S}_q(\beta)=(\prod_i\Gamma(\beta_i))\mathcal S_q(\beta)\). Sum over positive \(\beta=(\beta_0,\beta_1,\beta_2)\) with \(\sum\beta_i=q+1\); every arm is then below \(q\). Its normalized weighted star integral is
\[
 \widetilde{\mathcal S}_q(\beta)
 =\int_{\lambda_i\ge0,\ \sum\lambda_i=1}
 \frac{\prod_i\lambda_i^{\beta_i-1}}
      {Q(\lambda)}\,d\lambda,\qquad
 Q=\lambda_0\lambda_1 C+\lambda_0\lambda_2 A+\lambda_1\lambda_2 B .
\]
Here the ordinary Feynman-parametric Gamma coefficient is \(\Gamma(\sum\beta_i-q)=\Gamma(1)=1\). Set
\[
 c_q(\beta)=\frac{(q-2)!}{\prod_i(\beta_i-1)!}.
\]
The multinomial formula on this simplex yields the exact identity, with no lower terms,
\[
 \sum_\beta c_q(\beta)\widetilde{\mathcal S}_q(\beta)
 = \int_\Delta Q(\lambda)^{-1}\,d\lambda
 = \mathcal S_2(1,1,1)
 = F/(z-\bar z)
\]
after fixing \(C=1\). Equivalently \( (q-2)!\sum_\beta\mathcal S_q(\beta)=F/(z-\bar z)\) in the unweighted position convention. The exchange is a finite sum of positive parameter integrals. It explains why elaborate rational/log terms in the individual dimensionally raised leaves cancel **exactly** before the last integration.

## Tensor product and normalization

For \(N\) leaves and given unit hub edges, let \(G_q(\beta^{(1)},\dots,\beta^{(N)})\) denote the standard scalar period: normalized position integral times \(\prod_e\Gamma(\beta_e)/\Gamma(q)\) (all unit hub-edge Gamma factors are one). Form the actual sum
\[
 \mathscr G_{q,N}=
 \sum_{\beta^{(1)},\dots,\beta^{(N)}}
 \left(\prod_{i=1}^N c_q(\beta^{(i)})\right)
 G_q(\beta^{(1)},\dots,\beta^{(N)}).
\]
The leaf sum is ordered; grouping by counts \(k_\beta\) gives integer coefficient \(N!\prod_\beta c_q(\beta)^{k_\beta}/\prod_\beta k_\beta!\). Hence there is no reliance on formal negatively weighted cancellations between graphs. Each graph is strict for the cases below: the total position sum is \(q(N+2)\), a proper induced cut with three hubs and \(k<N\) leaves is strict because its excess denominator is \(N-k>0\), a two-hub cut carries at most \(qk+1<q(k+1)\), and a one-hub cut carries at most \((q-1)k\). Leaf-only cuts have zero internal power.

At the last moving hub, angular projection \(d^{2q}z/\pi^q\) gives \((-1)^{q-1}\Gamma(q)s^{2q-2}/(2q-2)!\) against \(d^2z/\pi\), with \(s=z-\bar z\); the \(\Gamma(q)\) cancels the graph prefactor. This leaves the entire product \((F/s)^N\), not merely its highest symbol.

| Cases | Hub position powers | Complete scalar identity |
| --- | --- | --- |
| \(N=2q\) | all absent | \(\mathscr G_{q,N}=2(-1)^q B(N,1)/(2q-2)!\) |
| \(N=2q-2\) | fixed edge \(01\) and moving edge \(0z\), both unit | \(\mathscr G_{q,N}=(-1)^{q-1}A_N[1]/(2q-2)!\) |
| \(N=2q-3\) | all three hub edges unit | \(\mathscr G_{q,N}=2(-1)^{q-1}M_N[1]/(2q-2)!\) |

For the first row the remaining rational factor is \(s^{-2}\), with the usual definition of \(B\) containing \(-1/2\). For the second row it is \(A^{-1}\). If the two unit edges are both moving, the same row holds after inversion of the even-\(F\) integral (or hub exchange of the symmetric weighted sum). For the third row it is \(s/(AB)\), twice the mixed kernel in an odd-\(F\) integral by conjugation. The even mixed bare mode is already \(M_N[1]=A_N[1]/2\) by the same symmetries. In particular the complete ordinary periods \(A_{10}[1]\) and \(M_9[1]\) are exact rational combinations of strict q6 undeformed graph periods, and \(B(10,1)\) is exact from a bare strict q5 sum, not just a homogeneous coefficient.

The same finite positive sum works for a common analytic weighting of the three hub edges by \(A^{-\alpha}B^{-\beta}C^{\alpha+\beta}\) in the Gamma-free position convention for the varying powers. Then taking derivatives inserts \(X,Y\) into the exact master rather than merely into its leading band. The common deformations and derivatives are absolutely convergent in a small neighborhood by the same puncture bounds; their resulting logarithmically decorated graph integrals are distinct from the undeformed positive-integer assertion above. In particular \(B(6,I_2I_3)\) has a log-decorated q3 realization with small positive multinomial leaf mixtures and no Gram polynomial numerator, in addition to its single decorated q2 realization.

Independent exact check: period_positive_degree_lift_bare_master_realizations_replay.py verifies the full rational/log/dilog identity by the dimensionally raised star recurrence for q=2 through q=7, not only the leading \(F\) coefficient. The all-q proof itself is the simplex multinomial identity.