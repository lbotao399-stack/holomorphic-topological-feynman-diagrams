# Exact K2,3 boundary state for the strict six-loop mirror transfer

This gives the boundary state of either branch at arbitrary positive edge times, before shared-port gluing. It uses the actual deterministic-current and Gaussian/Berezin physical transfer, not a scalar surrogate. It reduces one branch locally to six explicit scalar Wick coefficients. It does not show that the integrated period is nonnegative or that the boundary state has finite rank in its continuous parameters.

Orient the three edges of each leaf from its ports to its leaf and order them by ports. For leaf \(\ell\), use times \(t_{\ell i}\), conductances \(c_{\ell i}=1/t_{\ell i}\), \(\gamma_\ell=\sum_i c_{\ell i}\), leaf source \(\lambda_\ell\), and port potentials \(\phi_i\). The deterministic edge-delta relations together with the leaf divergence solve
\[
 \phi_\ell=(\lambda_\ell+\sum_i c_{\ell i}\phi_i)/\gamma_\ell,\qquad
 y_{\ell i}=c_{\ell i}(\phi_i-\phi_\ell).
\]
They supply the positive Jacobian \( (\gamma_\ell\prod_i t_{\ell i})^{-1}\), using three deterministic edge current deltas and one leaf divergence delta. The port-divergence support is the affine relation
\[
 a=\sum_\ell [\mathrm{diag}(c_\ell)-c_\ell c_\ell^T/\gamma_\ell]\phi
      -\sum_\ell \lambda_\ell c_\ell/\gamma_\ell .
\]
Retain the terminal divergence delta once per independent port condition, with the redundant total omitted. Gauge shifts of all \(\phi_i\) vanish in the affine relation.

For the top real flow, choose port components 1 and 2, extending any pair \((u,v)\) by its third component \(-u-v\). At fixed total branch port top flow \(j=(j_1,j_2,-j_1-j_2)\), use \(J_0=J=(u,v,-u-v)\) and \(J_1=j-J\). The leaf and shared-port current coordinates have unit delta-elimination Jacobian. Write \(Z_\ell=\left(\begin{smallmatrix}t_{\ell1}+t_{\ell3}&t_{\ell3}\\t_{\ell3}&t_{\ell2}+t_{\ell3}\end{smallmatrix}\right)\) and \(L=Z_0+Z_1\). The conditional \(J\) Gaussian has mean \(L^{-1}Z_1(j_1,j_2)^T\), covariance \(L^{-1}\), and unnormalized mass \(2\pi/\sqrt{\det L}\,\exp[-(j_1,j_2)(Z_1-Z_1L^{-1}Z_1)(j_1,j_2)^T/2]\). These expressions follow by expanding and completing the square. If the full graph convention keeps its overall Gaussian normalization \((2\pi)^{-3}\) external, do not separately normalize the branch integrals; multiply each conditional expectation by the displayed mass.

For a leaf, put \(a_i=J_i\eta_i-y_i\xi_i\) in terms of the external port Grassmann generators. Its three local odd edge factors are \(a_i+y_i\xi_\ell-J_i\eta_\ell\). Extract the coefficient of \(\xi_\ell\eta_\ell\) with the internal pair ordered after the port generators. The surviving external one-form is
\[
 \omega_\ell=\sum_{i=1}^3(-1)^{i-1}(J_j y_k-y_j J_k)\,a_i,\qquad
 \{j,k\}=\{1,2,3\}\setminus\{i\},\ j<k .
\]
The sign comes from moving the surviving \(a_i\) past \(i-1\) internal factors and extracting the remaining pair. The coefficient vector of minors is \(J\times y\), so \(\omega_\ell\) is invariant under adding one common odd shift to all \(\xi_i\) or all \(\eta_i\); this fixes the port exterior dimension at four. The branch state is the 2-form \(\mathbb E[\omega_0\wedge\omega_1]\) times the scalar Jacobians and Gaussian mass. Its six independent polynomial moments have Gaussian degree at most 4. The recursion \(\mathbb E[X_i X^m]=\mu_i\mathbb E[X^m]+\sum_k m_k\Sigma_{ik}\mathbb E[X^{m-e_k}]\) is exact here by ordinary Gaussian integration by parts. Restore the original full edge ordering by the sign of the shuffle into the two triples per branch, the two branches, and the chart edge; the edge factor is unchanged by flipping its orientation (both current and exterior difference flip). Use the fixed global orientation convention of the original period.

Under top \(J\) reversal the \(\eta\)-component of each \(\omega_\ell\) is even and its \(\xi\)-component odd. Under deterministic \(y\) reversal the opposite holds, so the two reversals together preserve the branch 2-form. Odd and even sectors both occur. At full oriented b=34 insertion (one \(\xi\), one \(\eta\)), the branch degrees in \(\xi\) can be (0,2), (1,1), or (2,0); counting alone does not project away the indefinite mirror channels.

## Exact fixture and independent extraction

Use \(t_0=(1,2,3),t_1=(2,3,5)\), \(\lambda_0=2,\lambda_1=-1\), \(\phi=(2,-1,3)\), and \(j=(1,-2,1)\). The tree-independent deterministic currents are \((-5,-19,2)/11,(27,-13,17)/31\), and \(\det L=79,\ \mu=(49,-97)/79\). Fix the third-port odd gauge and order external bits as \((\xi_1,\eta_1,\xi_2,\eta_2)\). The replay below obtains the same polynomial 2-form by direct six-edge exterior algebra with all leaf generators, before the Wick expectation. Its averaged 2-form Pfaffian is \(-44099483601868/122010889540052579\), nonzero. Thus the conditional branch state in this actual family can have exterior rank four and cannot generally be compressed to a single decomposable wedge of two exterior one-forms. This fixture holds boundary parameters fixed, and is not a complete graph period.

Standalone [exact replay](exact_six_coefficient_branch_state_1_replay.py).
