# Rank four: a genuinely all-branch cubic angular coefficient

Take the normalized rank-four parallel-junction graph (central edge plus four long pairs). The central edge is N; three long pairs are N/N and the fourth D/D. **All four** long interiors are independently sourced. Set \(\lambda_0=1,\lambda_1=\lambda_2=\lambda_3=\lambda_4=0\), with zero fixed holomorphic anchor and zero antiholomorphic sources. The joined projected real sources are \(i\sin(pu)\) at the junction and \(\cos(q_i x_i)\) at each branch. For fixed A and direction, or uniformly on compact direction sets,
\[
\mathcal K(A;tp,tq_1,tq_2,tq_3,tq_4)
=A^3t^3\,\mathscr C_4(p,q_1,q_2,q_3,q_4)+o(t^3).
\]
The coefficient is continuous, is odd in p and even in each \(q_i\), is invariant under permutations of the three N branches, vanishes on **each** frequency coordinate hyperplane, and is not identically zero. In particular one can fix distinct \((q_2,q_3,q_4)=(1/10,1/20,1/40)\), and \(\mathscr C_4\) is nonzero for an open set of the two remaining components \((p,q_1)\). This supplies a first nonzero term from five literal projected sources, not an axis value or a term from a graph with one unsourced branch.

## Exact symmetries and leading power

Parity at the junction is central N times product of long second-edge signs, hence odd. Every matched branch source is even. Reality of all holomorphic time coefficients for the declared real divergences implies the coefficient is purely imaginary in the stated convention. Permuting N pairs preserves the normalized orientation: permuting two edge blocks of degree two is even, and the two real/holomorphic integrated vertex ordering signs cancel. Setting any \(q_i=0\) makes that matched even branch exactly unsourced; its remaining holomorphic split supplies the factor \(\lambda_i=0\) in every bulk term, and the upper flux vanishes at nonzero Fourier vector. At p=0 the odd junction projection is identically zero. Thus replacing **all** cosines by \(f_i=\cos(q_i x_i)-1\) leaves the answer unchanged and ensures vanishing on every coordinate hyperplane.

In each of the ordered Ward terms the three N first-edge centered factors are odd in A and supply one factor A each, including a differentiated N branch. The D first-edge factors are even in A: they are a D-sum or an F-difference. To check the central fold, an undifferentiated D branch contributes an odd-u second-edge sum; for a D branch differentiated with central b spatial its second-edge time sum is still odd u; if instead the D branch itself supplies du the second-edge spatial sum is even u. With the junction source odd and its derivative even, these are exactly the three sign combinations in the cubic remainder audit: central b is a time F-difference or a spatial D-sum, both even in A. Thus the fully folded bulk is odd under anchor reflection \(A\mapsto-A\). This is an independent symmetry check of the factor \(A^3\); no A-linear term survives the three centered N gains.

To define the leading coefficient, divide by \(A^3\), take one A derivative on each N first edge, and set the other real residuals to their zero-anchor values. For each divided N pair use the same \(1/|x_i|\) softened heat bound as in the rank-three quadratic theorem. The subtractions give weights \(\min(x_i^2,1)/|x_i|\) for undifferentiated N interiors and \(\min(|x_i|,1)/|x_i|\) if differentiated, bounded near zero. Compact local integrability and uniform convergence after residual-strip deletion use the product reciprocal \(L^s\) bound \(1<s<1+1/4\). At large u the three N branch L1 powers give \(O((1+\log |u|)^3/|u|^3)\), irrespective of derivative location. The D branch, if undifferentiated, has the junction-centered gain of the mixed-sourced theorem and mass \(O(1)\) at large u. If differentiated, split at \(8(2+|u|)+1/|q_4|\) and twice integrate its own far coordinate; its amplitude including the \(|q_4|\) prefactor is uniformly bounded there for compact frequency data and converges to zero at \(q_4=0\) on compact u. The rest of the far-u product is absolutely integrable uniformly. Consequently the divided limit exists and is locally uniform, including axes, with polynomial growth in the frequencies. The latter follows by using polynomial bounds on the projected sources and the same tail estimates; the differentiated D bound \(|q_4|(1+\log_+(1/|q_4|))\) on compact u is bounded near zero. Exact radial scaling gives the displayed expansion. This establishes existence of the cubic term, not yet its nonvanishing.

## Strictly signed normal jump using all four sourced branches

Because \(\lambda_i=0\) for all \(i=1,\ldots,4\), the holomorphic rows are
\[
v_i=h_*[(b/X_i)dX_i-db],\qquad h_*=(1+b\sum_{i=1}^{4}X_i^{-1})^{-1}.
\]
In particular they do not fill any of the four branch split differentials. Pair the leading position functional against a normal tracking tube in \(1<u<2,\ x_1\approx u\), as in the rank-three normal-face proof, leaving branches 2,3,4 at their projected cosine-minus-one profiles. The general tracked test is parity projected, and Fourier inversion is justified by the divided bulk bounds and polynomial frequency growth. Terms with the tube derivative normal to the face have the same \(d_1\) time jump \(-\sqrt\pi\) via \(-\partial_nF_d/2=\partial_dD_d\); \(n=x_1-u\). Terms without that derivative vanish with tube width. Only the direct d1 image is singular on this tube; its reflected tubes add by the source parity.

Integrate \(dx_i\,ds_i\) on each of the three spectator branches. As in the rank-three independent Jacobian calculation their scalar is obtained from the derivative in x of the completed square. For the N spectators 2,3, the A derivative is
\[
J^+_X(q,u)=\frac{\sqrt{\pi X}\,q}{2} e^{-u^2/X}
 \int_0^1 e^{-q^2Xs(1-s)/4}
 \big[(1-s)q\cos(qsu)+(2u/X)\sin(qsu)\big]\,ds.
\]
For the D spectator 4, its value at A=0 is instead
\[
J^-_X(q,u)=\frac{\sqrt{\pi X}\,q}{2} e^{-u^2/X}
 \int_0^1 e^{-q^2Xs(1-s)/4}\sin(qsu)\,ds .
\]
The latter has the opposite parity in u, as required by the image weights. Both are strictly positive throughout \(u\in[1,2]\), \(X>0\), for \(0<|q|\le1/10\): \(\cos(qsu)>0\) and \(q\sin(qsu)>0\) on the open s interval. No small-q Taylor law is needed.

After folding the two copies of the contracted first branch, its A derivative is \(-4F_a(u)du-F'_a(u)da\). The central direct form at A=0 is \(-D_b(u)du+\frac12F_b(u)db\). The three spectators have already supplied their two real differentials so the hol wedge must take all three dX spectator slots, leaving \((b/a)da-db\) on the active \(b,a\) pair. The du-first contraction is exactly
\[
[(b/a)da-db]\wedge[D_bF'_a\,da+2F_bF_a\,db]
= -\frac{D_bD_a}{a}\,db\,da .
\]
The common normal, exterior and real-convolution factors are nonzero and independent of all spectator variables. The residual **absolute reduced moment** at fixed \(u\in[1,2]\) and the three fixed nonzero spectator momenta is therefore the strictly positive integral
\[
\int_{(0,\infty)^5}
\frac{b^3}{aX_2^2 X_3^2 X_4^2(1+bS)^5}
\,\frac{D_b(u)D_a(u)}{a}\,
J^+_{X_2}(q_2,u)J^+_{X_3}(q_3,u)J^-_{X_4}(q_4,u)\,db\,da\,dX_2\,dX_3\,dX_4 ,
\quad S=1/a+\sum_{i=2}^4 1/X_i .
\]
This exact time moment is not claimed to equal a simple rational multiple. Its positivity is pointwise, not a numerical fit. In particular do **not** replace all three J factors by their \(q^2\) Taylor coefficient inside this moment; the large-time integral of that replacement is not convergent.

To check all local-limit dominations, fix spectator frequencies as above. The elementary split estimate \(\int_0^1 e^{-q^2Xs(1-s)/4}ds\le C/(1+q^2X)\) gives for each spectator \(C\sqrt X(1+1/X)e^{-c/X}/(1+q^2X)\) for u in the tube. For \(d_1\le1\) use \(X_1=a+d_1\). The time weight with q constants absorbed is bounded by
\[
\frac{b^{5/2}a^{-5/2}\prod_{i=2}^4X_i^{-3/2}(1+1/X_i)/(1+q_i^2X_i)}
 {(1+b(1/X_1+\sum_{i=2}^4 1/X_i))^5}
e^{-c(1/b+1/a+\sum_{i=2}^4 1/X_i)}
\]
times harmless zero-time polynomial factors. The b integral costs \(C\min(a+1,X_2,X_3,X_4)^{7/2}\le C(a+1)^{5/4}\prod X_i^{3/4}\). Remaining powers are \(a^{-5/4}\) and \(X_i^{-7/4}\) at infinity, with exponential decay at zero. Thus the d1 normal limit, and its u compact pairing, are dominated. The alternative spatial d1 factor is integrable like \(d_1^{-1/2}\) near zero; the large-d1 alternatives have the same convergent \(a^{-3/2}(a+d_1)^{1/4}d_1^{-3/2}\) and \(a^{-3/2}(a+d_1)^{-3/4}d_1^{-1/2}\) tails as in the rank-three proof, with the new spectator damping. For the undifferentiated tube terms local reciprocal bounds control their vanishing support. Hence no other term cancels the normal singular pairing. A nonnegative, nonzero junction bump on \(1<u<2\) gives a nonzero parity-projected tube test. Fourier inversion yields the nonzero set in \((p,q_1)\) at the explicitly fixed \((q_2,q_3,q_4)\), and the exact vanishing hyperplanes ensure these are genuinely five-source directions. There is no claim of a particular numerical p,q1 or a physical counterterm.


## Corollary: all-branch hierarchy for every rank \(m\ge3\)

The same exact construction holds for \(m\ge3\): central N, \(m-1\) N/N and one D/D sourced long pair, all interiors sourced, \(\lambda_0=1,\lambda_i=0\) for every branch. The first nonzero term is \(A^{m-1}t^{m-1}\) times a continuous angular coefficient, nonzero on an open set with every one of the \(m+1\) source frequencies nonzero. At this order one may explicitly fix every spectator momentum \(q_i\), \(i=2,\ldots,m\), to any distinct positive values \(\le1/10\); there is an open remaining \((p,q_1)\) slice. Full source parity is odd p/even all q, anchor reflection has sign \((-1)^{m-1}\), and the \(m-1\) N interiors permute without sign. The coefficient and the complete chain vanish on every individual coordinate hyperplane for the same exact parity/convolution reason.

Only power counts change in the proof. The \(m-1\ge2\) N gains give integrable \((1+\log|u|)^{m-1}/|u|^{m-1}\) in the leading divided bulk, the D group has provisional bounded integrated mass, and compact residual strips use \(1<s<1+1/m\). In the normal test the \(m-1\) selected spectator hol slots leave exactly \((b/a)da-db\) on the central/active pair, so its contraction and normal atom are unchanged. There are \(m-2\) N spectator factors \(J^+\) and one D factor \(J^-\), all positive at the declared spectator frequencies. The moment has numerator \(b^{m-1}\), denominator \(a(1+bS)^{m+1}\prod_{i=2}^m X_i^2\), and the same factor \(D_bD_a/a\). Integrating the softened \(b^{m-3/2}(1+bS)^{-m-1}\) costs a finite beta constant times \(S^{-(m-1/2)}\). Allocate this power as \(5/4\) to \(a+d_1\) and \(1-3/[4(m-1)]\) to each spectator \(X_i\). Every spectator exponent at large time is thus \(-5/2+1-3/[4(m-1)]<-1\), thanks to the exact finite-momentum scalar damping. The remaining \(a,d_1\) bounds are identical to those above. This proves the same nonzero signed normal test at arbitrary indicated rank. The proof deliberately does not extend to \(m=2\), where a lone centered N branch does not give the needed elementary uniform large-u product.

The [exact replay](check_mixed_rank4_all_branch_cubic_angular.py) checks the rank-four holomorphic minors, image parity, Gaussian spectator factors, and the all-rank time-exponent allocation.
