# Actual positive scalar rank nodes have both signs at the same matched impedance

The complete six-loop signed density has a sharper obstruction to termwise positivity than the previous generic two-scale sign fixtures. At a **fixed equal effective impedance** for both branches, there are two physically mirrored shape pairs with opposite exact signs, even after the full 16-automorphism source average. At either fixture the scalar signed factor has that sign at every positive H quadrature node. This does not determine the sign of the final integrated period or rule out positivity after a different nonlocal rewrite.

## Two exact mirror fixtures at the same Z

Use physical port orders A=(1,6,4), B=(1,6,3), leaves A=(0,7), B=(2,5), and opposite-port triangle ordering for conductances. Fix the common total effective triangle to \(z=(49,49,2)/100\). If A first-star fractional split is \(\theta=(\theta_1,\theta_2,\theta_3)\), take B first-star split \((1-\theta_2,1-\theta_1,1-\theta_3)\). These are exactly physically mirror-related through \(\sigma=(0\ 5)(7\ 2)(1\ 6)(3\ 4)\): it swaps the stars and the two common ports, and leaves the common triangle totals unchanged. This is not just equal response for unequal unrelated shapes.

Use the original fixed source and its certified 16-automorphism average with exterior character. The raw two-scale fibre values (before the positive external shape Jacobian) satisfy in characteristic zero:
- \(\theta=(2/5,3/20,5/8)\), orbit averaged: \( -5.118\cdot10^{-13}<F<-5.117\cdot10^{-13}\).
- Same shape, original fixed source: \( -2.130\cdot10^{-13}<F<-2.129\cdot10^{-13}\).
- \(\theta=(1/20,3/10,8/9)\), orbit averaged: \(4.470\cdot10^{-14}<F<4.471\cdot10^{-14}\).

All values are exact rational multiples of \(\sqrt{53}\); the displayed intervals are exact comparisons by rational squaring in the replay, not floating sign tests. The common grounded terminal Laplacian in the first-shared/third-port basis is \(\left(\begin{smallmatrix}51&-49\\-49&98\end{smallmatrix}\right)/100\), so the terminal impedance is exactly identical at all these fixtures. To find the signs, reconstruct the full signed physical cycle-minor r-polynomial, apply all radial Beta weights, and expand the common s numerator \(N(s)\). In this matched case \(U_0=u_0s^2(s+1)^2,\ K=k_0s^2(s+1)\), so the remaining coefficient \(N_k\) is integrated by \(\mathrm B(k-30,56-k)\). There are genuinely mixed coefficient signs; the integrated sign is not obtained by claiming all k terms reinforce.

## Why this is a rank-by-rank sign obstruction

In the positive matrix separated master, the k-th weight depends on H through
\[
 W(H)\,[\operatorname{tr}(HZ_A)]^{-(k-30)}[\operatorname{tr}(HZ_B)]^{-(56-k)}
\]
times \(\Gamma(k-30)\Gamma(56-k)\), where \(W(H)\ge0\) is common. At \(Z_A=Z_B=Z\), the H-dependence of every k is exactly the same, \(W(H)[\operatorname{tr}(HZ)]^{-26}\). Also \(\Gamma(k-30)\Gamma(56-k)=25!\,\mathrm B(k-30,56-k)\). Thus at each individual positive H node (or each H point in the raw master integral) the total signed coefficient is a positive common factor times **the very same** signed scalar whose exact sign was just certified. Any positive quadrature or any positive whitening of the common master measures the same signs. In particular no positivity based just on the impedance, nor a universal scalar squared norm of physically matched mirrored branches, works for the actual signed integrand. This does not rule out an indefinite pairing or cancellations between different split shapes.

After factoring out the universal nonnegative H weight, these signed factors are continuous in H and shape on the compact closed trace-one PSD disk, where \(\operatorname{tr}(HZ)\) remains strictly positive. Their sign is uniformly strict at each above fixture. Hence both fixed-sign behaviors persist on separate open neighborhoods of genuine nonmatched shapes, uniformly for all H. This still does not certify the integrated measure or sign of the complete 6D outer period.

## Exact replay

Set case to any of 'negative-average', 'positive-average', or 'negative-original'. The positive external shape Jacobian is intentionally not included in the raw displayed fixture. The common denominator Q on times is undone by Q^12 (global rescaling of both branch scales at fixed chart b); no effect on sign.

Standalone [exact replay](period_physical_six_loop_mirrored_matched_kernel_both_signs_replay.py).
