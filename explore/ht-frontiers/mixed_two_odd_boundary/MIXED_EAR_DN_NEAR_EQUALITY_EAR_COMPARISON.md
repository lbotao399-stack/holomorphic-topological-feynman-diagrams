# Comparison of finite near-equality physical ears with the exact equality ear

For the actual separated w-kernel at fixed \(\Delta>0,a\in(0,2)\), this gives a robust way to reuse correlated physical \(\theta\)-paired ear bounds under shifts \(w=1+\delta\ge1\). It does not sign the uncut amplitude.

Write
\[
D_+(L)=\tfrac12\int_0^1F_\theta^4\bar H_L(1)d\theta,\quad
D_-(L)=\tfrac12\int_0^1F_\theta^4\bar H_L(1-2\theta)d\theta,
\quad
G(L)=\int_0^1F_\theta^3\bar h_L(1)d\theta,\quad
M(L)=\int_0^1F_\theta^3\bar h_L(1-2\theta)d\theta .
\]
All four are strictly positive; \(M\) uses reflection \(\theta\leftrightarrow1-\theta\) and the genuine source factor. Set \(Q_a=\int_0^1\theta F_\theta^3d\theta\), explicitly \(\tfrac12(1+a^2/4)-a/4-a^3/80\). Then
\[
e^{-2\delta/\Delta}[D_++e^{-4wL}D_-]\le D_w(L)
 \le e^{2\delta/\Delta}[D_++e^{-4wL}D_-],
\]
and the true signed \(P_w(L)\) lies in
\[
a\left[(1+w)e^{-4wL}\big(M+[-\delta Q_a,0]\big)-\delta\big(G+[0,\delta Q_a]\big)\right].
\]
The two markers have shifted means \(1+\delta\theta\) and \(1-2\theta-\delta\theta\), with unaltered Gaussian variance. The logarithmic derivative bound \(|H'/H|\le2/\Delta\) gives the derivative comparison before Gaussian smoothing. The primitive comparison follows from odd monotonicity and the global Lipschitz bound \(0\le h'\le1\), and multiplication by the positive \(F_\theta^3\). In particular no claim of nonnegativity of the full finite \(P_w\) is made. This primitive enclosure keeps the exact \(w-1\) vanishing of the favorable ray and the reflected equality value of the other, avoiding the loss of sign/correlation that occurs in unrelated interval boxes at \(\theta\) and \(1-\theta\).
