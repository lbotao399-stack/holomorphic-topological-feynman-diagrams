# Exact physical unequal-radius δ⁷ logarithm and its unique sign crossover

Canonical mixed \(K_5\), true elliptic factor \(J\), canonical hyperbolic site weights and moving factors. The centered physical tube has labeled \(y,u\) geodesic disk radii \(\delta a,\delta b\), respectively, with \(0<a,b\le1\). The formula remains uniform when their ratio tends to zero. This note concerns the actual physical deficit from replacing only the true \(J\) by one, on this tube. It does not alter the overall period enclosure.

Let \(I_0=\int W_0\,dA_x\) be the known finite positive diagonal site mass. After taking out \(128\sqrt\pi I_0 a^2b^2\delta^7\log(1/\delta)\), the coefficient is
\[
 \boxed{
 {\cal K}_7(a,b)=\frac{\pi^2}{35280}
 \left(-1770a^3-985a^2b+1175ab^2+822b^3\right).}
\]
It is not symmetric in \(a,b\) because they dress two different site profiles, even though the unweighted \(J\) and the moving factors preserve exchange of the two sites.

### Uniform radius scaling and moment computation

With \(A,B\) in independent unit disks, set \(r=|A|\), \(s=|B|\),
\(T=ar+bs\), and \(d=|aA-bB|\). The normal-coordinate area factor is \(a^2b^2\delta^4\) before its uniformly bounded corrections. The prior exact cubic physical angular-plus-moving logarithm \(T(3d^2+2T^2)/96\), with \(T,d\) interpreted as tangent dimensions here, applies on all these configurations. Its integrated normalized contribution is
\[
 \frac{\pi^2}{96}\left[2(a^3+b^3)+3ab(a+b)\right],
\]
because angular averaging of \(d^2\) gives \(a^2r^2+b^2s^2\), and the radial disk moments give
\[
 \mathbb E[Td^2]=\frac25(a^3+b^3)+\frac13 ab(a+b),
 \qquad
 \mathbb E[T^3]=\frac25(a^3+b^3)+ab(a+b).
\]
The curvature contribution, using \(K=-1\), is
\[
 \frac{\pi^2}{12}\left[\frac25(a^3+b^3)+\frac13 ab(a+b)\right] .
\]
No logarithm arises from changing the cross distance to its tangent value, by the exact fixed-center-distance derivative bound on the angular deficit. Both disks stay in the same small normal neighborhood; the relative distance error and metric volume estimates are uniform in \(a,b\).

The true site terms are
\[
 \frac{\pi^2}{8}
   \left[S_y\left(\frac25 a^3+\frac13 a^2b\right)
          +S_u\left(\frac25 b^3+\frac13 ab^2\right)\right].
\]
Indeed here \(S_j=\langle\Delta w_j/w_j\rangle_0\); the centered odd variation vanishes, and in the leading radially symmetric \(T/2\) log the mixed product of the sites' linear variations also vanishes. The harmonic angular average of each separate site Hessian is half its trace in two dimensions (with the additional Taylor half). There is no new global center integral. The verified cutoff Busemann average identities yield \(36/49\) for the opposite anchor pair and \(9/14\) for each other pair. For site exponents \((3/2,1,1)\) and \((1/2,2,1)\), their total exponent is \(7/2\) and the identity
\(\Delta w/w=(7/2)^2-7/2-4\sum_{i<j}b_i b_j X_{ij}\) gives separately
\(S_y=-409/196\) and \(S_u=-121/196\).
Adding the three displayed contributions proves the polynomial. At \(a=b=1\) it gives \(-379\pi^2/17640\), matching the independent equal-radius proof. The prior angular remainder and the normal-coordinate/site estimates carry over with \(O(a^2b^2\delta^7)\) physical error after extracting the lower coefficients and this new log.

### Exact sign classification by which disk is larger

The homogeneous cubic makes the sign depend only on the aspect and on the site assigned the larger disk. Fix the larger radius as \(\delta\) and the smaller as \(\rho\delta\).

* Larger disk at \(y\): \(a=1,b=\rho\). The numerator is
  \(-1770-985\rho+1175\rho^2+822\rho^3\). Since \(\rho^2,\rho^3\le\rho\) on \([0,1]\), it is at most \(-1770+1012\rho\le-758\), uniformly strictly negative.
* Larger disk at \(u\): \(a=\rho,b=1\). The numerator is
  \(P(\rho)=822+1175\rho-985\rho^2-1770\rho^3\).
  Since \(P(\rho)/\rho=822/\rho+1175-985\rho-1770\rho^2\) is strictly decreasing for \(\rho>0\), and \(P(0)=822\), \(P(1)=-758\), there is exactly one root in \((0,1)\).
  Exact rational signs give
  \(P(85506118535/10^{11})>0\) and \(P(85506118536/10^{11})<0\).
  The coefficient is positive below this root, zero at it, and negative above.

The factor \(a^2b^2\) omitted from the displayed normalized coefficient is positive; it does not affect the signs for positive radii. Degenerate radii have zero volume, while the normalized limiting signs and polynomial are well defined. No conclusion is asserted for the global physical integral outside the collision tube.

