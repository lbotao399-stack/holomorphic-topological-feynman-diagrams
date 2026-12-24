# Compact-uniform negative circular mean for comparable two-vertex escapes

Fix positive bounds c_- and c_+, a compact set K of finite Poincare disk points, and a nonnegative integer k_max. There is an epsilon_0>0 such that for every

* c_y,c_z in [c_-,c_+] with 0<c_-<=c_+<infinity;
* labelled third point x in K, marked mode integer 0<=k<=k_max;
* relative escape-ray separation delta anywhere on the circle;
* 0<epsilon<epsilon_0, with the two escaping Poincare radii r_i=1-c_i epsilon,

the original regular A-E common-rotation circular mean is strictly negative. The shape and positions are held fixed within each circle and all three labelled points are rotated together about its fixed disk origin. No integration over the other Haar placement variables is part of this statement.

## Exact signed profile and measure

Use Fermi coordinates (t_i,s_i), b_i=tanh t_i and h_i=sech t_i (distinguish these from the fixed radial constants c_y,c_z). The Klein coordinates and normalized height are
    p_i=tanh s_i, q_i=b_i/cosh s_i, R_i=h_i/cosh s_i.
The three original normalized ideal anchor factors are
    P_a(i)=R_i/[2 (1-(p_i,q_i) dot xi_a)],
with xi_0=(-1,0), xi_3=(1,0), xi_5=(0,1). The ordinary hyperbolic metric is dt^2+cosh^2(t) ds^2. At mark i and the other sites j,l set
    d_i=|s_j-s_l|, X_i=s_i-(s_j+s_l)/2,
    cosh D_i=[cosh(s_j-s_l)-b_j b_l]/(h_j h_l).
Here D_i is the true opposite geodesic side, not the axial gap. The exact centered profile, marked coefficient and regular A-E score are
    W_i=(P0(i) P3(i))^(5/4) P5(i),
    B_i=sqrt(cosh t_i) f_k(D_i),
    f_k(D)=exp(D/2) J_k(exp(-2D)),
    J_k(m)=integral_0^1 w^(2k) sqrt[(1-w^2)(1-m w^2)] dw,
    A_i-E_i=cosh X_i cosh d_i-cosh(3d_i/2).
After the original permutation fold, take
    F = W_x W_y W_z sum_i B_i (A_i-E_i).
The normalized prephase mean Z integrates F against dphi/(2 pi). A common positive mark-fold factor sqrt(2)/3 arises because the original marked (P0P3)^1 is restored from power 5/4 by sqrt(2) sqrt(cosh t_i); the original site factors (2/pi)^3 and other physical overall factors are also positively stripped. No individual mark beta, anchor exponent, or shape-dependent sign is omitted. The same actual true phase exp[-(k+1)(D_x+D_y+D_z)] multiplies the full fold. It is positive and constant on each circle, so it preserves the strict sign. It can change the size of the mean and should not be omitted from a physical amplitude value.

## Five relative proof dependencies

1. [Original normalization and compact generic-angle sectors](GENERIC_AND_NORMALIZATION.md): actual monomials and true weights, disjoint pole exponents, positive finite profiles, and compact separated-angle estimates.
2. [Bounded shifted antipodal poles](SHIFTED_ANTIPODAL.md): exact double axial pole with negative coefficient and the uniform integrable shifted profile.
3. [Exact and bounded shifted right-angle and co-ray poles](SHIFTED_RIGHT_AND_CORAY.md): exact mixed and coincident angular powers, signed marked coefficient, and bounded scaled shifts.
4. [Intermediate antipodal and right-angle detuning](INTERMEDIATE_ANTIPODAL_AND_RIGHT.md): matched relative remainder estimates when epsilon is small compared with the detuning, and both fixed-parameter comparabilities.
5. [Intermediate co-ray detuning](INTERMEDIATE_CORAY.md): explicit positive finite-mark term, smaller than the negative leading terms, plus the matched remainder and fixed-parameter all-path conclusion.

## Uniformity audit for compact external data

The fixed-parameter limiting calculations in these dependencies are uniform on the indicated compact external data in the following sense. On each fixed compact angular set away from resonances, epsilon^(-3) Z converges uniformly to a strictly negative continuous coefficient. For each resonance with bounded scaled detuning, the normalized means in the cited shifted limits converge uniformly also in the compact external data, with their limiting magnitudes uniformly separated from zero. In each intermediate regime (detuning tending to zero but its absolute ratio to epsilon tending to infinity) the stated relative remainders tend to zero along arbitrary such sequences in the same compact external data. The following checks justify the uniform uses.

* **Fixed profiles and angles.** A compact subset of the open disk admits an origin-radius bound strictly below one. All original anchor Poisson factors there are positive with uniform upper and positive lower bounds. Their dependence on common rotation is uniformly smooth. Axial coordinate a and finite transverse height t_x remain uniformly bounded, so W_x sqrt(cosh t_x) and its factors exp(-a) and exp(-2a) have uniform positive lower bounds. Limits of fixed-site data in moving angular alignments are therefore uniform as their angles approach a common reference.
* **Rates and pole estimates.** From c_-<=c_i<=c_+ and r_i=1-c_i epsilon, the exact identity for a hot disk denominator is uniformly comparable to c_i^2 epsilon^2 plus squared angular distance. On arcs away from a given ray, the corresponding factors and all nonaligned radial prefactors have uniform positive angular separation. The exact expansion exp(R_i^rad)=(2-c_i epsilon)/(c_i epsilon) and its reciprocal are uniform. For compact angular sets away from the four resonances, one chooses a single separation d and hence disjoint arcs independent of the rates and x. For bounded detuning, the shifted factors c_i^2+(u+shift)^2 are uniformly comparable to 1+u^2 on the relevant compact shift ranges; the rescaled powers thus have a common integrable majorant. In the intermediate regimes, the common core scale chi=sqrt(epsilon |eta|), the dividing small ratios epsilon/chi and chi/|eta|, and the nearest-pole remainder estimates involve only these uniform denominator comparisons. In particular their relative errors do not require a lower bound on a variable angular detuning except for the explicitly assumed hierarchy.
* **True distances and beta.** The exact true cosine laws used in the five proofs give the leading escaping-side scales with uniform relative errors on compact rates and finite positions. At a short or coincident opposite side (the bounded co-ray case) the finite-mark factor is only used as a bounded subleader; f_k is continuous down to D=0 by its defining positive integral. On the long marked sides, J_k(exp(-2D)) tends uniformly to J_k(0)>0 because there are finitely many admitted modes; no large-k interchange occurs. In particular the minimum of pi Cat(k)/4^(k+1) over those modes is strictly positive. The geometry error never requires replacing the true beta with a sign-indefinite correction.
* **Positive magnitude of the limiting signed coefficient.** In disjoint generic peaks the surviving two-mark bracket is at most -2 exp(-a-b), with bounded a,b; the nonaligned other escape's scaled finite profile is positive continuous with a uniform lower bound on the compact separated angles. In shifted antipodal peaks the coefficient C_alpha is a positive product of fixed-site data, c_y^3 c_z^3, and J_k(0); the shifted overlap integral has an explicit uniform positive lower bound by restricting to u in [-1,1]. At right angle the surviving bracket 2 exp(-a)-2 exp(-2a)-2 is strictly negative for all real a and uniformly separated from zero on the given finite-site data. At co-ray the bracket 1-R_y/R_z-R_z/R_y is at most -1. Bounded shifts give uniform positive integrals of both profiles on [-1,1], and the intermediate limits have only the positive finite factors and positive inverse cubes of the compact rates. No limiting negative coefficient tends to zero along a sequence in the specified compact data. The positive finite-mark co-ray term remains relatively O(|eta|), and every other subleading arc is controlled by the same explicit comparisons in the dependencies.

## Exhaustive compactness proof

If the stated single epsilon_0 did not exist, choose a bad sequence epsilon_n tending to zero and admissible c_y,n,c_z,n,x_n,k_n,delta_n with Z_n>=0. By compactness extract convergent rates and finite positions, a fixed integer k, and a limiting relative angle. If that angle is away from {0,pi/2,pi,3pi/2}, the uniform generic negative coefficient contradicts the bad sequence. Otherwise express the actual angle by its small signed detuning eta_n from its limiting resonance. A subsequence either has bounded |eta_n|/epsilon_n, and then a further convergent signed ratio, or has |eta_n|/epsilon_n tending to infinity. The first case contradicts the uniformly negative shifted coefficient; the second contradicts the uniformly negative intermediate leading term. They exhaust all scales even when the sequence alternates between them. Compact uniform eventual negativity follows, without fixing one detuning path in advance.

The same argument can give a uniform C>0 with Z<=-C epsilon^3 after shrinking the threshold: generic coefficients are uniformly comparable to epsilon^3, while each resonant subsequence has magnitude comparable to epsilon^3/(epsilon+|eta|)^p (p=4 antipodal, p=2 right-angle/co-ray). The latter ratio to epsilon^3 actually diverges at resonance. This optional inequality concerns the prephase normalization only. The genuine positive phase preserves the uniform sign but does not preserve this displayed magnitude scale.

This is an asymptotic sign statement for full signed circle averages of comparable escapes, not a sign of the subsequent Haar placement integral, general interior shapes, growing modes, unbounded moving finite data, or arbitrarily incomparable radial schedules. No numerical run was conducted.
