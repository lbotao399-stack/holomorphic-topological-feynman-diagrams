# Exact full-height physical benchmarks outside the common-pin radius

This result is pointwise in all three transverse heights after the established exact permutation/anchor pairing, so it proves strictly negative regular conditional integrals on explicit finite axial slices without any quadrature or tiny-radius argument. It is not a global regular sign.

## Triangle kernel with a fixed axial separation parameter

For any fixed axial separation d≥0 and any heights t_i,t_l, let D(d;t_i,t_l) be their true hyperbolic distance. Define
 K_k(d;t_i,t_l)=sqrt(c_i c_l) exp(D/2)J_k(exp(−2D)), c_h=sech t_h.
The permutation coefficient B_h for the opposite edge is K_k(d_edge;t_i,t_l)/sqrt(c_1c_2c_3), with the same positive denominator for every mark. The kernel K_k is increasing in d by actual Fermi distance monotonicity and the positive slope of exp(D/2)J_k(exp(−2D)).

For each fixed d, K_k(d;·,·) satisfies the triangle inequality in heights, although it need not vanish on the diagonal. To prove it, take b=tanh t_i, b'=tanh t_l and C=cosh d. Within the exact positive beta integral, the kernel's squared elementary factor is
 c_i c_l[e^D−w² e^(−D)] = (1−w²) A_C(b,b') + (1+w²) G_C(b,b'),
 A_C(b,b')=C−bb',
 G_C(b,b')=sqrt[(b−b')²+2(C−1)(1−bb')+(C−1)²].
These identities follow directly from c_i c_l cosh D=C−bb' and the corresponding sinh. For an intermediate p∈[−1,1],
 A_C(b,p)+A_C(p,b')−A_C(b,b') = C−p(b+b')+bb'≥0.
The expression is bilinear in b,b' and its minimum on their square is nonnegative at the four corners for C≥1. In particular sqrt(1−bb') is separately subadditive, from C=1 and sqrt(x+y)≤sqrt x+sqrt y. The three entries of the Euclidean norm defining G_C are then componentwise subadditive: absolute difference, sqrt[2(C−1)] times sqrt(1−bb'), and the constant C−1. Minkowski implies subadditivity of G_C. The whole elementary squared factor is a nonnegative linear combination of two subadditive quantities. Taking square roots and integrating against the true positive w^(2k)sqrt(1−w²)dw proves the claimed triangle inequality, with no change to beta or to the site factors.

## Actual finite axial sign benchmarks

Sort the axial coordinates and write the gaps a,b with a≤b. The mark opposite the smallest axial edge a has nonpositive U_3. By the proved triangle inequality at the common parameter d=a, then monotonicity in d, its physical weight satisfies
 B_3≤B_1+B_2
for EVERY triple of heights. Indeed the two other axial edge parameters b and a+b are at least a. Whenever the unweighted score margins U_1>|U_3| and U_2>|U_3| hold, the exact permutation E−A score Σ B_i U_i is then strictly positive at every height:
 B_1U_1+B_2U_2+B_3U_3 ≥ B_1(U_1−|U_3|)+B_2(U_2−|U_3|)>0.
The physical orbit regular sign is opposite. Conditioning over the entire true pinned height measure preserves its strict negative sign as long as s_i are nonzero so that each normalized pin law is defined.

* Any exactly repeated pair of axial values, with nonzero gap b to the third, is an exact family. Here a=0, U_1=U_2=cosh(b/2)|U_3|>|U_3|, from the elementary cosh differences. For example (-log2,-log2,+log2) gives ratio 5/4 exactly and all pins are nonzero. This is far outside the tiny common-pin radius and holds in particular for k1, with all transverse/ideal heights integrated.
* A strictly distinct exact family point: a=2log(33/32), b=log4, choose s_1=-log2 and obtain s_2,s_3 by adding these gaps. The exact rational-cosh check gives U_3<0 and min(U_1+U_3,U_2+U_3)=281410871/2355167232>0. All pins are nonzero, and the margins persist on an open neighborhood in the two axial gaps. This benchmark is not a limiting coalescence or small-amplitude inference.

The benchmark is valid even when some height tuples vastly violate the old global B_max/B_min sufficient ceiling; the physically relevant inequality is the linked three-kernel triangle on the side carrying the negative score. Neither example asserts any bound on the complementary axial masks or the fully integrated regular endpoint, and no broad quadrature is needed.


Run `python3 ht_mixed_K5_EA_axial_benchmark_kernel_triangle.py` for the exact finite rational margins. The kernel comparison is analytical. The oriented per-mark decomposition is recorded in [the paired score](ht_mixed_K5_EA_permutation_Jensen_covariance.md).
