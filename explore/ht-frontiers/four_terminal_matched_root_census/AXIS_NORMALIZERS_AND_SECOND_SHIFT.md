# Public-safe axis normalization and exact second physical phase shift
This note distinguishes the original angular source represented by U_j from the unscaled density-gauge source represented by V_j. All identities outside axes hold in the physical interior and extend only when their factors have the stated limits. No claim about unspecified additional prefactors of the full graph outside these two source gauges.

## Direct source normalizer, not inferred by root comparison
The pinned n=0 source generator identity is
U_j(x,z,k)=96δ z²(1−k)^3 (1−t) V_j(1−x) [2/(1+b)]^j (1−qx)^2,
δ=1−z, z=1/b, k=t/(1+t), q=(1+z)k. The pinned angular integral H_ang uses arcsine probability dx/[π√(x(1−x))], uniform ds, angular denominator (1−qx)^(3/2), and sum U_j(ξs)^j e^(ξxs). The unscaled density-gauge angular expression H_phys uses dx ds/√[x(1−x)], √L(x), and sum (1−t)V_j(1−x)[2ξs/(1+b)]^j e^(ξxs); equivalently its coefficient after moving from s to xs is the pinned vv_j/√p with vv_j=(1−t)V_j(1−x)(2/(1+b))^j L/x^(j+1), p=x(1−x)L. Since L=(1−qx)/(1−q), substitution in the original angular integral gives the **exact scalar relation**
H_ang=𝒩 H_phys, 𝒩=96δ z²√(1−q)/[π(1+t)^3]>0
in the interior; same for G=e^−ξH.

- b=1 with fixed 0<t<1: 𝒩 vanishes linearly in δ. The negative b=1 formula is the finite limit of **H_ang**, a renormalized source. In the density gauge the precise statement is δ H_phys→[π(1+t)^3/(96√v)] H_ang|_(b=1)<0, v=1−2k>0; H_phys itself does not have a finite b=1 value at finite phase. Thus avoid saying the unnormalized graph is evaluated at b=1.
- t=1 with fixed b>1: 𝒩 has strictly positive finite limit and the products (1−t)V_j continue by the pinned algebra, so signs, roots and multiplicities are genuine physical limiting density-gauge statements. At fixed t=1 then b↓1, 𝒩∼12 δ^(3/2)/(π√2) and, on compact scaled positive ρ, δ^−3 G_ang→J(ρ,0). Equivalently δ^−3/2 G_phys→(π√2/12)J(ρ,0). The source thus degenerates, but its nearby positive root remains meaningful.
- The raw joint value at b=t=1 is not assigned a root count by angular renormalization. The two different axis profiles and positive normalizations cannot be interchanged silently.

## Exact next coefficient on physical t=1 axis
For δ=1−1/b→0 with t=1, let r0 be the sole scaled positive limiting root from the prior axis note, satisfying (2−r0)K0(r0/4)=r0 K1(r0/4). Then the physical phase is
ξ_old = r0/δ −(r0+1)/2 + δ (r0−2)/(8r0) + O(δ²).
In particular the second location coefficient is also strictly negative (0<r0<1).

Derivation at η=0 uses corner wedge x=1−δu, xs=1−δv and ρ=r compact positive near r0. The angular weight beyond its limiting factor is (1−δu)^−3/2 [1−δ u/(2(u+a))]^−3/2, a=1/2. The actual power s^j=[1−δ(v−u)/(1−δu)]^j, and averaging over v−u conditional Exp(r) gives 1−jδ/r+δ²[−j u/r+j(j−1)/r²]+O(δ³ polynomial). Expand also pinned U_j through δ^(j+5). Extending the wedge is justified with uniform polynomial exponential moments on x≥1/2 and the usual exponentially small x<1/2 tail. Thus I_δ=πr δ^−3 G_ang=I0+δ I1+δ² I2+O(δ³), with at least one r derivative uniformly on the fixed phase tube. Coefficients reduce to m0,m1 under the exact elliptic-exponential weight by the earlier recurrence and one extra denominator moment:
Z_n=∫u^n w/(u+a), Y_n=∫u^n w/(u+a)^2,
Z_n=m_(n−1)−aZ_(n−1), Y_n=Z_(n−1)−aY_(n−1),
Y0=(2Z0+rR)/(5a/2), R=∫u/(u+a)w.
The last identity is integration of (u w/(u+a))′ with zero boundary terms. At r0 use h=m1/m0=r/[2(1−r)] from the exact paired bracket. With c1=−(r+1)/2 known, root Taylor gives c2=−[I2+c1 I1′+c1² I0″/2]/I0′. The pinned exact symbolic reduction gives c2=(r−2)/(8r) at that moment ratio. Compact simplicity bounds I0′ away from zero and transfers the expansion, with positive gauge normalization irrelevant to zeros.


For the Bessel profiles and first shift see [the axial source theorem](PHYSICAL_AXES.md). Replay `python check_axis_second_shift.py scaled_u.json` with the same immutable input.
