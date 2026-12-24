# Size of the negative comparable two-escape tail after the true phase

This is a sizing estimate for the part of the original physical integration with two labelled comparable escaping radii and a compact third point. It concerns the signed contribution after common-circle averaging, not the pointwise absolute integral and not the whole sign.

Fix k>=0, j=k+1, let the finite point x range over a fixed rotation-invariant compact subdisk of positive hyperbolic area, and choose a fixed interval 0<c_-<c_+<infinity. Set r_y=1-T, r_z=1-c T, c in [c_-,c_+], 0<T<T_0. Here r are Poincare radii about the same fixed origin used for the signed circle average. Use the compact uniform theorem with actual original signed A-E profiles and true marked side weights.

## Exact original position and phase scaling

For each escape dA=4r dr dtheta/(1-r^2)^2. The radial map (T,c) -> (r_y,r_z) has absolute Jacobian T, so after factoring common rotation and relative angle the two-site radial measure is bounded above and below by positive constants times
    T^(-3) dT dc.
To see that the circle average is applicable inside the original measure, use y's angle as the common rotation; parametrize x by its inverse-rotated location in the same compact subdisk and z by its angle relative to y. Hyperbolic area and that compact owner are rotation invariant. The two-angle Jacobian for (y-angle,relative angle) is one. The normalized common-circle phase integral therefore leaves the actual residual measure dA_x dc dT d(delta) with exactly this radial factor up to common positive normalizations. No uniformization of the Poisson weights occurs; those were retained inside the signed average.

Let d=dist_circle(delta,0) in [0,pi]. The two true legs to x are each log(1/T)+O(1), uniformly by the triangle inequality through the origin and compactness of the x owner. For the opposite side between the two escapes the exact law is
    cosh D_yz = cosh(R_y^rad-R_z^rad)
                + sinh R_y^rad sinh R_z^rad (1-cos delta).
The first term is uniformly comparable to one for c in the fixed positive interval, and the second is comparable to (d/T)^2, since 1-cos delta is comparable to d^2 on this angle range. Thus exp D_yz is comparable to 1+(d/T)^2. The original true common phase is consequently
    exp[-j L_true] comparable to T^(2j) (1+(d/T)^2)^(-j),
uniformly over the owner. This includes the different phase damping at co-ray overlap rather than imposing the generic value there.

## Integrate the signed magnitude by fixed angular sectors

All comparabilities below are two-sided after taking T_0 sufficiently small. The compact sign theorem and its companion neighborhood proofs provide such uniform comparabilities at the indicated fixed external compact ranges: the same bounded/intermediate subsequence proof yields a lower and upper bound on each normalized limiting magnitude. Distinct sector widths can be chosen fixed and disjoint. At the two symmetric right-angle sectors the statement applies separately to either or to their union.

* **Co-ray sector.** With d small, the negative prephase magnitude is comparable to T^3/(T+d)^2. After the radial factor and true phase, its relative-angle integral at fixed T is comparable to
      T^(2j) integral_0^d0 (1+(d/T)^2)^(-j)/(T+d)^2 dd
        comparable to T^(2j-1).
  Substitute u=d/T. The resulting positive integral has finite positive limiting value for fixed j>=1. Integrating T gives signed tail magnitude comparable to T_0^(2j).
* **Antipodal sector.** With eta the local angular detuning from pi, d stays bounded below, so the phase is comparable to T^(4j). The prephase magnitude is comparable to T^3/(T+|eta|)^4. The angular integral after radial normalization is comparable to T^(4j-3), and the signed tail magnitude is comparable to T_0^(4j-2).
* **Right-angle sectors.** d again stays bounded below. With eta the detuning from the relevant right angle, the prephase magnitude is comparable to T^3/(T+|eta|)^2. The normalized angular integral is comparable to T^(4j-1), and the signed tail magnitude is comparable to T_0^(4j).
* **Compact generic angles.** The prephase magnitude is comparable to T^3 uniformly there, and d bounded below gives true phase comparable to T^(4j). The radial factor cancels the prephase power, so a generic angular sector of fixed positive measure contributes signed tail magnitude comparable to T_0^(4j+1).

The c and x integrations contribute finite positive factors on their chosen compact ranges. Each sign-adjusted circle mean in this sufficiently small tail is negative, so the separate sector magnitudes add. At mode k=1 (j=2), the total comparable far tail is of order T_0^4, and its slower-decaying sector is co-ray. At k=0 the co-ray and antipodal sectors both have order T_0^2. Fixed finite-mode integrability and the circle fold justify this computation on the assigned owner; no assertion is made about summing k simultaneously.

## Limitation for the full contrast

This genuinely negative tail tends to zero as its cutoff T_0 tends to zero. It cannot by itself dominate a fixed positive placement mass supported in a compact bulk owner: the known finite open positive pointwise configurations yield some such mass after restricting a compact neighborhood, even though their signed circle mean need not be positive. Conversely the existence of such a positive placement patch does not order the compact signed integral, because it leaves genuine negative counterparts. This sizing estimate therefore neither proves nor rules out a whole sign. The comparable-tail hypotheses are essential here; it does not cover vanishing or diverging radial ratios, a third escaping point, or a growing mode. No numerical run or ledger debit was used.
