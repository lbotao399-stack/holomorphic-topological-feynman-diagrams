# Short single-star detours at the two ends of the wall edge

This estimate remains at the ordinary common-phase wall on the explicitly specified independent-width path, with parameters in a small neighborhood of that wall. It does not address the later doubled-star joint zeros of the imaginary-ray target. Write z0 in (0,1) for the affected z-axis coordinate and r=y for the transverse fiber parameter. Use the same holomorphic short-fiber prescription and inward endpoints as in the wall primitive calculation.

On the wall a and b are opposite rays with ab not collinear with them. Along the entire closed z-axis,
```
V(0,0,z0)=ab+(a+b)(1-z0).
```
Its modulus has a positive lower bound independent of z0 because its component perpendicular to the line of a,b is the nonzero such component of ab. This stays true in a sufficiently small parameter neighborhood and a small spatial tube. In particular V approaches T!=0 at z0=0 and ab!=0 at z0=1: neither end is a doubled-star collision on this wall.

## End near z0=0: use the vertex order together with the axis order

For r<=c_* z0 with fixed sufficiently small c_*, use x,xi=O(r) on a complex scaled disk around the fiber zero. The actual U is a z0 D, with D of order r on the short endpoints and on a bounding disk. The holomorphic factors 1+b r/z0 and V stay separated from zero. Each literal numerator row has
```
i+j+p >= 5,    i+j+k+2p >= 9.
```
Its shrinking factors on this disk are bounded by a constant times r^(i+j+p) z0^(k+p); hence the signed sum is O(r^5 z0^4), uniformly since r<=c_* z0 and z0<=1. This bound uses the actual signed support, not an extrapolation from just the local axis order. Incorporating (a z0)^(-11/2) into the amplitude multiplying D^(-11/2), the odd local fiber primitive at the short endpoints obeys
```
|P_out| <= C r^(1/2) z0^(-3/2).
```
It follows that the integrated shortcut difference over 0<r<c_* z0 is uniformly O(c_*^(3/2)) per unit z0; over 0<z0<z_cut it is O(c_*^(3/2) z_cut). This controls the shrinking open-edge end provided that the endpoints stay |D| comparable to r and the same fixed-fraction analytic-disk condition is kept.

The exact moving-puncture crossing lies in just this scale sector. Indeed its real crossing equation for b/a=-kappa+i eta is
```
eta + (eta b_R+kappa b_I)(r/z0)=0.
```
Near the wall b_I<0 and kappa>0 bounded away from zero, and eta is small. A positive crossing has r/z0=-eta/(eta b_R+kappa b_I)=O(|eta|), independently of z0. Thus no new real shortcut crossing is forced in the balanced or larger r/z0 portions of this wall chart for sufficiently small detuning. In the balanced sector where x,y,z0 are comparable and away from the z-axis cone, U/z0² is uniformly nonzero at the wall and remains so on compact angular pieces, so the ordinary radial vertex power is integrable there. The other two axis charts keep real rank two and the exact order-five normal support. This does not define a global simplex deformation.

## End near z0=1: ordinary one-sided edge chart

For z0 bounded below near one, the prefactor a z0 is nonzero uniformly and c=b/z0 stays bounded. At z0=1 the inward face is tangential to the x,y fiber, not a new normal pinch. The signed order-five bound gives the earlier O(r^1/2) bound on the odd shortcut primitive uniformly up to the face; integrating in r and over a shrinking z0 interval preserves integrability.

These estimates control the local short detour difference at both wall-edge ends. They do not evaluate the finite detour integral over the rest of the edge, specify long endpoints or the transported global relative chain, or convert the branch-matched holomorphic local density to a nonholomorphic regulator. At a separate parameter point where V also vanishes, these estimates lose their uniform nonzero V factor and the doubled-star normal and radial matching must be supplied separately. No physical Gaussian contour is inferred.
