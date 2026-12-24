# Logarithm in the auxiliary dual period at the H2 nodal point

Fix E=1/2 and the chosen local vertical branch. Normalize the longitudinal contour differential by dividing it by pi. Use a local analytic smoothing parameter s(A) with simple zero at A=1. Orient the vanishing cycle delta by the positively oriented t circle on the sheet reaching the normalized point (i,+2) via the previously specified quarter-arc. Select the orientation of the dual cycle beta so positive monodromy sends beta to beta+delta in compact homology. This convention fixes the following sign; reversing either relevant intersection convention changes it accordingly.

Let V(A)=integral_delta omega and B(A)=integral_beta omega. The former is defined on a fixed lifted circle away from the moving poles, so it extends holomorphically through the degeneration. Since the differential has no residues for A!=1, any additional puncture meridians in a homology representative contribute zero. Thus on a simply connected punctured sector the latter has the invariant decomposition
```
B(A) = V(A)/(2 pi i) Log s(A) + H(A).
```
Here Log uses the same oriented parameter continuation; H is single-valued holomorphic on the punctured parameter disc. Changing s by a holomorphic unit or changing the Log by a constant multiple of 2 pi i changes H by a single-valued holomorphic term, not the coefficient of the logarithm. The coefficient at the nodal point is exactly
```
V(1)/(2 pi i) = g (p0+q0 M),
g=-8^7 sqrt(32)/3,
```
with p0,q0 the pinned Laurent residues on the anchor positive conic sheet from the colliding-cycle proof. This coefficient is nonzero. Restoring the undivided differential multiplies all these periods and the coefficient by pi.

For clarity about normalization, in the anchor coordinates U_1=(t-i)^2/(8t) and sqrt(U_1)sqrt(W_e)=(t-i)y_e/(sqrt(32)t) on the continued branch, hence
```
U_1^(-7)/[sqrt(U_1)sqrt(W_e)]
  = 8^7 sqrt(32)t^8/[(t-i)^15 y_e].
```
The remaining contour prefactor per monomial of W power k is -e*pi/[2C(k-13/2)], with dq=ds_projective/2 and C=3/2. The pinned residue program already accounts for the factor 1/(k-13/2), so stripping pi multiplies its scaled residue by -e*8^7 sqrt(32)/3. The scaled residues on the two sides are opposite, and the e factors are opposite, yielding the same g(p0+q0 M) on the designated normalized sheets. No factor of one half from the radial regulator, nor factor two from reflecting two joint points, is part of this auxiliary one-edge differential period.

## A coarse regularity bound for the single-valued remainder

In the neck let x be the t coordinate translated to the midpoint of the colliding quadratic roots. After multiplying by a local nonvanishing analytic factor, P is x²-s. The other quadratic is separated from zero there. The signed differential in the t coordinate is bounded in modulus by a constant times |P|^(-15/2)|dx| away from the two moving roots: the normalized representation is H dt/(P^7 Q^6 y) and the parameter coefficients are bounded on a closed small neighborhood. Choose a dual representative with two radial legs from fixed radius to K sqrt(|s|), away from the moving root angles (a finite sector cover suffices), and a connecting scaled path x=sqrt(s) xi staying a positive scaled distance from both roots. Such a connector can wind around one root to exchange sheets while avoiding the other root, and can be chosen of uniformly bounded scaled length on a fixed angular sector. On the legs |P| is bounded below by a constant multiple of |x|², so the integrated absolute bound is O(|s|^-7). The connector has |P| comparable to |s| and length O(sqrt(|s|)), giving the same bound. Outside the neck the dual representative can stay away from the other meromorphic poles on a compact set, with bounded contribution. This proves a coarse bound for a representative dual period on each sector. A fixed transported beta with unit intersection can differ by a fixed invariant homology period and fixed zero-residue meridians, which do not worsen this bound. Hence H is single-valued and O(|s|^-7+|Log s|) on a fundamental sector, and has at most a pole of order seven at s=0. No claim is made that this pole is present, what its coefficient is, or that separate chosen basis integrals are finite.

The nonzero logarithmic coefficient obstructs representing this particular auxiliary dual period, or a same-differential cycle with a nonzero dual component, by a single-valued holomorphic marked contact plus single-valued local corrections on the punctured disc. It also witnesses a nontrivial cycle pairing of this second-kind differential. It does not obstruct the actual marked positive-real arcs from being regular: their integrands and paths stay uniformly clear of the neck and are independently holomorphic. One cannot use this auxiliary monodromy to choose a physical Gaussian cycle, compare inequivalent slit prescriptions, or infer arithmetic properties of a definite value. No computation or publication was performed.
