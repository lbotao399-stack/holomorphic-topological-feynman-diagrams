# Wall detours: exact primitive, integrable edge ends and a truncated jump

This statement concerns the independent-width split chart at the ordinary wall and uses the half-power branch with the same incoming lift on both detours. It is not an identification of a physical Gaussian contour.

## Verified input pins

- Phase-cone and open-edge bypass package: SHA-256 60676c92da5dd68f3b02806baedb8f7594c2b800e2a7290fa12a5d2cd5c496fa.
- Wall fiber crossing and half-monodromy: SHA-256 314ab9625bf0fbf69610927b2e698fa99f83fcd540bb0d8f1a7c4c69803af58b.
- The canonical expanded signed-row table is ht-h2-full-T-edge-signed-rows-2026-12-22.tsv, SHA-256 9b59041716ee799325247f7e348585701ac9048d8d49357ddce509d3879bab75. The prior vertex/axis support replay (ht-h2-vertex-angular-support-replay.py, SHA-256 05eb680a39aa652ea9db4bbbaa058814ff122d7fa0208a360980c3f6a0fbff94) checks the exact minima i+j+p=5 and i+j+k+2p=9 across that full table. Here i,j,k are powers of ax,by,z and p is the power of U. Only these lower bounds from the signed rows, not a presumed stronger cancellation, are used below.

## Exact fiber primitive and short-sector bounds

The affected edge coordinate is z0 in (0,1), and r=y is transverse. Write b/a=-kappa+i eta, c=b/z0 and xi=x-kappa r. The normalized star is
```
D=U/(a z0)=(1+c r)(xi-xi_*),
xi_* = -(i eta r+kappa c r²)/(1+c r).
```
Along the closed edge the complementary star V=ab+(a+b)(1-z0) has a uniform nonzero component perpendicular to the line of a,b at the ordinary wall. It remains separated from zero in a small parameter neighborhood and an edge tube. Fix its compatible local branch. The same signed density restricted to a holomorphic xi fiber has form G_r(xi)D^(-11/2) dxi, where G_r includes the fixed factor (a z0)^(-11/2). An arbitrary smooth nonholomorphic fiber multiplier is not part of this claim.

For z=sqrt(D), use g(D)=G_r(xi_*+D/(1+c r))/(1+c r)=sum g_n D^n. The exact lifted primitive is the odd function
```
P(z)=2 sum g_n z^(2n-9)/(2n-9).
```
There is no residue at z=0. Any two detours starting on the same incoming lift and ending at opposite outgoing lifts differ by the signed endpoint term; lower minus upper is -2P(z_out,upper). This accounts for the actual local Laurent singularities and does not set the primitive to zero. The constant square-root unit and downstream lift remain the ones fixed by the wall fiber convention.

For r<=c_* z0 with small fixed c_* and short endpoints |D_out| comparable to r in a strictly larger analytic disk of radius comparable to r, the shrinking row factors give the bound
```
r^(i+j+p) z0^(k+p) <= r^5 z0^4.
```
The inequality uses both exact support orders and r<=z0<=1. Including the factor z0^(-11/2), the Cauchy estimate for the primitive yields
```
|P(z_out)| <= C r^5 z0^(4-11/2) r^(-9/2)
            = C r^(1/2) z0^(-3/2).
```
Thus 0<r<c_* z0 integrates to O(c_*^(3/2)) per unit edge coordinate; a small z0 interval at the zero vertex contributes O(z_cut). At z0 close to one the normal prefactor is nonzero uniformly and the z face is tangential to the fiber, so the O(r^(1/2)) bound holds up to that end. These are bounds for actual detour integrals with holomorphic test factors, not absolute real-contour bounds at the crossing.

## A larger but prescribed outgoing cap

For a short angular advance eta>0 past this ordinary wall, the real crossing occurs at
```
r_*(eta,z0)/z0 = -eta/(eta b_R+kappa b_I) = O(eta),
```
where b_I<0 is bounded away from zero nearby. Monotonicity of this quotient in a sufficiently small path interval shows that the fibers crossed since the wall are exactly 0<r<r_* within this tube. In a model that prescribes the two different bypass lifts on just these fibers and an outgoing cap x=sigma z0 for fixed small sigma>0, the outer endpoint satisfies |D_out| comparable to z0, and a strictly larger disk of radius O(z0) stays inside the holomorphic edge tube for sufficiently small eta. The endpoint primitive is smooth for z0>0 (on its fixed lift). On that disk all shrinking coordinate widths are O(z0), U is O(z0²), and the vertex support gives numerator O(z0^9). Hence
```
|P(z_out)| <= C z0^9 z0^(-11/2) z0^(-9/2) = C z0^(-1).
```
Integrating the fiberwise difference -2P over the prescribed crossed region gives an O(eta) bound. The portion z0<z_cut is O(eta z_cut); the omitted small-r cap 0<r<delta z0 contributes O(delta). Thus this truncated, holomorphic fiber-paired jump is exactly an endpoint integral with a vanishing small cap. Its finite nonzero value or sign has not been established.

A full relative two-chain with a prescribed outer outgoing sheet may have to add pieces at the transverse cut between crossed and uncrossed fibers, or along a boundary used to attach these short charts. The lemma above computes the stated paired fiber integrals, not those additional pieces. It therefore does not identify the entire ordinary-wall jump of an unspecified global chain. Nonholomorphic regulators, and the different target charts in which V also becomes small, need separate matching. No comparison with the original Gaussian contour follows.
