# A local shortcut integral reduces to a twisted endpoint

Fix an interior point of the affected open z-edge and a compact neighboring edge segment, away from endpoints and any joint U,V zero. Let r=y>0 be small and use the wall fiber normal variable xi=x-kappa r. In this chart the normalized single star is
```
D=(1+c r)(xi-xi_*).
```
The complementary star stays nonzero. After fixing its local branch and the smooth channel factors, the actual signed longitudinal density in a fiber has form
```
G_r(xi) D^(-11/2) dxi,
```
with G_r holomorphic on a disk about xi_* for sufficiently small detuning and r. This statement uses the actual signed row expression and its compatible channel germ only in this single-star chart. A holomorphic test factor is permitted here; an arbitrary smooth nonholomorphic factor is not included in the short primitive identity.

Use z=sqrt(D) as branched-cover coordinate. Since dxi=dD/(1+c r), define
```
g_r(D)= G_r(xi_*+D/(1+c r))/(1+c r)
      = sum_{n>=0} g_{r,n} D^n.
```
The lifted differential is 2 sum g_{r,n} z^(2n-10) dz. Every exponent is even, so there is no z^-1 residue. It has the unique odd local primitive
```
P_r(z)=2 sum_{n>=0} g_{r,n} z^(2n-9)/(2n-9).
```
This converges on the corresponding lifted disk punctured at zero. It includes its full Laurent singular part; no arbitrary normalization constant is used. Consequently, for any shortcut arc staying within this punctured disk, the fiber integral is exactly the primitive at the outgoing lift minus that at the incoming lift. If two detours start at the same lift and end at opposite lifts of the same geometric outgoing endpoint, their integrals differ by twice that endpoint primitive with the orientation sign. In particular, taking upper as the reference path, lower minus upper is -2 P_r(z_out,upper). An arc winding an additional even number of meridians gives the same endpoints on the double cover and the same integral. This is a twisted boundary statement, not zero holonomy and not a claim that the endpoint primitive vanishes for the actual density.

## Uniform small-corner bound for short endpoints

Choose endpoints with xi of order r and |xi-xi_*| bounded below by a positive multiple of r, staying in the inward geometric interval. This is possible uniformly for small detuning by using opposite fixed xi/r values in a sufficiently small interval strictly above the x=0 face at xi/r=-kappa. Choose a larger surrounding complex disk of D radius Rr and a fixed strict ratio between endpoint |D| and that radius. Since i+j+p_row>=5 in every literal row for the z-edge, the numerator is O(r^5) on that scaled disk: x and y are O(r), and the small U factor is O(r), while channel and complementary-star factors are uniformly bounded away from any singularity there. The factor (1+c r)^-1 is bounded. Thus Cauchy's coefficient estimate gives |g_{r,n}| <= C r^5/(Rr)^n. At either short endpoint, |D| is comparable to r and bounded by a strict fixed fraction of Rr. The Laurent primitive is then bounded by
```
|P_r(z)| <= C' r^5 |D|^(-9/2) = O(r^(1/2)).
```
The integrated difference of such short-arc detours over 0<r<r0 is therefore O(r0^(3/2)), uniformly in this compact single-star chart and specified short endpoints. This estimate concerns the exact detour integrals on holomorphic fibers, not absolute integration along an undeformed crossing path. It does not evaluate the remaining positive-r endpoint integral, constrain long shortcut endpoints, include a nonholomorphic regulator, or account for the separate doubled-star contact asymptotics when V also becomes small. No physical Gaussian contour or total integrated jump is determined.
