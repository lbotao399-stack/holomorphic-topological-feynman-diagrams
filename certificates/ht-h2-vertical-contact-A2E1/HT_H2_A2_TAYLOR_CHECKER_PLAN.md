# Taylor-cell directed refinement of the A=2 contact

This stages the same fixed branch, exact primitive endpoints, reduced period basis, and master normalization as the original 2048-cell directed checker. The old enclosure contained zero in both components and remains independent provenance. No Taylor checker has been run at this stage.

Use the packed quartic D=P Q and g(t)=1/y_tilde(t), where y_tilde²=(gamma/2)D. For local Taylor coefficients b_j=D^(j)(t)/j! and g_j=g^(j)(t)/j!, the identity 2 D g'+D'g=0 gives
```
g_n = - sum_{j=1}^n (2n-j) b_j g_(n-j) / (2 n b_0).
```
The root value g_0 uses the same exact lower-half branch checks as the first checker. The recurrence follows by equating degree n-1 in the differential identity; it remains valid for derivative enclosure by interval propagation over an entire cell. The nonconstant basis is (t²+alpha t)g, so its Taylor coefficient is (t²+alpha t)g_n +(2t+alpha)g_(n-1)+g_(n-2), with nonexistent terms zero. Under the affine t(z) interval map, the cell integrand includes dt/dz and its nth Taylor coefficient is multiplied by (dt/dz)^(n+1).

On each of 256 equal z cells per side, with width h and midpoint m, bound the integral of either complex component by
```
h f(m) + (h³/12) f''(m)/2!  +/-  (h⁵/80) sup_cell |f''''/4!|.
```
This is the symmetric Taylor formula through cubic order: odd terms integrate to zero, and integrating |z-m|^4 gives h⁵/80. Bounds are applied separately to real and imaginary components. The checker computes the zeroth and second coefficient in directed point boxes at the midpoint, the fourth in the entire cell, and all powers and sums in outward 192-bit dyadics. Thus this is a fourth-order global integration error bound for uniformly bounded fourth derivatives, not an extrapolation from comparing grids. The same packet digest, direct-vs-polynomial star crosschecks, curve-square checks, and separate Euler master bound with its germ overlap remain unchanged.

Replay proposal, not executed:
```sh
python ht-h2-A2-contact-directed-taylor.py ht-h2-A2-E1-derham.json
```
Only a directed interval excluding zero supports a nonzero conclusion. Any later run should retain the original 2048-cell interval and compare the boxes in exact rationals. No physical contour or generic definite-value conclusion is involved.
