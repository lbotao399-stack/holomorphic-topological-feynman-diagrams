# A fixed-period obstruction from the internal volume

On $\mathbb R^{1,2}\times S_1\times S_2$ use the [parallel self-dual flux](k3.md) with $|G_4|^2=0$ in the complex bilinear pairing. Take $S_1$ to be K3 and $S_2$ either K3 or a flat four-torus with periodic spinors. Keep the cohomology class of $G_4$ fixed. The positive volumes are $V_1,V_2$. For either product $\det_{\rm par}\Gamma(G)$ denotes the determinant on the four parallel positive-chirality spinors of the eight-manifold.

**A flat three-dimensional continuation through the first local eight-derivative correction requires**
$$
 \det_{\rm par}\Gamma(G)=0 .
$$
For $m=0$ the same necessary condition holds if the three-dimensional space acquires curvature. Arbitrary internal first-order changes of the metric, warp factor and flux representative respecting external maximal symmetry are allowed. Use the [proposed action (2.1), (2.5)](https://arxiv.org/pdf/2612.29286v1#page=8) at tree level in the corrected equations, treating its eight-derivative terms as first order. The flux in this test is complex and held finite in that expansion. The [real quantized example](k3.md#primitive-22-flux-and-an-integral-test) uses a different expansion.

## Projection of the full equations

Use an internal length multiplier $r$ with the external metric in three-dimensional Einstein frame,
$$
 ds_{11}^2=r^{-16}ds_3^2+r^2(ds_1^2+ds_2^2).
$$
At fixed differential form the orthonormal components $m,f_i$ scale by $r^{-4}$. Self-duality and nullity persist. For every constant $r$ the two-derivative equations hold with flat external metric. The derivative of this family is a zero mode of the linearized two-derivative operator.

Pair the first-order equations with this zero mode, integrating over the compact space. The contribution of a first-order field change to the two-derivative equations is zero by symmetry of the second variation. Explicitly, varying the leading field equations on the whole family gives zero against every fixed test perturbation. Interchanging the two variations by integration by parts gives the required projection. This also holds for distributional first-order corrections paired with the smooth mode. The external curvature cannot enter this projection since its coefficient is $r^{-24}r^8r^{16}=1$ times $V_1V_2/(2\kappa_{11}^2)$. First-order field redefinitions add leading equations of motion to the action, identically zero along the family.

The integrated membrane equation fixes the net number of space-filling membranes to $N=\chi(S_2)$, the Euler number of the second factor. Indeed $\int G_4\wedge G_4=0$ throughout the fixed class, and $\int X_8=-24\chi(S_2)/24$. Take this minimal number of oriented membranes without additional brane and antibrane pairs. Include their leading tension and charge at the order of the curvature coupling. Their tension cancels the pure curvature term for every $r$ in units of $T_{\mathrm{M2}}$ per external Einstein-frame volume,
$$
 r^{-24}\left[48 b_1(768\pi^2)(32\pi^2\chi(S_2))-N\right]=0 .
$$
The coupling to the external three-form cancels by the same integrated charge equation. For the torus no source action is needed. An electric first-order flux with three external legs and a harmonic torus one-form pairs to zero with the leading magnetic flux. Terms containing $\nabla G_4$ vanish identically along the family, which suffices for this variation.

## Two independent powers of the volume

By the [contraction identities](k3.md#clifford-eigenvalues-and-tensor-calculation) the remaining action per external volume, divided by $T_{\mathrm{M2}}$, is
$$
 \det_{\rm par}\Gamma(G)\left[
 \frac{V_2+\chi(S_2)V_1/24}{1024\pi^2}\,r^{-36}
 +\frac{V_1 V_2m^4}{524288\pi^4}\,r^{-48}
 \right].
$$
Here the determinant and $m$ are taken at $r=1$. The mixed term has measure $r^{-16}$, curvature square $r^{-4}$ and four fluxes $r^{-16}$. Eight fluxes give $r^{-32}$ instead of the curvature and flux product. The two coefficients after integration follow from $3b_1(768\pi^2)/2$ and $9b_1/4$, respectively.

A constant external metric variation is another leading zero mode for flat continuation. It sets the value at $r=1$ to zero. The volume mode sets the derivative there to zero. The determinant of the two equations on the two coefficients is
$$
 \det\begin{pmatrix}1&1\\-36&-48\end{pmatrix}=-12 .
$$
Thus both coefficients vanish, forcing the spinor determinant to vanish. If external curvature is allowed and the determinant is nonzero, the derivative equation alone requires
$$
 m^4=-384\pi^2\left(\frac1{V_1}+\frac{\chi(S_2)}{24 V_2}\right).
$$
This is only a necessary condition.

## A source-free counterexample to the pointwise test

For $m=f_3=0$, $f_2=\mathrm i f_1\ne0$, the positive spinor matrix has a four-dimensional kernel and $\det_{\rm par}\Gamma(G)=1024 f_1^4$. On K3 times a four-torus there are also four parallel spinors of negative chirality. Clifford multiplication by a unit torus direction maps these isomorphically to the parallel positive space. Thus the [internal equation](README.md#why-the-determinant-tests-the-field-equations) excludes negative parallel supersymmetry parameters when the positive parallel block is invertible. The curvature contribution is
$$
 \frac{f_1^4 V_2}{\pi^2}r^{-36},\qquad
 \left.\frac{d}{dr}\frac{f_1^4 V_2}{\pi^2}r^{-36}\right|_{r=1}
 =-\frac{36 f_1^4 V_2}{\pi^2}\ne0 .
$$
Hence even with zero integrated charge, zero flat eight-flux density and arbitrary first-order warping, the projected equation fails. On K3 times K3 the derivative is $-36 f_1^4(V_1+V_2)/\pi^2$ after cancellation of the 24 membrane tensions.

[Exact scale variations](volume.py) · [both Euler numbers and separate length variations](volume.log)

~~~sh
python3 -IB volume.py | cmp - volume.log
~~~
