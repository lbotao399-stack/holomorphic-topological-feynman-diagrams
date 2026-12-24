# Every bare \((H,T)=(0,2)\) deficit-one scalar position coefficient is zero before the time integral

This concerns two fixed terminal positions in the real plane, \(m\ge1\) integrated vertices and \(2m\) edges of a connected bare graph, with all edge time differentials selected. There are no holomorphic sources in this type. It holds **at every strictly positive set of edge heat times**, after integrating only the internal positions, in the closed heat convention of the repository. It is not a statement about marked observables, lower time-form components, or local contraction terms.

Let \(w_e=(x_e,y_e)\) be the edge displacement. At fixed inverse width \(c_e>0\) the edge angular row (after selecting its time differential) is a position-independent factor times
\[
e^{-c_e|w_e|^2}(y_e\,dx_e-x_e\,dy_e).
\]
A single linear quarter turn on the fibre differential columns \((dx_v,dy_v)\) at every integrated vertex has determinant 1 and transforms the angular row into the radial row, up to a sign common to all rows. This transformation is on the differential columns only; it does not rotate the coefficients, the fixed terminals or the Gaussian. The period of the top wedge is consequently equal, up to an overall immaterial sign and position-independent factor, to the integral of
\[
\bigwedge_e e^{-c_e|w_e|^2}(x_e\,dx_e+y_e\,dy_e)
=\left(\prod_e(-2c_e)^{-1}\right)\bigwedge_e d(e^{-c_e|w_e|^2}).
\]
This is exact, with primitive obtained by replacing any first factor \(d(e^{-c_{e_0}|w_{e_0}|^2})\) by \(e^{-c_{e_0}|w_{e_0}|^2}\) and retaining the other differentials. The primitive's coefficient norm is a polynomial times the **full** graph Gaussian, because the first factor retains its exponential. Connectedness and fixed endpoints give a positive-definite internal grounded Laplacian at fixed widths; thus the primitive decays faster than every power of the internal coordinate norm. Stokes on exhausting balls in \(\mathbb R^{2m}\) proves the integral over positions is zero, with no collision boundary because the functions are smooth at finite times. This proves vanishing at Gaussian-first level before taking any heat-time limit.

Comparison only: after integrating the individual time propagators instead, the angular forms become the familiar planar \(d\arg\) kernels related to [Kontsevich's vanishing lemma, §6.6.1](https://repo-archives.ihes.fr/A_GARDER/20180409/Test/I_Prepublications/KONTSEVICH/1994-/M_97_72/M_97_72.pdf#page=30). The proof above makes **no** interchange with that singular position integral and does not rely on its compactification.
