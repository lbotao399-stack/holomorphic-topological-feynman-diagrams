# Graded short replay strengthens both physical subleading sign margins

Use the same proof and exact positive compact integrand as
ht_mixed_K5_mode0_spare_h3_log_negative_sign_20261221.md.
The only change is that positive compact t and omega grid
endpoints use \(t_i=Z u_i(2-u_i)\),
\(\omega_i=W_*u_i(2-u_i)\), \(u_i=i/N\).
The grid remains disjoint, dyadic, exact in binary64
at the tested parameters, and covers the same interval
endpoints as its new chosen cutoffs.
Bin z-coordinate weight is its exact actual t-width, and
the omega density upper is again its left endpoint times
the actual omega-width. All outward geometric kernel,
sign reflection, fixed signed constants and positive
exterior charges are the same as in the ungraded proof.
This is a new compact replay, not an estimated benefit
from extrapolating the previous mesh.

Source ht_mixed_K5_mode0_spare_L_compact_sign_graded_20261221.cpp
SHA c7bf6939a3ca86afbad48dc1bf3f01cab8e6ef847f90af6cd80d4d4639466.
Compile g++ -O3 -std=c++17 -fno-fast-math, args 64 12 10
and 128 12 10, both EXIT0. Finer grid has
\(Z=1-2^{-12}\), \(W_*=1-2^{-10}\), compact positive upper
6.8060467554010611, z exterior upper .011718750000000042,
omega exterior upper .00043950023707584632, and after
exact constants \(b\le2\) piece less than
−.4415283276951637. The less fine output is
−.12139803753993883 and is an independent sufficient upper.

Use the convenient strictly outward \(-.441528\) in the
fine finite compact comparison and the same analytical
b≥2 upper \(89/120\). Then \(\mathcal L<14069/46875\).
With all earlier constants the same,
\[
 \sqrt\pi\,\mathcal C_0<-\frac{22874633}{648000000},\qquad
 \sqrt\pi\,(\mathcal C_0+\mathcal D)<
                         -\frac{20401462117}{810000000000}.
\]
This is substantially stronger than the ungraded sign
certificate; it does not change either asymptotic definition,
any whole-period endpoint, or any finite cutoff estimate.
