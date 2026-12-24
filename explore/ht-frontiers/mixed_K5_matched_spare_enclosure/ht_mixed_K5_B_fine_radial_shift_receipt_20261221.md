# Cold fine B radial-shift replay improves both complete endpoints

Corrected fixed mixed 2244343341 pure mode-zero spare coefficient
\(8\pi\sqrt\pi B\); no K5 archive fixed-period update.

Use exact positive all-distance split \(f=g+k\), shift \(s=1/64\)
of the third forward difference, with g and k completely monotone.
Proof and independent finite matched benchmark:
[ht_mixed_K5_B_Fermi_tail_and_radial_complement_20261221.md](ht_mixed_K5_B_Fermi_tail_and_radial_complement_20261221.md)
SHA c7c83a4152b369c64950b87e5c16c4022ae18ea634b620cfd501da989c61653d.
Compact g and its Fermi exterior use one physical measure with
standard exact q sign masks. The all-space k is separately enclosed
and added, exactly by partition in the kernel integrand, not by
subtracting a rounded upper or overlapping the same numerical charge.
The h=0 displacement is well defined and no cut around its geometry
is omitted.

Source ht_mixed_K5_B_radial_smooth_pair_pilot_20261221.cpp SHA
917e63bc51e49470f58ca3a563bf3efcff2d2a69dc80d339d6f6494b9d0a9997.
Build g++ -O3 -std=c++17 -fno-fast-math, run args 64 8 4 12 6.
No caller options after these five. Cold EXIT0, real 7m25.456s,
user 6m45.929s, sys .186s. Directed output:

  X=144 P=148 micros=64 positive-q mass
  [0.12493856477490316,0.12493936749119484]
  compact g [0.013453749647074456,0.01355945525475355]
  global g [0.013453749647074431,0.013560340421447391]
  omitted 8.8516669381693067e-07

For robust human recomposition use additional lower/upper decimal
padding \(g\in[.01345374964707442,.01356034042144740]\).
Use exact residual from the separate Python standard-library replay
ht_mixed_K5_B_radial_shift_two_sided_energy_20261221.py
SHA 6773ca66c0179bae73d3f0f883b7564187d47ce6ae9e52ead937562ca8f9a253,
args 6 2048, EXIT0:
\(k\in[.000014917505446735,.000015396637779162]\).
Its independent exact Liouville-energy proof is
[ht_mixed_K5_B_radial_energy_second_moment_20261221.md](ht_mixed_K5_B_radial_energy_second_moment_20261221.md)
SHA e4ddb6fda9065e23f908e81e5ecdc45de45747f49b991bd7fe82527c4e2956d1.

Exact addition of the outward decimals gives
\[
             B\in[.013468667152521155,.013575737059226562].
\]
Each endpoint improves the prior full interval
[.013467778404685252,.013580906495024018]; width drops from
.000113128090338766 to .000107069906705407 (~5.36%).
No human reclassification of modal edge powers, additive analytic
base, matched whole-period archive complement or fixed-period
numeric certificate is implied.

The same frozen fine C++ inputs were independently rerun with contraction disabled (`-ffp-contract=off`) and reproduced both directed endpoints of g. The two independent standard-library residual bounds reproduce the stated interval with the positive partition support unchanged.
