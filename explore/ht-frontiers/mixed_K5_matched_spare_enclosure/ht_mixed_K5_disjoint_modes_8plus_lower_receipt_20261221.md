# Certified disjoint physical modes 8–11 improve the real fixed-period lower

Canonical fixed real mixed K5 2244343341, physical half edge y-u.
Actual positive Fourier-mode index support 8–11, disjoint from all
already accepted mode0 banks, direct 1–3 and positive modes 4–7.
No spatial tail addition, changed contraction power, altered
directed sum, or new claim about the upper endpoint.

Source ht_mixed_K5_disjoint_modes_8plus_lower_20261221.cjs
SHA d621a93488ea291ee478942d1c15bb50ac8f713b7dfcbd65e0b99a0efb806f48.
Its only differences from the verified 4–7 source
6f03e89deae3c8dc1f33bca5fd10fda144bf99c589fbc1838c38b6bcc4e25c29
are the two lower summation indices 4→8 (beta tables and actual modes),
the printed firstMode 8, and input caps NM=9..12. No pair algebra,
coefficients, box geometry, rounding, cutoff, or helper changes.
Normalization denominator \(32\cdot8^n(n+1)\) is exactly
representable in binary64 for every n in this cohort.
Use the same verified native positive triple-dot helper,
ht_mixed_K5_positive_vectorized_triple_dot_20261221.cpp,
g++ -O3 -march=native -std=c++17 -fno-fast-math,
K5_DOT_HELPER set to its absolute executable path.
Run Node on the above source with args 16 8 12.
Cold EXIT0 in 14.705s; site microcells 16,384 each.
It printed
[4.156947704960828e-11,1.3010745208054105e-11,
 4.265948158763826e-12,1.4598326632011682e-12].
Recomposition uses individually padded lower decimals
[4.156947704960827e-11,1.3010745208054104e-11,
 4.265948158763825e-12,1.4598326632011681e-12].

Exact standard-library script
ht_mixed_K5_modes_8plus_exact_recomposition_20261221.py
SHA 8040d99252dabfc3f8c9c9db6c7ce2ac37638b193729ff2cc929590589f6712d,
no arguments for this receipt. It sums these four once with
the already accepted original B52 scalar, the three disjoint sparse
and Stieltjes mode0 bank additions, and modes 1–7, as explicitly
listed in the [B52 Stieltjes-bank receipt](../mixed_K5_low_modes_refinement/ht_mixed_K5_mode0_B52_Stieltjes_bank_lower_20261221.md).
Uses \(256\pi\sqrt\pi\) common factor and adds
\(4\sqrt\pi(1+\pi^2/6)\) exactly once, rational lower pi and integer
square-root lower. Previous exact lower floor at 1e-14:
19.79026094807114. New directed floor:
\[
                     P+Q>19.79026103403686 .
\]
The new certified physical gain has floor \(8.596572\times10^{-8}\),
small but from a genuine disjoint positive spectral computation.
No inference by numerical accuracy scaling, and no direct
archive writes made on this lane.
