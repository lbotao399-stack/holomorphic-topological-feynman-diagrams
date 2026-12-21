# Actual fixed-period lower from B52 mode 0 plus positive B40 modes 1,2,3

Canonical real physical P+Q, Schwinger label 2244343341. No
deformed-tube inputs. The exact coefficient identification for
the physical positive spectral expansion is as in the prior
mode-0 gap diagnosis; the modes are additive and nonnegative.
Their lower bounds can be computed on different site partitions:
they bound distinct positive summands, not overlapping portions
of the same integral.

## Mode-0 cold replay

Pure-mode source ht_mixed_K5_mode_zero_B52_directed_replay_20261221.cjs,
SHA-256 26b2cb3bc47585bd23d134d8473fc65bbfaf90d2dbbce83948ae6ed10f8723ae.
It is the verified rectangular adaptive replay with only the
permitted B/J cap extended and NM required to be 1; no Jensen
or arithmetic change. Use the already verified rectangular helper
ht_mixed_K5_positive_vectorized_rectangular_dot_20261221.cpp,
SHA-256 966f7ae6eef0a3a2a7a86df128a72dfcb970b1b0e882d3bb5879a9aa6f68a8e3.
Compile helper g++ -O3 -std=c++17 -march=native -fno-fast-math,
set K5_DOT_HELPER to its absolute executable path, run Node
on the pure-mode source with args 52 12 1 0 2.

EXIT0 in 132738 ms. Exactly 389376 microcells/site; 2704 leaves
each. Single directly certified mode printed .0007185955056620093.
Use outward lower .0007185955056620092. The scalar result named
lower by the pure mode executable includes the base and mode0
only; do not treat that as a replay of higher modes.

## Exact combination with existing directly verified positives

Take the individually padded n=1,2,3 coefficients from the
separate B40 selective-x receipt (no total subtraction):
.000008827738088640726,
.0000007285477286824574,
.00000011991151822793144.
Add these to the above positive mode0 coefficient before applying
the exact common physical normalization \(256\pi\sqrt\pi\)
and analytic base \(4\sqrt\pi(1+\pi^2/6)\).

Run
  python ht_mixed_K5_combine_positive_mode_zero_lower_20261221.py .0007185955056620092
with SHA-256 09b2b1e17a7d29815a2e0f7c7a1e563df50f62f0f138057cdcb8a13793a7e917.
It performs only exact rational sums/products and integer square-root
lower around the previously rigorously bounded pi, then prints strict
lower 19.79023975125931. This improves the B40 selective-x
all-mode lower by .00215511447290; no higher mode was densified
for this gain. The nine-block positive upper remains 20.178830023233.

The modal diagnostic proof is independently supported by this
comparison (finer mode0 improves the global lower), but the
result does not say how much of the remaining actual interval
gap could be removed by simply increasing mesh sizes.

Independent sequential cold runs of the adaptive B40-X and pure B52 mode-zero checks reproduced every printed coefficient. The rational combination then reproduced the stated strict lower. The [nine-block physical upper](../nine_block_B40/) is unchanged.
