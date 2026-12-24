# Independent accelerated directed lower for fixed canonical mixed K5

Fixed real physical P+Q, Schwinger label 2244343341. The same
positive spectral modes, exact one-site microquadrature,
physical normalization and directed directional variance/Jensen
lower as in the archived v2 checker are used. This variant
only changes the positive matrix contraction implementation
and permits a larger outer partition. No complex tube enters.

For each mode let \(X_{ik}\) be the already rounded nonnegative
u-mass-weighted first supplier, \(Y_{jk}\) the second supplier,
and \(W_{ij}\) the directed nonnegative x-y weight. The verified
contraction is
\[
 \sum_{i,j}W_{ij}\sum_k X_{ik}Y_{jk}.
\]
The old JS computed each dot in scalar order. The new helper
transposes Y once, then for each i accumulates the entire j row
with outer k and contiguous inner j (ordinary compiler SIMD).
No nonpositive terms, Strassen subtractions, or unchecked BLAS
are used. JS sends exactly the IEEE binary64 arrays to the
local helper, and reads a 17-digit round-trip decimal for its
final binary64 lower. The 14/5/2 scalar regression gives bitwise
identical two modes and final lower, independently replayed.

### Directed error of the vectorized contraction

Inputs are checked finite nonnegative; X,Y nonzero entries
are in [1e-90,1e20] and the row length L is at most 2600.
A nonzero product is therefore normal finite, and all these
positive dot summands and partial sums are far below overflow.
The computed dot value differs multiplicatively from its exact
input-array dot by at most \(\gamma_{2L}\) (each term passes
through no more than one multiplication and L additions; FMA
only reduces error). The code rounds down the multiplier
\(1-(L+8)2^{-50}\); with \(u=2^{-53}\), the subtraction margin
exceeds \(\gamma_{2L}=2Lu/(1-2Lu)\) throughout the allowed range.
Multiply computed dot by this multiplier with an additional
downward padding. Multiplication by W and each final positive
sum are individually padded downward. The W array itself is
formed by the same outward product of the mass and pair factors
as before. For zero or underflowing final products clamp or
round down as in the certified helper; these terms never earn
extra lower credit. Compile with -fno-fast-math, so neither
reassociation violating the bound nor unchecked algebraic
transformations are requested. SIMD is a speed optimization
only (plain architecture compilation gives the same certified
arithmetic model).

### Source and verified receipt

* ht_mixed_K5_positive_vectorized_triple_dot_20261221.cpp,
  SHA-256 48cfeeabbbcc00828812a801e0313509155eb0d8612ba3196b9c7fd8e1941bb9.
  Compile with g++ -O3 -std=c++17 -march=native -fno-fast-math.
* ht_mixed_K5_spectral_directional_variance_vectorized_replay_20261221.cjs,
  SHA-256 8b8296b70611c61ad68ccf580427308d29276c995bbcd70abc3c3af8bd047321.
  Set K5_DOT_HELPER to the absolute executable path, invoke node
  on the script with args 40 12 4. The local temporary binary
  arrays are removed after each mode.
* EXIT0, 238 seconds wall concurrent with other cold replays,
  230400 directed microcells per site. Four directed mode endpoints:
  .0007158998053790768, .000008761699794261877,
  7.164220098252067e-7, 1.1658418721748348e-7;
  rounded directed total .0007254945113703787.
* Printed lower 19.786280886903306, preserve conservative strict
  lower 19.78628088690330. This advances the independently
  reverified 32/12/4 lower 19.78095335052637.
No extrapolation and no negative spectral-mode term earns lower credit.
