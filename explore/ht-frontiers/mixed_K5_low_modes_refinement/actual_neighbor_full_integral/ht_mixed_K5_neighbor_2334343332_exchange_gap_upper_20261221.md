# Material sharper physical neighbor upper from the exact conformal-orbit gap

Actual neighbor 2334343332, fixed real original position label
J[2122222322], verified normalized J/4 positive modal phase.
The existing independently directed lower remains unchanged.
This is a theorem on the full physical positive-mode sum and
its absolute normalization, not a fitted relation between two
approximate periods.

The exact orbit averaging proof gives canonical shape densities
A,B,C corresponding respectively to r=(1,2,4),(1,4,2),(3,1,3),
with the same full positive angular kernel at each mode. Here A is
the canonical density, B its exact y/u exchange, and C its
anchor-exchange variant. Their separate conditional weights
include the true ordinary hyperbolic site area densities. By the
exact symmetries, A/B/C each integrate to the same canonical mode.
The actual neighbor density is A^(1/4) B^(1/4) C^(1/2).
Set G=sqrt(A B). The pointwise aligned arithmetic-geometric difference
is the sum of two manifestly positive squared contributions:

    (A+B)/4 + C/2 − sqrt(G C)
      = (sqrt A−sqrt B)^2/4 + (sqrt G−sqrt C)^2/2.

This identity holds before integrating any spatial variable or
mode; the two squares may be added across the same support because
they are separate exact summands of the same owner gap, not two
lower estimates of the same positive term. It is enough to certify
both terms in true mode zero; all higher-mode gap terms remain
uncounted nonnegative. The canonical full upper can then be
reduced by these new independently positive same-phase gap lowers.

## Two short directed whole mode-zero lower checks

Using physical signed Fermi s for each site, B/A=exp[2(s_y−s_u)]
and C/A=exp[2s_x−s_y−s_u]. Thus:

1. In the first square, y↔u leaves the square and physical kernel
   invariant. Evaluate only the region s_u≥s_y and double by
   that exact symmetry. Its resulting canonical-A weight is

       (1/2) [1−exp(s_y−s_u)]²  on s_u≥s_y; zero elsewhere.

   For the original signed rational t-chart, e^s=(1+t)/(1−t).
   When the t bin indices for y,u are a_y,a_u among B0 choices,
   the exact conservative ratio lower is
   a_u(B0−a_y−1)/[(B0−a_u)(a_y+1)].
   The checker uses positive integer comparisons to certify that
   ratio >1, then applies the resulting positive square by
   exact outward rationals on the y-u pair only. Bins touching
   the uncertain sign region have lower zero. It does not
   assume symmetry of the unpaired A weight.

2. In the second square, the canonical-A weight factors exactly as

       (1/2) · e^(−s_u) · e^(−s_y) (e^(s_y)−e^(s_x))².

   Absorb e^(−s_u) into the exact physical u profile:
   its original doubled anchor pair (1,4) becomes (2,3).
   This is an exact site factor, not a changed moving half edge.
   The remaining nonnegative x-y pair weight is bounded from below
   by the squared interval distance between the two actual e^s bin
   ranges, divided by the y upper e^s. A bin with y upper infinity
   is assigned zero for this lower only. Both end axes are
   handled without interval division across an unresolved sign.

The inherited positive angular/Jensen kernel lower applies to the same
actual x,y,u modezero on each cell; in a cell the nonnegative
square factor is bounded independently below, then multiplied
downward into the appropriate pair factor. This is a lower of
the exact integral even where no finite upper of the raw weight
was attempted. No mode from the neighbor's own lower replay is
added to either difference term.

Code generation:
 ht_mixed_K5_neighbor_2334343332_exchange_gap_generate_20261221.py
 SHA d5a8caa5b0a273265a906fb89b1fdcef19332ee914dab8a2b65a776269113aec.
Inputs use the pinned existing whole positive lower source
ht_mixed_K5_directed_spectral_lower_exact_beta_weighted_20261221.cjs
with exact ordered original roles, and no canonical analytic base.
Let B be ht_mixed_K5_neighbor_2334343332_exchange_gap, set
g=1 or 2, and run:

    python3 ht_mixed_K5_neighbor_2334343332_exchange_gap_generate_20261221.py SELECTED.cjs g
    node SELECTED.cjs 20 10 1

The generated cold scripts are B1_20261221.cjs and B2_20261221.cjs,
SHA 39a1916d5b38defe2e68de7cbd4843779a014ce882773c1a6550c21e06f41348 and
39466bf468670e2f9063d4adce79f3f0764a6ed4b0a948f2237d1dd8b4bd5144.
Guarded EXIT0 respectively 3.638s/98328 KiB and 4.021s/100224 KiB
sampled aggregate. Cold result JSONs B1/B2, including resource line,
have SHA d79ff0b4ca541273c9e909681ead8ca81f8b8738b4bc92e5eb1a977461176df0 and
ec83b751095dd4381076a7e1330ab7c1f5d921417f0f93c691de8a69d0582cb9.

## Exact same-owner upper reduction

Run python3 ht_mixed_K5_neighbor_2334343332_exchange_gap_readback_20261221.py
SHA 5503af5501331b8fd875876839975017ff7325c438b878c701c954f8254fe6d9
alongside the two cold generated CJS and JSON files. It reconstructs
the two stored nonnegative binary64 lower credits as exact dyadics,
applies the correct physical mode scale 256π^(3/2) via integer roots,
and removes their sum once from the *exact outward canonical sum
excluding the analytic base*. The binary64 converted raw lower
ledgers are used as directed exact rationals, not as two untracked
rounded period estimates.

Exact outward results:
  first physical square lower   .155688840950631155
  second physical square lower  .170419006128238694
  their same-phase sum lower     .326107847078869849
  neighboring modezero upper     .969287889055016898
  neighboring whole J/4 upper    .998699118227574342
  neighboring original I upper 7.414779013916989332.

The exact inequality is actual canonical integral minus actual
nonnegative gap, with certified canonical *upper* and gap *lower*.
This legitimate difference does not subtract any rounded lower
surrogate or duplicate a spatial/mode owner. The actual neighbor
lower remains J/4>.565838237718020, I>4.201030534350891.
Neither bound evaluates the full scalar or changes any canonical
interval. The separate adaptive truncation strategy remains valid.
