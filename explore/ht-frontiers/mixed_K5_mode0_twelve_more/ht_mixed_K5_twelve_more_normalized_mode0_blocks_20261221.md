# Twelve additional disjoint normalized mode-zero archive replacements

Canonical real fixed mixed K5 label 2244343341 inside the fixed P+Q
identity. This uses the verified positive shared-spare rectangle method
(with its independent spare endpoint tail), not extrapolation from the
small Lorentz-secant pilot. No complex deformed quantity enters.

## Coverage and replay

For each listed i,j, the true kept radial q-bands are
[(63/64)^(i+16),(63/64)^i] and [(63/64)^(j+16),(63/64)^j].
Their 16 archive subintervals are covered positively in groups of four
adjacent radial intervals (K=4). The archive signed y-x mask maps an
x-y start k to y-x start -k-31 modulo 1024, spanning all 32 integer
sector offsets, with one half-open convention up to null boundaries.
The rectangle implementation sums each relevant original angular
sector pair into its enclosing coarse absolute 128×128 azimuth box
only after applying that sector pair's own xy bound; there is no width
averaging or double counting. The spare Fermi cells use (64,64)
base bins plus endpoint refinement; designated endpoint strips are
upper-bounded separately using the same verified spare measure proof.
Only mode0 is replaced; correction (all modes >=1) is untouched on
these 12. An independent integer mask enumeration plus the complement
runtime guard check exact disjointness from the earlier all-mode nine
and pure-mode0 nine groups; fine macro count 12×16×16×32 = 98304.
No claim is made that these blocks estimate the reduction on other bands.

Source ht_mixed_K5_mode0_shared_spare_batch_upper_replay_20261221.cpp,
SHA c9ddd5b7d7902c662f86d91b592ac6293cd0e3bc81b8109ec526318dc1052449.
Compile g++ -O3 -std=c++17 -fno-fast-math and invoke:
  batch 4 128 64 64 48 64 -63 48 64 33 64 48 -63 64 48 33 32 64 -31 32 64 1 64 32 -31 64 32 1 32 48 -31 32 48 1 48 32 -31 48 32 1

Archived pure-mode0 charge control source
ht_mixed_K5_mode0_archived_compact_charge_or_complement_replay_20261221.cpp
SHA 843128be6c6189e37beccebb40e6a0eb7c0bc4250f66ba715cf131391029566d.
Compile as above and invoke:
  charges_reporter charges 48 64 32 48 64 960 64 48 32 64 48 960 32 64 0 32 64 992 64 32 0 64 32 992 32 48 0 32 48 992 48 32 0 48 32 992

| i,j | archived k | direct k | old rounded archive charge | new directed actual upper charge |
|:--|--:|--:|--:|--:|
|48,64|32|-63|.003237366175265191|.0030258728310225019|
|48,64|960|33|.0031705613166825857|.0030286516203568846|
|64,48|32|-63|.003270724629294858|.0030680192710825591|
|64,48|960|33|.0031608063997571475|.0031145762512625403|
|32,64|0|-31|.0024866094162249498|.0023393975431979575|
|32,64|992|1|.0024758294953076644|.0023389643069459802|
|64,32|0|-31|.0025163501530094065|.002430825392187151|
|64,32|992|1|.0024902417725500493|.0024461981131824722|
|32,48|0|-31|.0031471183209923676|.002990808975299904|
|32,48|992|1|.00312746151550588|.0029933729747108535|
|48,32|0|-31|.0031656450290723352|.0030490261806943347|
|48,32|992|1|.0031389793316897049|.0030586597435672165|

The direct sum is .033884373203510752 (outward .03388437320351078);
selected archive comparator sum .035387693554593265 from its own
direct positive accumulation. Original main CRT checks
(554486,1533033),(648399,1693804),(444059,1314019).
Cache 72 hits 120 misses cap4; 114688 rectangular shared dots vs 122880
separate. Positive block tails are included in the last column.
The difference is a diagnostic about upper charges, not a proof by
subtraction of an actual integral bound.

## Independent positive complement

Source ht_mixed_K5_quartic_compact_except_extra_mode0_20261221.cpp
SHA df2668ab9681ae609e1c6cfbeaffebd30649b5341f9b55a4e9efb7d1aff8ffd1,
same compiler as above. Invoked on exact archived (not reversed) triples:
  complement 48 64 32 48 64 960 64 48 32 64 48 960 32 64 0 32 64 992 64 32 0 64 32 992 32 48 0 32 48 992 48 32 0 48 32 992

This generalizes the previous hardcoded two masks by a supplemental
bool mask indexed (i/16,j/16,k/32). It rejects duplicate, off-grid, and
old-mask-overlap requests. For mode0, remove old9 + prior mode0 nine +
the new 12; for modes >=1 remove only old9. All retained archive terms
are summed directly and positively. The integrated archive correction
should exactly reproduce the previous positive correction receipt.
Ignore the legacy rim and aggregate endpoint from the binary; use
the separately verified full original retained-pair rim and additive
analytic base, unchanged. A full endpoint requires cold complement
completion and exact positive recombination, reported separately.
