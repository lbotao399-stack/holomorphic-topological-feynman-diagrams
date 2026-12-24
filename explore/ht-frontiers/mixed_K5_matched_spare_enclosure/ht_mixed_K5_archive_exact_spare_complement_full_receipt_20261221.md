# Cold matched compact complement: actual fixed P+Q upper 20.124502776481

Canonical real fixed mixed K5, Schwinger label 2244343341. This is a
complete actual fixed P+Q positive upper certificate. Neither the
complex-deformed tube nor an asymptotic terminal coefficient is used.
It improves the previous upper 20.175887182203 by .051384405722.
The lower bound remains 19.79023975125931 unless independently updated.

Disjoint domain/mode cover and precise cold command are in
ht_mixed_K5_archive_exact_spare_complement_cover_20261221.md
SHA cb9c2811c6c3c745354081dae189d2cd9ef7481654116a66a7f430d2bcede78b.
New source ht_mixed_K5_archive_exact_spare_complement_20261221.cpp
SHA 2706f379772b852a3c0d72fef62903bb513c6667aa5970441b15521c785d4439.
Compile g++ -O3 -std=c++17 -fno-fast-math, run:
  ./archive_replay 48 64 32 48 64 960 64 48 32 64 48 960 32 64 0 32 64 992 64 32 0 64 32 992 32 48 0 32 48 992 48 32 0 48 32 992

Cold EXIT0 in 157.413 seconds. Partial receipt:
  physical-spare restricted archive: 15120 sign rectangles;
     residual theta psi gaps 0.000255663,0.000191748
  conditionalTerm=0 rowSums=551671,1528322
  conditionalTerm=1 rowSums=634435,1675733
  conditionalTerm=2 rowSums=431467,1294717
  conditionalTerm=0 rowSums=278811,746363
  conditionalTerm=1 rowSums=156831,466586
  conditionalTerm=2 rowSums=244792,676953
  compact main=1.23926978416215 correction=0.0295787897115941
Each old nonnegativity/no-wrap check passes at the new inputs.
The shown both-mode compact aggregate, brief built-in rim and
built-in full upper are not used.

Exact positive ceiling sum:
  1.23926978416218       untouched compact mode0, restricted spare
   .029578789711596      untouched compact modes >=1, restricted spare
   .036867173661350      unchanged nine all-mode direct blocks
   .02940040403935940    unchanged nine mode0-only direct blocks
   .03388437320351078    unchanged twelve mode0-only direct blocks
   .00302209298225       unchanged actual retained-pair exterior rim
   .000385870014534      new physical spare terminal (full angular J)
 18.75209428870560       analytic additive base
 ----------------------
 20.12450277648038018

The old retained-mode masks and every direct replacement and exterior
retained rim are untouched. Only the old Fermi supplier terminal
seeds were removed, because the archive now sums the corresponding
strictly matched positive restricted-spare complement. The one
omitted complete angular spare budget bounds both modal exclusions
collectively. That inexpensive finite budget is independent:
ht_mixed_K5_finite_spare_integer_replay_receipt_20261221.md,
SHA ed252b02e1864b85511328beaae963fd8b3fd77c149aa137e322e20ae0508a45.
Earlier full receipt identifies the inherited other charges and lower:
../mixed_K5_mode0_twelve_more/ht_mixed_K5_twelve_more_normalized_mode0_full_receipt_20261221.md,
SHA 9301880403868a644f17bfcf6fbfde42fe5c9ca9ea81e6b63b0a7d67a944bca2.
