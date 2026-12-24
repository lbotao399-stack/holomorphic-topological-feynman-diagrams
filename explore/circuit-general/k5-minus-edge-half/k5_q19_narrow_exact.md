# Exact small q19 quotient subsystem

This is a reproducible sparse arithmetic export and a scoped negative closure result; it is not a rank claim for the full q19 positive-deficit system.

## Exact row selection

Use lower q17/2 ordinary/marked shifts and their same-source differences \(U-M_e\) and \(M_e-M_f\), projecting away nonpositive q19 upper labels. Select all these occurrences from a lower source with two zero deficits; for other lower sources test only those with indexed support (or indexed symmetric difference) at most nine. Cotree multiplicities are always kept exact and summed after canonicalization. Normalize primitive rows by positive leading sign. Keep only nonempty rows of canonical width at most five. The scan visits 20,908 sources and 363,216 candidate combinations. There are 643 distinct retained rows: 8 of width two, 24 of width three, 326 of width four, and 285 of width five.

On the set of labels touched by these rows, consider each such label as a same-pole strict position-IBP base. Require every shifted index to be strictly convergent, then delete known nonpositive terms and merge canonical duplicates exactly. Keep a position row only if all its nonzero resulting positive coefficients lie in the original short-shift support. Of 20,316 strict candidate occurrences, 2,537 satisfy this support rule, giving 1,396 distinct primitive position rows. The combined matrix has 2,035 distinct rows and 1,512 positive columns. The CLI option --export prints every exact projected row with originating lower label and mark pair (index −1 means ordinary or unused, as in the generator), or with the position base and the two vertex labels. If a row has two provenance types, one exact position identity is exported.

## Rank and exact kernels

The support graph splits into eight components. Seven have at most 47 columns; independent fraction-free rational RREF gives total rank 96, and none has a singleton reduced row. The largest component has 1,337 columns and 1,882 rows; ordered row-label SHA256 890ba5907266dbcf54eed24e16ad2b1fc36293837216ec7c6ac7a810ca36ff63.

The largest component has rank at least 1,049 by exact integer minor residues 813 mod 1009, 1012 mod 1013, 7728 mod 10007, 59 mod 10009, and 3179 mod 10037. The same free coordinates are selected in all five fields. This does not by itself prove its rational rank upper bound. For that, the tool reconstructs each modular kernel column separately by CRT and rational reconstruction. Every tentative column is cleared to an integer vector and checked to annihilate every original sparse integer row, with exactly one nonzero component on the selected free coordinates. The 288 successful vectors are therefore genuinely independent over the rationals, regardless of any modular reconstruction assumptions. The exact rank is consequently 1,049 and the verified kernel support covers all 1,337 columns. Ordered kernel-column SHA256 d62bc25ea7ae3aa2d35337dcab12db861780b14b32898de2978cc17ccf310a0f.

Thus this restricted q19 subsystem has exact rational rank 1,145 and nullity 367. It supplies 1,145 independent period relations modulo the known two-channel space. It does not prove any particular positive orbit individually in that span, and its kernel is not asserted to annihilate any q19 row outside this subsystem.
