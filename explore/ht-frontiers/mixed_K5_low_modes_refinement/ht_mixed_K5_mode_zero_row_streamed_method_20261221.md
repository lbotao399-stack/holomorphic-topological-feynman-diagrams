# Disk row-streamed pure mode-zero lower: bit-identical bounded pilot

Canonical actual fixed real 2244343341, ordinary xy/xu and half
yu. This note fixes arithmetic, memory and replay before a larger
run. It is not itself an improved physical endpoint.

Node source ht_mixed_K5_mode_zero_B68_rowstream_20261221.cjs,
SHA 10b918dd4760d2f44fe43483e7480a55aec3d46638d38f2f5e2ce0b59d04fa65.
Native helper ht_mixed_K5_positive_vectorized_rectangular_rows_B68_20261221.cpp,
SHA ec100dec26d2a1d647ac3b6bf5d5f88129817971fb36da3aaf2c3e601a4992ab.
Build g++ -O3 -std=c++17 -march=native -fno-fast-math.
The naming permits B68 in principle, not a claim it was run.

For each ordered edge (0,1),(0,2),(1,2), preserve the exact
lexicographic i,j boxes, per-entry directed physical pair
calculation and positive half-angle normalization. Three
preceding dense mode0 matrices were only used to produce
w, fx and gy: one now writes those exact binary64 entries
directly in one row at a time. For the (0,1) matrix arithmetic
is unchanged \(w=\mathrm{dn}(\mathrm{dn}(w_mw_n)g)\);
(0,2) uses \(fx=\mathrm{dn}(w_ng)\); (1,2) unchanged \(gy=g\).
The same positive clips apply. When either moment mass is
zero, the row slot is explicitly written as zero (retained
row buffers are reused, so this assignment is required).
No altered site source weights or finite rounding sequence.
All three file streams match exactly the former binary
helper request order fx,gy,w. Byte length checks exclude
partial/trailing rows, and temporary directories are unique.

Native helper transposes gy from one input row at a time
into its one dense y array, with identical indexing
\(y[kJ+j]=gy[jK+k]\). For each fixed i it reads only the
corresponding fx,w rows. The order of floating multiply/add
operations is the original same loop order i, k, j, with
same zero guards and same per-contraction length-dependent
discount \(D(1-(K+8)\epsilon)\), same final summation and
normal-dot bounds. Stream validation checks row values and
ends of all three files; changing timing of validation cannot
change accepted arithmetic. The transposed y is the only
dense in-memory matrix on the native side. No dynamic or
floating lower-bound rounding is delegated to disk IO.

Cold pilot args 16 8 1 0 2, Node
--max-old-space-size=128 --expose-gc, verified mode
.0006793890818252536 and total .0006793890818252529,
bit-identical to both accepted B52-method and B56-streamed
pilots. Corrected PPid-based RSS monitor showed EXIT0,
3.718s, sampled combined peak 120,264 KiB max_procs=2.
This measured peak is for the small pilot only.

A proposed B64/J12 run has L=4096, one native dense y of
134,217,728 bytes, four small native rows <132 KiB,
and three output files totaling 402,653,184 bytes.
Node now retains no dense pair matrices. Stack/object and
filesystem page caches are separate; use a disk-backed
TMPDIR such as a disk-backed temporary directory rather than the scratch
/tmp tmpfs, and still use the separately verified aggregate
RSS monitor. Since B56/J12 took 168.36s in its old
streamed-array version, \(L^3\) extrapolation suggests
order several minutes for B64, but actual runtime may
differ and no value is anticipated by this extrapolation.
Coordinates, helper dimensions and normal dot bounds
would all stay below their unchanged analytic limits;
only explicit resource caps were raised.

No physical endpoint can be updated from this pilot.
A future larger mode0 value, if improving, replaces the
entire B56 or B52 mode0 and all B52 bank supplements;
higher indexed 1–11 modes remain independently additive.
