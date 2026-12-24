# Portable cold replay

On Linux, install Python 3.10 or later, NumPy, and SymPy. The script uses
Bash, GNU coreutils (sha256sum, timeout, nice, cmp), util-linux prlimit,
and gzip. Set up those dependencies before running. Use a fresh writable
checkout with at least 10 MiB free. Run `bash replay.sh` in this directory.
It verifies this manifest, decompresses the two phase artifacts without
changing their bytes, and uses a new, no-clobber replay directory. There
is no reliance on any author's private workspace or absolute path.

Execution is sequential and stops at its first failure:

1. Finite omission budget, using the shipped immutable rational U JSON.
2. Early scaled source, then late scaled source, each using the shipped
   immutable rational raw JSON and the analytic tilted moment bound.
3. Finite phase 12, then phase 18: each reads its respective decompressed
   immutable integer array and depends on step 1. The source signs require
   normalized retained lower >1; omission is an independently checked
   strict bound smaller than 1. Neither script rebuilds the arrays.
4. Early scaled density (three leaves). The late aggregate intentionally
   stops at a specified right-height guard after proving its first leaf;
   the driver accepts only its exact frozen log and that assertion, then
   replays the two successful replacement leaves split at delta=1/32.
5. Finite first, low3, middle4, high4 densities: standalone, 1+3+4+4 leaves.
6. Exact coverage audits over the new logs: scaled, finite density, finite
   source. The driver checks each log is byte-identical to the receipt; it
   gives no successful replay assertion if any byte differs.

Each command is capped at 768 MiB, with one second of kill grace;
source/omission timeout 8 s, first density 18 s, all other density 25 s.
Exact worker dependencies: Python standard library throughout; scaled
sources and all densities additionally import NumPy and SymPy. Exact
outputs are in `receipts/`; no previous source/height signs are imported
inside the new time band. For theorem dependencies outside the replay
(the previous closed strip, origin, tail and attainment), see README.

The omission receipt is bound to beta=59/100 and domain Q<=1071/1846, with distinct strict bounds 77 and 17 in units of 10^-6. Phase sign workers center k at 2/7 with displacement at most 5/497.
