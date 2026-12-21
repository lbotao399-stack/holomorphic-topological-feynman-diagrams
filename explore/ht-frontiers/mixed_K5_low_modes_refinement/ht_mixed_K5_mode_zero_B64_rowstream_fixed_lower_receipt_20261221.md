# Cold row-streamed B64 improves the actual fixed-period lower

Corrected canonical fixed mixed K5 scalar 2244343341,
ordinary xy/xu and half yu. Whole positive mode zero only;
no upper endpoint, complex deformation, or spatial tail addition.

Exact row-streamed method proof and resource model:
ht_mixed_K5_mode_zero_row_streamed_method_20261221.md,
SHA 68478bad91580a033013e93f2a54766961493c73ebeef52bbe8a71a0830597d2.
Node source ht_mixed_K5_mode_zero_B68_rowstream_20261221.cjs
SHA 10b918dd4760d2f44fe43483e7480a55aec3d46638d38f2f5e2ce0b59d04fa65.
Native helper ht_mixed_K5_positive_vectorized_rectangular_rows_B68_20261221.cpp
SHA ec100dec26d2a1d647ac3b6bf5d5f88129817971fb36da3aaf2c3e601a4992ab.
Build helper g++ -O3 -std=c++17 -march=native -fno-fast-math.
Use its absolute path in K5_DOT_HELPER. Set TMPDIR to a
writable backed disk directory, not the computer's small tmpfs.
Run:
  python3 ht_mixed_K5_streamed_process_memory_v2_20261221.py 900000 \
    node --max-old-space-size=128 --expose-gc \
         ht_mixed_K5_mode_zero_B68_rowstream_20261221.cjs 64 12 1 0 2
Monitor SHA
03f0a05c5a657b8eb2a97aacc7e8baa8b7cf93f668eb664ae11509ace478366f.
The guarded run uses the exact deterministic interval primitives,
site-role selection and native contraction proved in the method
note, not allocation-dependent arithmetic.

Cold EXIT0, 422.392s observed elapsed (executable 422.068s),
589,824 site microcells each and 4096 final leaves per site.
Sampled aggregate process-tree peak 381,688 KiB, observed
maximum 2 processes. This is actual sampled RSS, not a claim
of continuous high water or filesystem cache size.
Node pre-helper self RSS 254,283,776 bytes, arrayBuffers
146,867 bytes. Backed filesystem /dev/vdb free 18,789,148 KiB
before and 18,789,112 KiB after. Three exact row files at the
largest point total 402,653,184 bytes by shape; the final
temporary-directory search found no surviving k5row-* directories.

Directed pure mode0 printed .0007199839263976473, use
.0007199839263976472 as outward lower. Field lower
19.778425592290166 in raw executable is its own base+mode0
only, not the full endpoint. Independent B16 pilot also had
byte-identical fx,gy,w SHA values between the archived and
row-streamed sources (see the signed experimental logs);
physical pair roles and normalization are not changed.

## Exact full lower

Run python3 ht_mixed_K5_modes_8plus_exact_recomposition_20261221.py
with arg .0007199839263976472, SHA
8040d99252dabfc3f8c9c9db6c7ce2ac37638b193729ff2cc929590589f6712d.
This replaces the complete previously accepted mode0; never
add B52, any B52-only bank, or the whole B56 mode0 as another
positive term. Existing modes 1–11 are the verified
different physical indices and remain independently additive.
The one analytic base is included once. The printed line
"new scaled 1e14" is 1979223735751650, giving
\[
                             P+Q>19.79223735751650 .
\]
Previous complete lower 19.79105201787774 from B56 and the
same modes 1–11 is improved by .00118533963876 at the
reported directed-endpoint precision. No upper bound
addend or fixed-period archive was modified by this lane.

Independent full cold repeat with the same input and positive helper: exit 0, 459.495 seconds, sampled aggregate peak 389,800 KiB across two processes. Mode-zero coefficient printed 0.0007199839263976473 in both executions. Exact scaled lower floor 1979223735751650. No temporary row directory remained after completion.
