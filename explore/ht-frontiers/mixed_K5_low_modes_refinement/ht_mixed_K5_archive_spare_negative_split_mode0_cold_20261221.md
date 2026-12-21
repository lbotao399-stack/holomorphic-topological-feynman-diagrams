# Cold four-strata restricted mode0 K5 main upper receipt

Canonical fixed real mixed K5 2244343341, mode0 main only.
Parent archive, generated source, physical support and signed fallback/
FER rules pinned by ht_mixed_K5_archive_spare_negative_split_mode0_20261221.md,
SHA 0bbf20e528a0493359cf7bc77fc07e1a4a9a4c5a99caee293103ae171a03b4b0.
Parent archive ht_mixed_K5_archive_exact_spare_complement_20261221.cpp,
SHA 2706f379772b852a3c0d72fef62903bb513c6667aa5970441b15521c785d4439.
Generator ht_mixed_K5_archive_spare_negative_split_mode0_generate_20261221.py,
SHA 2ac2254a0b83a1b117a427ef566102ea4b4c09b454fcba43be9b7a01c66b23a6.
Generated ht_mixed_K5_archive_spare_negative_split_mode0_20261221.cpp,
SHA 42cf8189466d8903a925eef65f6021d8629df8a588e9b4c6d5cf92a283568f7d.
Recompose ht_mixed_K5_archive_spare_negative_split_mode0_recompose_20261221.py,
SHA 9b4d171ad3345d58fd28a88d865127d253dc19d133d9e7355fc86a49244af5c4.

Place generator beside pinned parent; invoke Python with generated
C++ destination argument. Compile generated C++ g++ -O3 -std=c++17
-fno-fast-math; no native CPU requirement. Replay monitor
ht_mixed_K5_streamed_process_memory_v2_20261221.py
SHA 03f0a05c5a657b8eb2a97aacc7e8baa8b7cf93f668eb664ae11509ace478366f,
limit 820000 KiB, child timeout 900 s, nice +10:
    python3 ht_mixed_K5_streamed_process_memory_v2_20261221.py 820000 \
      timeout -k 3 900 nice -n 10 stdbuf -oL ./fixture \
      48 64 32 48 64 960 64 48 32 64 48 960 \
      32 64 0 32 64 992 64 32 0 64 32 992 \
      32 48 0 32 48 992 48 32 0 48 32 992

Verified cold output:
    physical-spare restricted archive: 15120 sign rectangles; residual theta psi gaps 0.000255663,0.000191748
    conditionalTerm=0 rowSums=551671,1528322 rawPartial=1778992023492724.2
    conditionalTerm=1 rowSums=634435,1675733 rawPartial=2183793243329529.5
    conditionalTerm=2 rowSums=375843,1209535 rawPartial=1059501260576947.4
    conditionalTerm=3 rowSums=147619,720852 rawPartial=276524604084493.81
    mode0 main only 1.2333921213986019
    elapsed_s=102.438 peak_tree_rss_KiB=29872 max_procs=2 exit=0

First two row maxima equal original positive-longitudinal
row maxima exactly. Frozen-support row multiplication/CRT checks
and geometry guard exit normally. Disk-backed filesystem free
18,788,024 KiB before and 18,787,988 KiB after. Tiny append-only
log aside, no backing arrays/files were written by the archive
runner. Full log ht_mixed_K5_archive_spare_negative_split_mode0_20261221.cold.log
SHA 481c98163151458674854e44a9da2e08b5b9bab72f61bd5f38d1fe1e30227a87.
RSS is sampled process-tree aggregate, not continuous peak.

Use outward decimal 1.23339212139861 as the main ceiling.
Exact reduction relative to old 1.23926978416218 is .00587766276357.
Recompose by passing that single outward decimal to the Python
recomposer. The two prior baselines and resulting endpoints
are separately maintained.

With the four already verified changed direct caps, exact sum is
  1.23339212139861
  + .02859991405618950 + .03388437320351078
  + .00302209298225 + .000117568017020512 + .000861444198764
  + 18.75209428870560 + .036842695096826677 + .029307756671908778
  = 20.118122254330680247.
Strict outward P+Q < 20.118122254330680248 (or quote
20.118122254330681). All four direct cap proofs are independent
of this archive proof and must remain pinned to use this sum.

With only earlier direct caps and verified terminal phase cap,
exact sum is instead 20.118239380262654192, strict upper
20.118239380262654193. Do not mix those direct cap baselines.
No lower endpoint changes. No cap experiment contribution enters.
