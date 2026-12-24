# Cold eight-strata fused K5 restricted mode0 and exact read-back

Canonical fixed real mixed K5 2244343341, same owned restricted
N352 compact mode0 as the verified four-strata result.
Physical ordinary xy/xu and half yu. This certificate changes
one positive upper addend and leaves the lower unchanged.

Production source chain + proof is pinned in
ht_mixed_K5_archive_spare_NTT_uniform_refine8_20261221.md,
SHA 31f515da70e316b30f1e06c1080bd52c4f7587c7cf4fac35e92398c8224a3615.
Final generated C++ ht_mixed_K5_archive_spare_NTT_uniform_refine8_20261221.cpp,
SHA f92a20b992bdb649beb33625716bd594c317418c09d4bd2cb3fcedcdbb04dfad.
Rebuild in chain order as in the proof, or use exact pinned
final source; compile g++ -O3 -std=c++17 -fno-fast-math.
Use Python monitor ht_mixed_K5_streamed_process_memory_v2_20261221.py
SHA 03f0a05c5a657b8eb2a97aacc7e8baa8b7cf93f668eb664ae11509ace478366f.
Actual run:
    python3 ht_mixed_K5_streamed_process_memory_v2_20261221.py 820000 \
      timeout -k 3 900 nice -n 12 stdbuf -oL ./fixture \
      48 64 32 48 64 960 64 48 32 64 48 960 \
      32 64 0 32 64 992 64 32 0 64 32 992 \
      32 48 0 32 48 992 48 32 0 48 32 992

EXIT0. Raw byte log ht_mixed_K5_archive_spare_NTT_uniform_refine8_20261221.cold.log
SHA 356177107e21b6b6d171edcd7a8cf05cf7e2f6594301259fc099966d82ec2e0a.
Exact physical restricted spare 15,120 rectangles.
The stratum row-sum maxima in order:
   (317591,1146848), (372475,1260837), (400637,1323398),
   (398864,1334567), (263771,1022324), (205998,879895),
   (134007,684525), (45406,377018).
All no-wrap and masked CRT checks pass. Fused positive raw
term 5264115261700881; directed main upper before outward
decimal 1.2253160433174337. Elapsed 84.750s at nice +12,
sampled aggregate tree RSS peak 93,696 KiB (2 processes).
Backed disk available 18,773,968 KiB before, 18,773,960 after.
No second heavy numeric job launched by this lane.

Independent stdlib readback:
ht_mixed_K5_archive_spare_NTT_uniform_refine8_readback_20261221.py
SHA aac3aae69fee14cd98bc19d8d9e765844eb5225ca3f447b65f7e2d13052e63af.
With pinned source chain and log present in one directory, run
    TMPDIR=. python3 ht_mixed_K5_archive_spare_NTT_uniform_refine8_readback_20261221.py
For a new measured cold log use --log PATH --independent-log.
This regenerates and compares **all three** generated sources,
checks eight row maxima and summed CRT no-wrap, reads exact
fused binary64 integer, independently recomputes the geometry
prefactor and lip with Fractions+isqrt, and exact-recomposes.
Independent raw-sum geometry upper 1.225316043308136741125880
is below the conservative chosen main ceiling 1.22531604331744.
The read-back supplements, does not pretend to rerun, the
paired archive arithmetic. The small independent integer-NTT
fusion fixture is also documented separately.

With the conservative ceiling, improvement against the accepted
four-strata 1.23339212139861 is exactly .00807607808117.
Total reduction against original N352 main 1.23926978416218
is .01395374084474. Reuse the archived positive incoming
compositions without changing any other summand:
- With already accepted four direct refinements: exact sum
  20.110046176249510247, strict P+Q<20.110046176249510248.
- With earlier original direct caps and current verified terminal:
  exact sum 20.110163302181484192, strict P+Q<20.110163302181484193.
The two variants cannot be interchanged without their direct
scope proofs. No lower change; no cap-enclosure, nonphysical
deformation or scalar series pilot used in either total.
