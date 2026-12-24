# Sequential cold replay: four fixed mixed-K5 upper replacements

Source/proof manifest:
- ht_mixed_K5_four_blocks_public_package_20261221.md: 13f4f1533591503ef112a783617af752125c4a303412d5142fa1bfa43494c2e3
- ht_mixed_K5_four_blocks_public_recompose_20261221.py: cc855ad20ae56bbe0f269c2d63166a06e2d8c6940151657aa7c40b6cbd1de667
- ht_mixed_K5_streamed_process_memory_v2_20261221.py: 03f0a05c5a657b8eb2a97aacc7e8baa8b7cf93f668eb664ae11509ace478366f
- Separately pinned accepted sources and two direct production sources are listed in the proof manifest above.
- Reproduce from this folder: `python ht_mixed_K5_four_blocks_public_recompose_20261221.py --replay`. An optional aggregate memory wrapper is listed above; put its temporary directory on a disk with sufficient space.

Stdout receipts (direct commands compiled independently with GNU C++; one block running at a time):
```
old9 64 64 -31 printed=0.0044636965336236735 cap=.004463696533623677 tail=8.7255257352166732e-06 elapsed=166.861
pure9 48 48 33 printed=0.0033401644005890568 cap=.003340164400589060 tail=4.943991959341642e-06 elapsed=70.117
pure9 80 64 -31 printed=0.0033040413820702706 cap=.003304041382070273 tail=5.5968775316831758e-06 elapsed=32.545
pure9 80 64 1 printed=0.0033105480131817434 cap=.003310548013181746 tail=5.5651233501771032e-06 elapsed=46.793
old9 36842695096826677/1000000000000000000 pure9 14653878335954389/500000000000000000 exact new positive sum 20123999917094250247/1000000000000000000 exact decrease 23425186394789/200000000000000000
elapsed_s=332.736 peak_tree_rss_KiB=496824 max_procs=4 exit=0
```
Memory is maximum sampled aggregate tree RSS rather than an unsampled instantaneous peak; process count includes the wrapper and compiler children. Elapsed times are observed under nice +10, overlapping part of the independent B64 replay and not runtime guarantees. Replay uses a TemporaryDirectory, removed on exit. Base, rim, all-seven fixed terms, terminal split, and every mask remain unchanged. The four direct values replace only their matched positive support. Exact physical upper composition is 20.123999917094250247; strict rounded statement P+Q < 20.123999917094251. Combine with separately published B64 P+Q > 19.79223735751650 (9b6f17b). This receipt does not rerun or modify the large inherited archive.

A second complete cold replay independently reproduced all four same-support numerical values and their analytic exterior tails exactly, followed by the rational support and positive-sum audit. Measured elapsed time 326.423 seconds, sampled peak aggregate RSS 496,824 KiB, exit 0. The unchanged inherited archive was not rerun.
