# Complete exact q19 minimum-deficit -1 and -2 coefficient tiers

At q=19/2 all 103,613 min -1 and all 77,417 min -2 canonical K5 periods are now evaluated as actual pairs of rational coefficients of pi^5 and pi^7. Exact ascending canonical, reduced-fraction TSV SHA256s:
- Min -1: ab03b9875c72543e5cf3ba7ef1a6682b9c74663530e4ea14ab52f9440139a616.
- Min -2: 8d152ae454ade8c306ad9e5b5a9dc583265ac25bd04ae801105737227e294a35.

Packed replay k5_q19_shallow12_compact_actual.py consumed the independent positive/min0 raw tables and exact 43,986 analytic seed bundle under pinned hashes. It reconstructed actual coefficients through original strict position rows, tested exact compatibility of both coefficient columns against every retained unprojected original row (36,310 and 19,686), and checked positivity of every canonical result using an exact Machin interval. The additional affine waves recovered 14,607 and 8,404 pairs respectively, one wave per tier; the rest were analytically seeded or direct strict downward rows. Exit 0; peak measured 571,616 KiB. The subagent replay emits digests. A writable cold run materializes identical raw data through --out-dir.

Independent exact 1,022-subgraph cut test checked all labels in both fully enumerated tiers, exit 0, margin 1 for each. Canonical sorted label SHA256s: min -1 0287632bff6f9e8071bb2da39e94d7d08cf9573784493bc878bfd893be21ce89; min -2 36f599adc7e9fa6bd65f45e460c59fb3bc192e32dae8a67c9394ca581fce139b. This proof uses independently recomputed union-find cycle ranks rather than the production compact cut predicate. Standalone table verifier can also check materialized fraction rows by --depth 1 or --depth 2 and respective counts.

Cumulative disjoint count including prior positive and min0 tables is 447,634, not the entire 571,982-orbit table. The separately evaluated 110 deep extremal values are outside the four full tiers. Continuing the exact deeper rational RHS approach next, but no generic higher-depth coefficient table asserted here.

## Root cold replay

A fresh writable replay returned exit 0 with both raw SHA-256 values reproduced (peak RSS approximately 573 MiB). The input tables were the independently verified 149,925 positive rows, 116,679 minimum-zero rows and full 43,986 analytic seed rows, with exact digest gates in the code.

With the shared geometry module on `PYTHONPATH`:
```text
python k5_q19_shallow12_compact_actual.py POSITIVE.tsv DEPTH0.tsv SEEDS.tsv --out-dir OUTPUT_DIRECTORY
python k5_q19_depth_table_independent_cuts.py OUTPUT_DIRECTORY/depth1.tsv --depth 1 --count 103613
python k5_q19_depth_table_independent_cuts.py OUTPUT_DIRECTORY/depth2.tsv --depth 2 --count 77417
```

The two new files do not overlap each other or the positive/minimum-zero tables. The restricted half-integral shell and the four complete tiers should not be read as an all-graph formula or a complete table of the negative minimum-deficit levels.
