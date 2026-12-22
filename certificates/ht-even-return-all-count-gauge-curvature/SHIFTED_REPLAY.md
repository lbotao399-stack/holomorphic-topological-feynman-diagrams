# Independent replay of the shifted curvature certificates

Both fixed-count regimes use the pinned `axis_exterior_portable.json` and included standard-library helpers. Run:

```sh
python3 -E -B upper_normalized_shifted_tail_candidate.py axis_exterior_portable.json
python3 -E -B r1_shifted_curvature_fixed_point_candidate.py axis_exterior_portable.json 0 guards
python3 -E -B r1_shifted_curvature_fixed_point_candidate.py axis_exterior_portable.json 0 cubic
```

An independent cold replay passed both strict inequalities: the normalized upper curvature is below -1 across all finite physical upper gauges for integer counts at least 2235; the isolated count-one test is strictly below -1 only at the stated point. For intermediate counts the global strict negativity theorem remains in force, not the sharper bound.
