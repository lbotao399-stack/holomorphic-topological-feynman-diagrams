# Fourteen-loop fifth-coefficient erratum and repaired phase

The original directed assembly used one copy of the normalized first-jet term B₅/9 in c₅. The exact quadratic interpolation in t=1/r requires two: c₅(1/3)=14R₅/27+Q₁,₅/9+2B₅/9. The independently computed raw source numerator and its fixed-source closure already used the correct raw 2B₅ term; they need no change. At three separate old-width points the correct raw identity and the independently computed compact value agree at both checking primes, and the one-copy formula fails the same six checks.

The new immutable coefficient box adds a directed enclosure of the missing B₅/9 term to the old interval. The added interval is approximately (−1.112189,−1.111460), giving corrected c₅ in (−13.563867,−13.078882). The original box SHA-256 is `1749e757e4373a6011adcf8a2c58c8b5231e399507d75d3d8de470a0bf8d3987`, the frozen missing-term moment SHA-256 is `5bc1349ba7c0b4d37a297b43e15fc3d236ab6527ca3335c287b9eb0975b05f40`, and the corrected box SHA-256 is `5aca266dd23b8d3c31bcf71a6f2643c2c482efa537f91b8092f937992198576c`. All seven other coefficient enclosures are unchanged. The different positive per-graph scaling used in cross-loop root comparisons is not part of the correction.

Cold exact replay of the complete six-uniform gate set on the corrected box confirms the same 0/1/2 positive-root topology. All phase conclusions use the proof structure of the original [all-g theorem](ALL_G_PHASE.md), but the following intervals **supersede** the numerical values from that box. In reciprocal gauge, the boundary roots are in (0.00231445,0.00231803) and (6.56067,6.88007), in increasing order. Therefore the first gauge threshold is between 0.14534 and 0.15243 and the second between 431.40 and 432.07 (outward). At g₀=1 the unique positive raw-source root is between 21.7883 and 23.0043. Boundary roots at zero source are excluded. The second transition was not invalidated, but has still been rechecked here.

```sh
python3 gauge_gates.py corrected_c5_box.json corrected_c5_phase_config.json
python3 check_corrected_c5_point_signs.py corrected_c5_box.json
```

Cross-loop statements that used the superseded fourteen-loop box require their own corrected replay. The ten-, twelve-, and sixteen-loop source phase boxes and proofs are not affected by this assembly term.
