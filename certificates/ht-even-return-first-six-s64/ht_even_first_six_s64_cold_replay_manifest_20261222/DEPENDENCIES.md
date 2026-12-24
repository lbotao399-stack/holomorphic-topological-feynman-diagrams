# Cold replay manifest for the first six mixed crossings at s>=64

Run replay.sh with Bash in the authorized cold environment, providing the directory containing the four frozen sibling packets as its positional argument. It checks manifests, then exactly reproduces the 17 new staged logs with byte equality and individual resource ceilings; no network, retry, or changes to frozen inputs. Old certificates below are separately pinned dependencies, not automatically executed by this runner. The runner does not run the distinct r67/r78 tails or claim a result for them.

| Scope used | Immutable public snapshot | Certificate path |
|---|---|---|
| Robust high chart (ratio-free t<=1/64 and y chart) and limiting A interval (local curvature control at t=0 only) | 48f814dfd11c47401e56006f31d0c5fc4a0899c6 | certificates/ht-even-return-quantitative-crossing-separation/{PROOF.md,ratio.py,convex.py,SHA256SUMS} |
| Old target comparison boxes for (3,4),(4,5),(5,6), and early pure/upper controls | 15919167442e6ebe074949e9b1aca49c270deb8a | certificates/ht-even-return-first-six-crossing-order/{PROOF.md,check.py,endpoints.py,SHA256SUMS} |
| Old target comparison boxes for (1,2),(2,3) and physical first-three endpoint controls | 15919167442e6ebe074949e9b1aca49c270deb8a | certificates/ht-even-return-first-three-crossing-order/{PROOF.md,check.py,SHA256SUMS} |
| Reflected scale-score and physical-to-shared direct36 transfer reference | 15919167442e6ebe074949e9b1aca49c270deb8a | certificates/ht-even-return-shared-exterior-threshold-drift/README.md and analytic controls linked there |

The first-three and first-six order snapshots are read on their fixed-low (v,z,δ) signed tensor components, not for their original high integer s>=400 premise. See the packet FIRST_SIX_RECEIPT.md for conditional logic and exact proof scope. The older s96 high fixed-z core (through t=1/96) and low early-domain cover through y=4 are inherited from the complete prior s96 receipt: sibling ht_even_direct_same_source_low_pair_r78_s96_tail_candidate_20261222/COMPLETE_RECEIPT.md, with directly relevant sibling exact hashed terminal steps ht_even_high_fixed_z_offset_s96_onesixth_tail_candidate_20261222/{RECEIPT.md,RECEIPT.sha256} and ht_even_early_upper_continuation_s96_candidate_20261222/{SCOPE.md,RECEIPT.sha256}. The old fixed 1–3 lower >A+1/2 is stronger than needed and is inherited from that same complete receipt; the new replay independently verifies >A+1/4 for rows 4–8. The old theorem receipt is not equivalent to rerunning its transitive dependencies.

Static preparation only; no cold replay or GitHub writes by preparer. Verify resource caps and obtain separate authorization before running.
