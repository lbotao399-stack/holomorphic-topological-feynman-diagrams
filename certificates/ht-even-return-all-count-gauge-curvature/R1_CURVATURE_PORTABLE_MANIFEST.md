# Fixed-r=1 portable curvature packet

Run `sh replay_r1_full_curvature.sh` from any current directory.
The runner relocates to its own directory; all Python helpers
and the pinned data file are siblings below. Python 3.8 or
later, standard library only. No graph integration, retrieval,
nonstandard packages, ambient Python optimization, or bytecode
cache writes. Do not use Python optimization: checked inequalities
are Python assertions.

Required shared input and import closure:

- axis_exterior_portable.json
- axis_exterior_portable.py
- finite_gauge_portable.py
- second_entry_onset_portable.py

The JSON SHA-256 pinned by the entry points is
`9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04`.
The three helper modules' standalone entry points are guarded
by `if __name__ == "__main__"`; importing them reads no auxiliary
data. Each checker opens only the JSON path supplied as argv[1].
The old rational intervals and archived phase candidates are
in code or in this JSON, not in external logs.

Required entry points, in runner order:

| Entry point | Included chart indices |
|---|---|
| upper_branch_gauge_curvature_early.py | standalone |
| early_upper_interior_gauge_curvature.py | standalone |
| r1_bridge_y4_dimensionless_candidate.py | 0–6 |
| r1_interior_curvature_discriminator_candidate.py | 0 |
| r1_middle_connection_dimensionless_candidate.py | 0–2 only |
| r1_middle_replacement_tube_candidate.py | 0–1 |
| r1_upper_interior_dimensionless_candidate.py | 0–4 |
| r1_first_onset_bridge_dimensionless_candidate.py | 0–3 only |
| r1_first_onset_bridge_replacement_candidate.py | 0–3 |
| r1_final_onset_closure_dimensionless_candidate.py | 0–7 |

Every staged index runs both `guards` and `cubic`. The omitted
indices in the superseded height tubes are not used to infer
any signs. The runner stops at the first failing exit.

Proof and context:

- R1_AND_ALL_PHYSICAL_COUNTS_CURVATURE.md
- EARLY_UPPER_BRANCH_GAUGE_CURVATURE.md
- EARLY_UPPER_INTERIOR_GAUGE_CURVATURE.md
- R2_FIXED_DIMENSIONLESS_CURVATURE.md (preceding r>=2 theorem)

Archived output logs can be included as receipts; they are not
runner inputs. The fixed-r=1 proof plus the already certified
r>=2 proof gives all physical positive integers. This runner
does not independently rerun the preceding r>=2 chain.
