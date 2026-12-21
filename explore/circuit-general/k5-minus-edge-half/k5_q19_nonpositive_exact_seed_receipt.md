# Exact q=19/2 coefficient pairs for all 43,986 sufficient nonpositive seeds

The [strict position reduction](k5_q19_nonpositive_43986_seed_bound.md) leaves a sufficient analytic set of 34,353 degree-zero, 8,502 degree-one, and 1,131 degree-two seeds. Each now has an actual exact rational coefficient pair in the repository convention (c_5pi^5+c_7pi^7). This does not by itself materialize the 422,057 nonpositive coefficient pairs.

The [chunk manifest](k5_q19_nonpositive_exact_seed_manifest.json) fixes each raw TSV digest. A separate exact audit reassembled all thirteen chunks, verified uniqueness and lexicographic canonicality under all 120 vertex permutations, and enumerated all 1,022 nonempty proper edge subsets using union-find for every row. The minimum doubled cut slack is one in each degree class. Positivity was checked with rational Machin upper and lower bounds on (pi).

Canonical output: one row per orbit, sorted by the ten-digit edge label, no header, with label and the two reduced rational coefficients separated by ASCII tabs and ending in LF. Raw byte count: 2,657,849. Raw SHA-256:
`f7de0c1dc34694cceb063375907d3e126bedafa3fab07c952914afe8b46f9c6b`.
The least common denominators of the two columns are 4351261840370565120000 and 211888064634062921898393600. The exact numeric evaluation uses the position-space Laurent and tensor rules, not modular interpolation or a fitted (pi)-channel. The completed positive table is a separate input to the affine propagation.
