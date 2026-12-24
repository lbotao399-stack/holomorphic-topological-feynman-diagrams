# Exact q13/2 shift-only closure and bounded q15/2 pilot

The direct nonpositive-deficit theorem leaves 4,086 positive-deficit scalar \(K_5\) orbit columns at q13/2. Lower q11-to-q13 ordinary and singly marked cotree shifts give 24,211 nonempty occurrences with 22,644 distinct projected integer rows. The deficit relation \(d_i^\mathrm{upper}=d_i^\mathrm{lower}+2-\deg_T(i)\) excludes lower negative-deficit sources from the residual. The retained lower q11 right hand sides already lie in \(V=\mathbb Q\pi^5+\mathbb Q\pi^7\), as do the dropped upper terms by direct analytic evaluation. Thus the projected matrix acts homogeneously in the quotient by \(V\).

## Exact finite-field rank certificate

Order upper labels lexicographically and store marked/unmarked shift rows with full cotree multiplicities, keeping the first source of each identical integer row. Divide each projected row by the positive gcd of its coefficients, an exact rational scaling. Order by width and lexicographic entries.

Use \(\mathbb F_{31}\) and represent each row by five binary coefficient planes. Addition is ordinary five-bit addition with end-around carry, followed by replacing the all-ones representation (31) by zero. The tool checks all \(31^2\) one-coordinate additions. Arithmetic and pivot selection are deterministic, with no random sketch.

1. Take the first 3,862 independent prefix rows (through zero-based sorted row index 12,215), with 4,962,370 finite-field eliminations.
2. Construct the prefix kernel by exact back-substitution on its 224 free coordinates, normalized to the identity there. Every selected prefix row annihilates this explicit kernel, which has exactly 224 independent columns and is consequently the entire kernel.
3. Apply the kernel coordinates to subsequent original tagged rows. The projected system reaches rank 224 at sorted row index 18,980. The two independent sets of rows give a nonsingular square integer minor after the recorded rational content divisions.

The tagged normalized witness SHA256 is b71dd355b51413c483a67d68a114654bcb951f59488fe8a251891c45be338cec. The 4,086 selected row contents are 1 (3,918), 2 (164), 3 (3), and 6 (1). Full-rank reduction modulo 31 establishes full characteristic-zero rank. Exploratory exact modular ranks of the raw projected rows were 4,067 modulo 2, 4,080 modulo 3, and 4,065 modulo 7; none implies rational deficiency. This proves the q13 upper span independently of the earlier position IBP computation. Ordinary shifts transport the already-established two-channel lower bound, so the span is sharp. This is not a re-evaluation of every rational coefficient.

## q15/2 bounded pilot only

At q15 there are 15,998 positive columns. The streamed GF(2) pilot uses two-state bitsets and never allocates a dense factor. It orders nonnegative lower q13 sources by descending number of zero deficits and then by label; within a source, process the ordinary row followed by marks 0–9. Each projected occurrence is content-normalized exactly. Rank of the examined prefix is 8,615. The run deliberately stops at 6,000,051 XOR updates (budget 6,000,000 checked after each row), on zero-based candidate source index 2,589 of 9,411 and after 28,490 nonempty occurrences. Tagged prefix SHA256 8c1e45dd45c349bdff9a39bce9473af6349f3b8e14272f32537a88892f8f9827 pins the witnesses. This is a partial lower rank bound, not an obstruction to full shift-only rank. The earlier q15 two-channel theorem using position and shift identities remains intact.
