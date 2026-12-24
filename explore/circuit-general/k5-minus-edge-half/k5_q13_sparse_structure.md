# \(K_5\) residual structure at \(q=13/2\)

After the [exact singleton and cycle waves](k5_q13_affine_waves.md), the remaining 4,086 unknowns have 32,149 distinct projected same-pole position rows. Their support graph separates into one component with 4,076 vertices and ten isolated vertices. GF(2) preselection over the integer rows gives 4,075 independent original rows; a deterministic GF(1009) Markowitz-order factorization verifies all 4,075 pivots, with maximum pivot width 34, peak sampled active fill 27,476, and 373,252 modular coefficient updates. Thus the position rows leave only 11 master coordinates in this selected system, one from the large component and ten isolated.

The ten isolated labels, in order, are:
```
1166616615
1166616624
1166616633
1166626623
1166626632
1166626641
1166636631
1266626613
1266626622
1266636621
```

The remaining free representative under the chosen order is \(2355455343\). Projecting explicit border rows onto these free coordinates selects two contracted marked bases at the lower pole \(q=11/2\), then nine shift/marked rows. They give full rank 11 over GF(1009). The contracted lower bases, in lex edge order and each marked at slot 0, are \(0155555142\) and \(0155555151\).

The lower \(q=11/2\) source periods for the nine shifts are pinned to a separate cold exact table, root-recorded TSV SHA-256 `c1374e033e27ff2e6d49e8f94f2791fdbcf83b970dc57e18cb02cad7c48fd53d`; an independent lane replay recovered the same pairs and checked every lower equation. Values are the rational coefficients of \(\pi^5,\pi^7\):

| Orbit | Label multiplicity | \(\pi^5\) | \(\pi^7\) |
|---|---:|---:|---:|
| 1155515514 | 60 | \(-678049/203212800\) | \(5/13824\) |
| 1155515523 | 120 | \(-7917599/1219276800\) | \(55/82944\) |
| 1155525522 | 60 | \(-722149/180633600\) | \(5/12288\) |
| 1155525531 | 120 | \(8071319/2438553600\) | \(-55/165888\) |

This documents the sparse structural and lower-source controls. It should not be cited as a completed \(q=13/2\) coefficient table without the separate exact rational replay of the sparse giant and its 11-coordinate border system.
