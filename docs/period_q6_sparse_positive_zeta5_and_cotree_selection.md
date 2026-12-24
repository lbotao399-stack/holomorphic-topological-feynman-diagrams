# Sparse level-six positive ζ(5), with an exact cotree screening rule

In the fixed K3,3+e edge order (01,03,13,23,04,05,14,15,24,25), label q=6 periods X=(5,1,1,4,2,4,5,2,2,4), Y=(5,1,3,2,3,4,3,4,3,2), Z=(4,2,2,2,3,5,3,4,3,2). Then
  5469 I_X + 148 I_Y + 3357 I_Z = ζ(5)/72.
All three labels are single cotree children of the respective q5 sparse P,Q,R, with zero-based cotrees {0,3,6,7,9}, {0,2,5,7,8}, {1,5,6,7,8}. This is a strictly positive common-chart numerator, not a full U expansion. Vertices 0,1 are the extra edge endpoints; vertex 3 is the chosen trivalent site.

Each selected child has σ_3=6, so exact star-to-triangle has one term. Follow it with the 01 parallel beta and the same cotree complement to prism. Exact data:
- X: K5−e (1,5,5,2,4,5,2,2,4); prism (1,4,4,4,2,2,1,5,1); beta 1/4. Value −1387/65318400+ζ3/50400.
- Y: K5−e (3,3,5,3,4,3,4,3,2); prism (2,2,4,3,3,3,3,1,3); beta 1/2. Value −197/62208−3929ζ3/453600+11ζ5/840.
- Z: K5−e (2,4,4,3,5,3,4,3,2); prism (1,2,4,3,3,3,4,2,2); beta 1/6. Value 3793/21772800+1427ζ3/4082400−13ζ5/22680.
All nine convergence margins are 1. Coefficients use only the established exact prism_q6 table's three rows, not a new full level-six relation solve. Exact rational coefficient summation yields (0,0,1/72).

## Structural screening and obstruction

For a convergent q parent, every direct cotree child converges: for proper nonempty subset S and cotree C, |C∩S|≥h(S), since the tree part of S is a forest on S. For a vertex-3 balanced star parent (σ_3=q), the q+1 child stays right-star-screened at 3 iff |C∩star_3|≤1, and remains exactly balanced iff that count is 1. Of the 135 cotrees of this graph, 72 have count 2, 54 have count 1, and 9 have count 0 (exact finite tree enumeration). Consequently any of the 54 can be iterated indefinitely as a fixed shift to produce a convergent balanced right-star ladder, reducible to one exact prism label at every integer q. This is a selection mechanism for analytically accessible children, not a proof of positive ζ5 isolation at every level. A concrete obstruction to using the full U raise within the same screened pool is: for each of the q5 P/Q/R, exactly 72 children have all three right-star sums >6. For example the cotree {2,3,6,7,9} applied to P gives (4,1,2,4,2,4,5,2,2,4), with right-star sums (7,9,10), left-star sum 10, and convergence margin 1. No automatic right- or left-star reduction applies there.

For a finite exact coefficient pool in three formal channels (1,ζ3,ζ5), if a positive isolated ζ5 vector lies in that cone then support ≤3 by conical Carathéodory: linear dependence among any >3 selected generators permits eliminating one coefficient while keeping all nonnegative. However, the U identity alone only proves this for a complete formally evaluated child cone, not for the right-star subcone. The explicit q6 certificate supplies that membership for the screened pool. Among the 150 distinct labelled-vertex-3 right-star-screened q5 child orbits (24 strict-first representatives), exact evaluation found no single or positive pair isolating ζ5. Thus the displayed triple is support-minimal only there.

## Scope and replay

No ζ5 irrationality or algebraic independence assertion. The three rows come from explore/circuit-general/cores/tables/prism_q6.json on the research branch. For the bounded support check, take the graph definitions from explore/circuit-general/k33e-nonpositive-stars/verify.py excluding its __main__ and read the table JSON text as variable table. Then append:

Run the standalone replay `python scripts/period_q6_sparse_positive_zeta5_replay.py` from repository root, with the exact q6 prism table at its repository path (or provide it as the first argument). It asserts both the sparse witness and the stated finite pool.
