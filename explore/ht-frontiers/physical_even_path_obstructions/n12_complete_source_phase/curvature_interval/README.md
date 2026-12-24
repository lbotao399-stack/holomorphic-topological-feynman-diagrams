# Uniform physical concavity on a finite g0 interval

For the actual definite twelve-loop source polynomial, the existing all-g topology gives exactly one positive source branch for 1/2≤g₀≤2. In centered coordinates z=w+y, y=1/g₀, ξ=2w, write G(z,y)=E P(z+y(X−1)). The branch solves G=0. On each rational y-interval obtained by reciprocating a g₀ cell, choose constant z endpoints where directed Bernstein ranges certify G>0 and G<0, respectively. Exact interval bisection only moves an endpoint when the sign is verified throughout its entire associated y-cell; the original strict sign endpoints and unique-root result guarantee the full root tube.

On each rectangle, use tensor Bernstein conversion with the frozen eight original coefficient intervals. For a given coefficient c_j, first sum all its exact contributions to a tensor Bernstein slot, preserving any cancellations arising from the centered moments; only then apply its directed interval. G_z stays strictly negative in every cell. Evaluate
  z_y=−G_y/G_z,
  z_yy=−(G_yy+2 G_zy z_y +G_zz z_y²)/G_z,
  ξ_gg=2 y³ [ y z_yy+2(z_y−1) ].
The last formula uses dy/dg₀=−y² and ξ=2(z−y); no raw finite differences are involved. The exact interval envelope is strictly inside [−70.232,−0.517] on [1/2,2] (12 cells) and [−11.498,−2.439] on [4/5,6/5] (4 cells); the smaller interval certificate is tighter. Thus the physical source branch is rigorously concave throughout both, with only the already verified coefficient box as input.

Run `python interval.py ../receipts/coefficient_box.json 1/2 2 12` (or arguments `4/5 6/5 4`) from this directory. The generated exact fraction receipts were cold-replayed byte for byte; their SHA-256 digests are in REPLAY.txt. Certificate describes a definite positive branch and curvature in raw ξ,g₀, not curvature in a rescaled coordinate or at a graph cut.
