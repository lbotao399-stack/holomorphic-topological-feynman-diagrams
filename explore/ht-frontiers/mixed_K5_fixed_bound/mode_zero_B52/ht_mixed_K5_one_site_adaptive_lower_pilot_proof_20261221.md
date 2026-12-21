# Actual one-site adaptive spectral lower at fixed microquadrature

Canonical real fixed P+Q (label 2244343341). This is a separately
reproducible nonlinear adaptive lower test, not a deformed-tube
result. It uses exactly the accepted positive four-mode Jensen
and variance method. No new moment derivative claim is required.

Each old macrocell is already a product of J0×J0 directed site
microcells. For even J0, accumulate its four quadrant moments from
the **same** microcell enclosures during the same site pass.
Refine only selected parents of one chosen site; replace them
by all four disjoint children. Nonselected macrocell moments,
the grid, and the other two site partitions are retained. Compute
each child's expectation only after its correctly enclosed mass
normalization. Use moment data for all directions, not only the
ones used to rank candidate parents. Ranking by zeroth-mode mass
times estimated p_x,p_y,R variance is heuristic and affects no
enclosure; any choice of disjoint refined parents is valid.

The three pair argument arrays are now rectangular. They use
the same exact masses, affine Lorentz arguments, cosine/elliptic
lower interpolants, and existing directed Hessian choices as in
the uniform checker. Each directed child contributes positively.
Because area partitioning is disjoint, the new global lower is
valid independently; keep max of it and the already certified
old lower. Optional Hessian credit need not be monotone under
every parent split; no such monotonicity is assumed.

The helper forms the same positive contraction with rectangular
index lengths. Only the contracted spare length K appears in the
dot-product relative error. Norm bounds and downward multiplier
are unchanged: nonzero X,Y entries are checked in [1e-90,1e20],
K<=2800, no product underflows or overflows, and downward
\(1-(K+8)2^{-50}\) is more conservative than the binary64
\(\gamma_{2K}\) bound. Remaining multiplications and accumulations
are directionally padded. No external BLAS or analytic fit is used.

Sources:
* ht_mixed_K5_positive_vectorized_rectangular_dot_20261221.cpp,
  SHA-256 966f7ae6eef0a3a2a7a86df128a72dfcb970b1b0e882d3bb5879a9aa6f68a8e3.
* ht_mixed_K5_spectral_directional_variance_one_site_adaptive_replay_20261221.cjs,
  SHA-256 0d0df6015869d138c8a2e50a988e385d970cac7c9afdb329bed3bbd17c878066.
Compile helper g++ -O3 -std=c++17 -march=native -fno-fast-math;
set K5_DOT_HELPER to absolute binary path. Invoke node script
with args B0 J0 NM refine-count site-index (x=0,y=1,u=2).

Small comparison cold EXIT0, B0=14,J0=6,NM=2, same 7056 microcells/site:
* no refinements: 196 leaves/site, lower 19.695408098064778;
* 40 parent splits only x: leaves (316,196,196),
  lower 19.704177870163473 (gain .0087697721);
* 40 only y: leaves (196,316,196), lower 19.701720021114614
  (gain .0063119230);
* 40 only u: leaves (196,196,316), lower 19.69985979791888
  (gain .0044516999).
These compare certified lower endpoints, not true errors.
They identify which site's refinement provided the most
observed return at this budget, but should not be extrapolated
to guarantee finer-grid gains.
