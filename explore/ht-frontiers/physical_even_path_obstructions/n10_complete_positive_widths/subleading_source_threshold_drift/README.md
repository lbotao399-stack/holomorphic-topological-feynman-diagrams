# Exact first correction to boundary-source threshold drift

All source variables here are raw (no division by 1000). For the parity
normalization Q=-F, let R and S be respectively the leading and first
subleading scaled pure-source polynomials. The actual boundary ξ=0,
y=1/g, has expansion

    r^(-7) Q(r,0,y) = R(y) + B(y)/r + O(r^(-2)),
    B(y) = S(y) + y^2 R''(y)/12.

At either established simple positive limiting root ω of R, the
boundary root has y_r=ω−B(ω)/(r R'(ω))+O(r^(-2)), hence the physical
threshold has g_r=1/ω+B(ω)/(r ω² R'(ω))+O(r^(-2)). The sign of R' is
positive on the lower-root germ and negative on the higher-root germ.
The drift is about the physical source zero ξ=0; it is not the earlier
S(1) calibration. A certified asymptotic drift sign does not by itself
supply a finite-r onset or a statement about initial small-r direction.

## Coefficient formulas and old slots

Use the exact two-jet lookup with D=a+bd, θ=b/(1+bJ), J=d/a. For 2s mixed
marks and raw source power k let L_s,k(b) be the exact signed matching
numerator using old adjugate, as in the already independently replayed
T1 fixed-source scorer. Absorb -(-1)^s 2^s in this numerator (including
Q=-F), not (r)_s. Put G_s,k(b)=L_s,k(b)/(b^s D^5). The D^5 theorem and
slot counting yield a polynomial of degree ≤6 in b. After removal of
θ^r(1−θJ) its sector is exactly
a^(-7−s)(1−θJ)^6G_s,k(θ/(1−θJ)).
The θ-adic first possible power is n=s+k−1. If n=-1 the coefficient at
negative index is by convention zero.

Let G0=[b^n]G and G1=[b^(n+1)]G. Their contributions are the leading
θ coefficient a^(-7−s)G0, and the next coefficient
a^(-7−s)(G1−(6−n)J G0). Write
β_n=(6−n)(n+10)/2. On the boundary the combined O(1/r) weights are
n!(β_n−s(s−1)/2+k(k−1)/12) on the leading sector, and (n+1)! on the
next sector. The last term in the leading weight is from Var(V_r)=r/6.
In the common denominator a^(23/2)d^7, multiplying the leading/n+1
terms by their respective a^n d^(6−n) factors moves the J correction
down to the same n slot. Thus with integer scale 12, old bucket n gets
  a^(4−s) n! G0 [6(6−n)(8−n)−6s(s−1)+k(k−1)],
and bucket n+1 gets 12 a^(4−s)(n+1)! G1. The k=7 coefficient is solely
(7/2)[z^7]R and needs no new lattice.

The distinguished return slot can lower the b-valuation by one:
if the return is in the source, aΛ is its only b-free source selection;
if in the marked block, a is its only b-free mixed selection. It cannot
be in both blocks. Compute selected contributions after factoring their
ordinary b powers; retain the constant and one derivative of the
remaining old currents and old adjugate. Exact D^5 division uses a^5
at the lowest order and (a·next−5d·lowest)/a^6 at one more.
The four active old edges lie within cut sides. Each old factor is
affine in each single active width, while the factor containing that
edge's own slot is independent of that width by adjugate contraction,
and its own source drift term is zero because its cut flow vanishes.
There are 12+s old numerator factors; removal of D^5, which is of
degree five in each active width, leaves G separately of degree ≤6+s.
Multiplying by a^(4−s) gives ≤10. This is why 11^4 old samples suffice,
and why subsequent multiplication by six determinant factors uses the
existing degree-16 layout, no new quadrature moments.

## Independent checks and replay

Rebuild source prefix and append checked suffixes in immutable order:

    sed '/^const fs=require/,$d' T1_DIR/scorer.cjs > drift_run.cjs
    cat drift_jet_suffix.cjs drift_compact_suffix.cjs drift_prod_suffix.cjs >> drift_run.cjs
    EVEN_PROBE_PRIME=1000033 node --v8-pool-size=1 drift_run.cjs 30 K14_DIR/k14_lattice.cjs
    mkdir -p checkpoints tensors
    DRIFT_PRODUCTION=checkpoints nice -n 12 node --v8-pool-size=1 drift_run.cjs 30 K14_DIR/k14_lattice.cjs
    node --v8-pool-size=1 merge.cjs checkpoints tensors OLD_COMPACT_JSON drift_run.cjs

The optional timing argument is the number of tiny timing nodes prior
to production; it may be lowered (but not zero if a timing is wanted).
Checkpoint files cover consecutive old-coordinate pairs with 121 old
nodes each, and record the exact source SHA. The merger tests four exact
old positions per tensor. The probe compares both extracted b jets with
independent full Wick evaluation at seven b nodes plus held-out b=8, and
checks actual fixed-source r1 normalization at all those nodes, at
three old raw points. In addition both prime checks compare original
compact q evaluator against transformed b jets including the n→n+1
correction at 66 sector/point combinations each, with held-out q=2/9.
Run check_exact_Sinf1.py for the independent normalization anchor across
all 83,521 raw monomials; it subtracts the heat term from B(1) and
compares with the previously frozen Newton6/7 signed S(1) tensor.

The full directed contraction reuses the 90,95,95,110 positive Newton
moment cache and the verified exact Bernstein absolute caps for all
seven raw signed numerators. In each output directory use the original
Newton envelope.cjs, exact nodes file, and a copy of moments_eval.py
from the frozen S(1) replay; symlink the same original .npy and moment
receipt. The contraction command uses B0 through B6 as the label.
Finally check_drift_roots.py uses exact rational receipt endpoints
with verified R root brackets and positive-axis Bernstein bounds.

## Certified output (conservative rational decimal enclosures)

The two large-count physical thresholds drift in opposite directions:

| Threshold | Coefficient of 1/r | Eventual behavior |
|---|---:|---|
| g_min, inverse of the higher raw root | [−1.998, −0.386] | approaches from below, increasing in r |
| g_crit, inverse of the lower raw root | [702.772, 908.680] | approaches from above, decreasing in r |

The sign follows by intervals containing the actual limiting roots:
the computed B is strictly positive at both, whereas R' is negative
at the high root and positive at the low root. Monotonicity is
eventual from analyticity of the implicit branches in 1/r and the
strict nonzero drift. The separate [quadratic majorant proof](onset_note.md) gives a conservative sufficient simultaneous cutoff `r >= 2^54` for the physical phase and both monotonicities. This is not a claim of actual onset at accessible counts. The refined low-root proof uses one further existing
leading-tensor contraction (k=1 only), lifted from a^(17/2)d^7 to
a^(23/2)d^7 by a³ and divided by 1000 for conversion to raw source.
The independent lift check uses three original compact Bernstein
evaluations and exact raw monomial evaluations. The refined directed
interval must be contained in the original certified k=1 interval.

Portable entrypoint with positional prerequisite artifact root:
  bash run_relative.sh raw PREREQUISITES
  bash run_relative.sh post PREREQUISITES
  bash run_relative.sh refine PREREQUISITES

The prerequisites are the fixed source/old determinant controls, original
Newton exact cached moment tensor and checks, original exact S∞(1)
normalized tensor/checker, and the accepted limiting root source packet.
An independent checker may read only the small frozen contraction receipts
and exact leading-root receipts; on an independent platform recomputing
floating contraction requires a valid outward error bound, not necessarily
bitwise agreement of dyadic centers.

All-root final rational output is the last line of refined/drift_refined.log.
The old pre-refinement tape is retained separately in tensors/drift_bounds.log;
its lower-root interval crossed zero, and only the high-root sign followed
before tightening. Full raw checkpoints, merged exact integer tensors, and
the refined k=1 tensor are reproducible by the scripts; a frozen compact
receipt is sufficient for replaying the interval layer.


For the standalone exact interval and onset checks, `bash smoke.sh` needs only Python 3 and the sibling published limiting-root packet. The independently regenerated raw checkpoint 57 contains 121 points and all 49 integer buckets per point; see `cold_block.cjs` for the optional exact comparator. Branch-specific large prerequisite artifacts for raw reconstruction are not necessary for this smoke check.

The sharper derivative-majorant replay `onset_sharp.py` improves the conservative sufficient simultaneous bound to `r >= 2^52`. At `t <= t0/2`, each term of degree `j >= 2` contributes at most twice its term in the coefficientwise divided-out remainder bound, since `j (t/t0)^(j-2) <= 2`; compare the earlier factor 7 discussed in `onset_note.md`. This sharper result is included in `smoke.sh` and does not claim the true onset.

### Mapping generated prerequisites for the raw or post replay

- Root file `ht_n10_signed_compact_controls_20261221.json`: the reconstructed parent `compact_controls.json` from the ten-loop benchmark.
- `ht_even_definite_newton_20261221/`: the sibling `definite_every_integer_fixed_source` certificate's scorer and envelope scripts, and its generated `nodes.json`, `newton6.json`, `newton7.json`, and the two `moments-90-95-95-110` files (copy or link those from its work directory).
- `ht_n10_limiting_source1_4_20261221/`: link the published limiting-root directory (preserve its `receipts`) and expose its `k14/k14_lattice.cjs` and generated `k14/source_compact_*.json.gz` at that directory's root. `ht_n10_limiting_source5_20261221/` uses generated `limiting_source_roots/k5` compact outputs.
- `ht_n10_formal_r0_source6_20261221/` uses generated sibling `formal_source6` outputs; `ht_n10_source_taylor_20261221/pure_lambda/` uses the generated pure-source compact row set from the parent source-polynomial replay.
- `ht_all_even_subleading_sinf1_20261221/newtonSinf1.json`: produced by `helpers/combine.py` from the independent Newton and leading compact tensors if missing. This large exact file need not be transferred. `helpers/moments_eval.py` is included, with its old-control filename supplied by `run_relative.sh`.
