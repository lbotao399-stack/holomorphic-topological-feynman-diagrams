# Genuine neighboring Schwinger labels with the same paired K5 angular phase

Take q=5/2 and doubled Schwinger labels a in lex edge order
01,02,03,04,12,13,14,23,24,34 on old vertices 0–4.
Write b=5−a for doubled position powers; add the old infinity
label 5 with b_i5=2. This fixes the canonical normalized chart
with anchors (A0,A3,A5)=(old 0,old 4,old 5) and moving sites
(x,y,u)=(old 2,old 1,old 3). Send old0 to infinity and fix old4
at zero, old5 at unit e in Euclidean R^5.

The slice classified below has exactly the old moving-to-moving
powers b_xy=b_xu=2, b_yu=1, and b_04=1. It fixes all b_i5=2,
every old finite degree sum at eight and every original b_e
in {1,2,3,4}. Only the six spokes between anchors 0 and 4 and the
three moving sites vary. This is an explicitly pinned slice, not
a classification of all index labels or all possible gauges.

## Strict actual labels, complete within the pinned slice

Write r_i=b_(i4) in moving order (x,y,u).
The degree equalities force

    b_(0i) = (4,5,5)_i − r_i,
    r_x+r_y+r_u=7,
    1≤r_x≤3, 1≤r_y,r_u≤4.

There are exactly ten triples. The stdlib checker enumerates all
1022 nonempty proper Schwinger edge subsets for each label,
using strict doubled margin sum_S a_e − 5 h(S). Every label passes
with minimum margin one. It also verifies all 50 completed vertex
subsets of sizes two, three and four, with margin at least one,
and enumerates all old S5 and completed S6 permutations. Thus
the family consists of precisely four distinct corresponding
orbits in both classifications. The table lists all labels in each
orbit appearing in this slice, a representative, exact normalization
I_(q)=Gamma-factor·J, and centered c₂/sqrt(π) for the J/4 convention:

| Representative | Other labels in this slice | Gamma-factor | c₂/sqrt(π) |
|---|---|---|---|
| 2244343341 | 4224341343, 1434344322, 3414342324 | π^(5/2)/3 | −257/2100 |
| 3234342342 | 2424343323 | π^(5/2)/6 | −95/588 |
| 1344344331 | 4314341334 | 4π^(3/2)/3 | −1439/14700 |
| 2334343332 | 3324342333 | π^(3/2)/3 | −2591/14700 |

J is the normalized Euclidean position scalar π^(-15/2) times
the integral over the three moving R^5 sites in the fixed
0,e,∞ gauge. For completeness the Gamma-factor is exactly
∏_e Γ((5−a_e)/2)/Γ(5/2). Derive it from the Gaussian
matrix-tree identity using conductances α_e^(-1), and projective
gauge α_e=1 on the edge between two initially fixed terminal roles.
All other α integrals give Γ((5−a_f)/2) times their position exponent.
The remaining Euclidean radial integral at the distinguished
edge gives Γ((5−a_e)/2)/2 and the sphere area contributes
2π^(5/2)/Γ(5/2); the residual π powers are exactly the chosen
J normalization. All these steps use positive integrals and
the strict cuts, not an analytic continuation through zero.
In particular the known canonical π^(5/2)/3 is recovered.

## Proof this is the physical paired phase, not a weight surrogate

Relative to the actual canonical chart r^0=(1,2,4), the Euclidean
position integrand changes by exactly

    product_i |X_i|^(r_i^0−r_i),

because every changing finite edge joins moving i to old4=0;
the complementary changes at old0=∞ are precisely the homogeneous
conformal completion, not new moving factors. In the same S^5
stereographic projection A3=+first axis is zero and A0=−first axis
is infinity. Its first planar coordinate is
p_i=(1−|X_i|²)/(1+|X_i|²), hence the signed Fermi variable obeys
exp(s_i)=sqrt[(1+p_i)/(1−p_i)]=1/|X_i|.
The entire extra factor is therefore exp[sum_i(r_i−r_i^0)s_i].
It is independent of all transverse angular arguments and is
strictly positive on the original physical signed sites.

The exact canonical transverse S^3 integration and beta pairing
are consequently unchanged on each actual label. In normalized
J/4 units the complete positive physical variable modes have
the exact no-transfer form

    128sqrt(π) ∫ W_x W_y W_u z_xy z_xu sqrt(z_yu) J_ell(m,n)
                     dA_x dA_y dA_u,

where (z_ij,m,n) have the same canonical definitions,
J_ell(m,n)=∫sqrt[(1−w²)(1−m w²)]/(1−n w²) dw over [0,1],
and W_i=(2/π)P0^((S_i−r_i)/2) P3^(r_i/2) P5, S=(4,5,5).
Both the phase and 128sqrt(π) follow by multiplication of the
physical canonical site integrand by the exact extra factor;
no arbitrary profile substitution is made. The canonical
P+Q convention is J_can/4 plus its separately established analytic
constant. We make no corresponding P+Q or analytic-base claim
for any neighbor; J_new/4 is used directly.

Some W_i may be unbounded as ideal point densities, so a theorem
requiring all site weights bounded should not be applied blindly.
Instead balance to the canonical bounded site powers
(9/8,9/8,1), (9/8,9/8,1), (5/4,5/4,1) and retain the exact
Poisson ratios at each moving edge. This is possible with root
u because the changes in both P0 and P3 exponents across the
three sites sum to zero. The transferred ratios have fixed finite
exponents and 1-Lipschitz logs, so the established centered
asymptotic domination and uniform analytic local-disc argument
apply for sufficiently large K. In every label the exact
collision product W_x W_y W_u remains the canonical
(P0,P3,P5) star (7/2,7/2,3), whose mass is 7/(960π²).
Thus in J/4 units all ten physically admissible actual labels
have leading c0=7sqrt(π)/75 and κ=K+1/2 centered even law.

For the centered second coefficient the merged site exponent
rows e_x,e_y are the original W_x,W_y rows just displayed, not the
balanced rows. Apply the separately proved exact collision
moments and universal centered formula. Its computed coefficients
agree on the actual completed orbits, verifying the table.
Neither a universal positivity claim about other label choices nor
a global numeric mode integral is made here.

## Explicit positive higher-mode observable: 2334343332

This neighbor changes b_02 and b_34 down by one, b_03 and b_24 up by
one. Its strict completed position margin is two, and after old0∞
the finite lex string is J[2122222322]. The actual extra Euclidean
factor is |u|/|x|, hence q_x t^σ on the signed longitudinal spare
window where q_x=9/8, t=exp(−|s_u|), σ=±1. Therefore the exact
mode-one angular polynomial Cauchy solver is obtained by shifting the
t exponent by σ and multiplying q_x, without changing the
two physical half-edge or paired-phase assignments. Independent
direct Fermi integration multiplies the original pointwise kernel
by q_x/exp(s_u), before integration.

At the same archived asymmetric retained fixture and real signed
psi windows the conditional J/4 mode-one bounds are

  σ=+1: [0.0000003207092108447623,0.0000003214423109491485],
  σ=−1: [0.0000000527639668348695,0.0000000530506052632815].

Each interval is separately enclosed by the direct geometric
24×24 θ,ψ rectangle checker; the two signs are not identified.
The values include the conditional retained kernel but not the
outer retained measures or the external 128sqrt(π).

In fact the same actual positive support has a finite positive
six-dimensional mass: use the previously verified Cartesian
outer boxes of halfwidth 1/144, within the (32,32) radial macro.
For this statement keep the canonical balanced outer measures
and put the extra q_x t^σ factor inside the conditionals as the
replay does. Log variation of the positive mode-one conditional
with respect to the retained x,y is ≤(17/4)d_x+(11/2)d_y:
the x transfer's Poisson and new exp(s_x) combine to
−(1/4)log cos θ_x; the y transfer costs at most one-half,
the ordinary distance powers give x=4 and y=7/2, and
|∂_m log j1|≤3/4 gives at most (3/2)d_y.
For clarity the y total is 7/2+1/2+3/2=11/2.
On these boxes d_x,d_y<1/60, so this is <13/80.
The positive sign conditional remains >268/10^9 from its
directed center bound times 1−13/80. Each true balanced density
is >1/40, each exact Cartesian box area is 72^(-2), and
the external phase is >192. The positive J/4 mode-one integral
of this subset (hence also of all shapes) is strictly above

    67 / 55987200000000000.

This is a small but genuinely integrated strict finite result for
an admissible distinct Schwinger orbit. No canonical P+Q endpoint,
lower, or upper is altered.

## Reproduction and prior dependencies

1. python3 ht_mixed_K5_actual_same_phase_ten_label_census_20261221.py
   SHA 15c40752651359387c2c1dd30026593760703e64f2d91c826528565ba941eaa2.
2. python3 ht_mixed_K5_neighbor_2334343332_strict_physical_checks_20261221.py
   SHA 1600784731dddf9f0e061dbab09c47df3205deefeffaf075718a3059d8efde38.
3. python3 ht_mixed_K5_neighbor_2334343332_signed_psi_mode1_20261221.py
   SHA 59e828dcf94999c84f7ab98b42cdc3503e0450657711bbf56e49f6b7d747cfcb.
   Last script pins the established canonical mode-one checker and
   its four helper files in the exact modezero-minimal manifest.
   Cold EXIT0 ~4.33 s (time not a general scale promise).

Underlying actual label map: K5_MIXED_CYCLE_CANONICAL_EDGE_LABEL_COLD_AUDIT
inside ht_mixed_K5_canonical_single_log_complete_20261221.md, and the
public K5_MIXED_CYCLE_STRICT_POSITION_EDGE_DELETION.md at
explore/circuit-general/k5-minus-edge-half/ on HT-frontiers PR #3.
Underlying universal second factor: the exact positive three-anchor
centered second-family proof, now applied only after the above
explicit physical neighbor pairing and normalization have been proved.
