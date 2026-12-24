# The full physical y-escape endpoint is led only by the A0 cap

In actual normalized J/4 for E=1344344331 minus A=2244343341,
integrate ALL y polar angles at radius r and BOTH other sites
over their entire hyperbolic planes. Let λ=e^-r. The signed
radial density equals

       C λ + o(λ),  C>0,

with exactly the [A0 cap coefficient](A0_CAP_PROOF.md)
 C=16π^(3/2) ∫ W_x^E W_u^E P0(x) sqrt(P0(u)) z_xu dA_x dA_u.
Thus the complete y radial endpoint is eventually positive
in physical E−A normalization, not only a selected cap.
No sufficient finite cutoff radius or global integral sign
is asserted. This classifies the endpoint-leading exponent:
none of the other angular sectors competes at order λ.
It does not compute the first nonzero signed SUBleading
coefficient inside each remaining cap.

## Exact integrable partner transfers

Partition y angles into three fixed π/8 ideal caps, and
the entire remaining angular complement. Use the actual
pair decay e^(-h)=z and ideal Poisson Lipschitz inequality,
as in the A0 proof. First make these fixed transfers of
the xu ordinary edge:

 A: z_xu ≤ (P0(u)/P0(x))^(1/2)(P3(x)/P3(u))^(1/2).
 E: z_xu ≤ (P0(u)/P0(x))^(1/4)(P3(x)/P3(u))^(1/2).

Both are valid because their powers sum to at most one, and
z_xu≤1. In the actual untouched x,u measures, this produces
new positive site exponents in anchor order (A0,A3,A5):
 A partners: x=(1,1,1), u=(1,3/2,1);
 E partners: x=u=(3/4,3/2,1).
Every row is genuinely whole-site integrable: total S is
strictly larger than twice the largest exponent, so elementary
fixed ideal-cap estimates apply. The β/finite positive prefix
factor may be bounded by a fixed finite constant in all
following upper estimates.

For y in its A3 cap use a_θ, the actual radial ideal point
for each y direction, to extract powers of z_xy,z_yu using
z_iy≤2λ P_(a_θ)(i).
For A keep powers 1/2 and 1/4, respectively. At the A3
partner cap, worst integrability margins S−2p_A3 after
including these extra Poisson powers are respectively
1/2 and 1/4. For E keep powers 1/8 and 1/8; the corresponding
margins are 1/8 and 1/8. These give uniform full-site
majorants in θ by bounding the moving Poisson factor by
1/R in an enlarged A3 neighborhood, and by C R outside
it, with R the partner's hyperbolic height. The other fixed
anchor centers remain separated; their margins only
increase once the moving factor is O(R).

## Sector exponents

If local ideal y power is a>1/2 in a row of total S, the
angle-integrated y mass per dr is O(λ^(S−2a)). If a=1/2
it is O(λ^(S−1)(1+|log λ|)): use θ=λξ, the uniform bound
on the local Poisson factor C/[λ(1+ξ²)], and the bounded
angular cap in the original angle. The radial area Jacobian
λ sinh r is O(1). Away from all three caps every y Poisson
factor is O(λ), so the mass is O(λ^(S−1)).
Here S=7/2 for the true y row of BOTH labels.

A3:
 A local y power 3/2 gives O(λ^1/2) site mass and the
 extracted partner damping yields O(λ^(5/4)) altogether.
 E local y power 1/2 gives O(λ^(5/2)(1+|log λ|)) site mass,
 and its extracted damping gives O(λ^(11/4)(1+|log λ|)).
A5:
 both local y powers 1, so O(λ^(3/2)) without needing to
 extract either additional pair edge after the fixed transfers.
Angular complement:
 both O(λ^(5/2)), with the same whole-partner domination.
Thus all three non-A0 portions are o(λ), with honest absolute
bounds for each orbit. The earlier A0 proof handles its
entire fixed cap (not a bounded ξ truncation) and supplies
the nonzero positive coefficient above. Adding is now over
an exhaustive genuine angular partition at fixed y radius.

## Admissible infinite sums

The theorem holds for a fixed finite nonnegative mode weighting
with mode-zero coefficient one, including the finite weighted
Abel-prefix computation. It ALSO holds for the undamped
unweighted full positive sum and for actual Abel damping
a_k↦exp(−(k+1)t)a_k, uniformly for t≥0, with coefficient
C exp(−t). Indeed the actual complete unweighted beta kernel
J(m,n)≤1, so all stated partner majorants remain valid without
a finite mode cutoff. For fixed scaled y angle and fixed x,u,
n,m→0 at the endpoint. The sum of every nonzero mode is
bounded uniformly in t by the undamped positive tail; this
tends to zero, e.g. by summing n^k J_k(m)≤n^k for k≥1.
Mode zero tends to its coefficient times exp(−t).
Dominated convergence for the uniform difference uses the
same all-partner, all-scaled-angle majorant. For increasing t
this is a uniform ABSOLUTE o(λ), not a uniform relative error
with respect to C exp(−t)λ. No corresponding assertion is
made for the infinite j^5-weighted series or its signed
difference; its collision behavior requires separate analysis.

The coarse moving Poisson bound may leave a fixed angular exponent exactly one half; the resulting extra logarithm is harmless because all radial margins in the cap proof are strict.
