# Exact mirror-orbit upper and cancellation-free adaptive budget for 2334343332

This concerns the genuine neighboring Schwinger label q=5/2, 2334343332,
in its verified real position normalization J[2122222322]/4.
Existing lower is unchanged. No canonical analytic P+Q base is imported
into the neighbor; the only comparison below is between the actual
positive position-mode sums.

## Physical conformal exchange gives a common rigorous upper

Represent actual admissible spoke choices by r=(b_x4,b_y4,b_u4), with
fixed moving side exponents (2,2,1) and fixed third-anchor powers 2.
Write F_k(r) for the complete physical positive mode k in J/4 units.
All geometric/elliptic factors are common throughout this slice;
the only change in density is the product of Poisson powers affine
in the three coordinates r_i. Thus for any finite nonnegative
weights λ_j summing to one, pointwise true site densities satisfy
density_(Σ λ_j r_j)=product_j density_(r_j)^λ_j. Multiply by the
same positive physical kernel and apply weighted Hölder to get

    F_k(Σ λ_j r_j) ≤ product_j F_k(r_j)^λ_j.

The same statement holds for any nonnegative mode subset, e.g.
complete k≥K, since the pointwise summed geometric kernel remains
positive and common. The anchor exchange A0↔A3 fixes A5 and is
a physical hyperbolic reflection; y↔u leaves the sole half edge
yu and interchanges the two equal ordinary edges. Both preserve
the actual paired kernel and whole shape domain, with only a
relative profile permutation. Starting from canonical (1,2,4)
they give (1,4,2), (3,3,1), (3,1,3). The actual neighbor is

    (2,2,3) = (1/4)(1,2,4)+(1/4)(1,4,2)+(1/2)(3,1,3).

Hence every mode and the full positive sums of 2334343332 are
strictly less than the canonical counterpart in J/4 units.
Strictness follows from the equality criterion for Hölder:
the Poisson density ratios are not almost-everywhere constant on
the full positive domain. This is not a pointwise upper by
a bounded canonical ratio (that ratio can in fact be unbounded).
The neighboring tuple (1,3,3) is also the midpoint of the first
two canonical points; (2,1,4) lies outside this hull, not covered.
No general phase positivity outside the proved actual slice is used.

The certified canonical k0..∞ kernel upper is the sum of its actual
non-base positive addends from the exact even K8 splice ledger:
1.19222125016237, .02859991405618950, .03388437320351078,
.00302209298225, .000117568017020512, .036842695096826677,
.029307756671908778, .000811315116367944.
Thus the exact conformal comparison sharpens the neighbor to

    .565838237718020 < J_neighbor/4 < 1.324806965306444191,
    4.201030534350891 < I_neighbor < 9.835946287084705250.

These use the existing distinct actual neighbor lower and omit the
canonical analytic additive constant outright. If a later lower
canonical positive upper is available the exact same comparison
can be rerun; the proof does not depend on the canonical grid.

## A complete positive-mode budget without global high-mode work

For the actual neighbor one can use the same balanced envelope
site measures as for canonical: d_x=d_y=9/8, d_u=5/4, with
both opposing anchors exponent d and the perpendicular anchor
exponent 1. The exact transfer factors are now

    Fn_x = z_xu [P0(u)P3(u)/(P0(x)P3(x))]^(1/8) ≤ z_xu^(3/4),
    Fn_y = sqrt(z_yu)[P0(y)/P0(u)]^(3/8)[P3(u)/P3(y)]^(1/8) ≤ 1.

Indeed these exactly restore original neighbor rows (1,1,1),
(3/2,1,1),(1,3/2,1); use log-Poisson Lipschitz 1.
This is the actual neighbor phase, not canonical Fn_x copied
with its unbounded label ratio. The pair factor z_xy≤1 and the
elliptic J ratio ≤1 in the physical cone n≤sqrt(m); thus the
entire positive variable integral on any exterior shape support
is bounded by 128sqrt(π) times its independent three-site mass
in these true balanced measures. The signed Fermi angular
rectangle |theta|,|psi|≤π/2−δ has explicit site exterior mass
T_d(δ)≤2·4^(-d)[δ+δ^(2d−1)/(2d−1)] and total mass
M_d≤π/4^d. The summed shape exterior bound is therefore

 128sqrt(π)[2 T_(9/8)M_(9/8)M_(5/4)+T_(5/4)M_(9/8)^2].

It is paid once, not once per retained spectral mode. Its geometry
is physical and certified at all half/ordinary contacts.

Set whole target width η_target. Reserve a third for the global
mode tail, fix the smallest K*≥4 with the exact common finite
even bound R_(K*)≤η_target/3, and omit modes k≥K* from all compact
lower sums. In this canonical-orbit comparison the same finite
tail bound holds for the whole neighbor by Hölder. It also follows
directly because the merged neighbor transfers have sums 3 and 7/2
and the actual collision coefficient equals the canonical one.
Example cancellation-free K*: 7 for target 10^-3; 8 for 10^-4;
11 for 10^-5; 16 for 10^-6; 23 for 10^-7. These are exact
positive tail certificates, not runtime claims.

For a compact triple leaf C let M_C be its outward product
balanced mass, and find a certified lower ell_C on
h_xy+h_xu+h_yu using actual ranges, so n≤exp(−ell_C).
You need not evaluate every k<K* there. If stopping at k=L_C,
the entire remaining local positive mode sum has certified upper

   128sqrt(π) M_C exp(−L_C ell_C)/(2L_C+1).

You may assign this to k=L_C,...,K*−1 only; its actual contribution
from modes k≥K* is not credited twice, even if the bound is
conservative. Alternatively use the finite geometric remainder
with the exact factor 1−(n w²)^(K*−L_C). Blend no two unrelated
coordinate supports. A balanced budget ~η_target M_C / total_mass
allows L_C of order log(1/η_target)/ell_C on separated cells;
where ell_C=0 use K*. Retain each verified lower or upper
as a certificate on a positively disjoint leaf, and promote by
direct subleaf replacement, not by subtracting an untracked rounded
physical total.

On each actually evaluated mode k the pointwise distance and
elliptic interval gives an outward upper, and the established
joint positive convex-cell moment evaluation gives a lower.
In original site measures the physical kernel is

 z_xy^(k+1) z_xu^(k+1) z_yu^(k+1/2) J_k(z_yu²).

The monotone elliptic factor ranges from
J_k(1)=2/[(2k+1)(2k+3)] to J_k(0)=π Cat(k)/(4·4^k),
with |J'_k|≤1/[2(2k+3)]. Hence log J_k(z_yu²) is Lipschitz in
h_yu with constant at most k+1/2 even at contact. Full log Lipschitz
constants in individual sites are therefore ≤2(k+1),3k+2,3k+2.
This gives a fallback verified interval on every compact cell
where the sharper directed centroid enclosure is not convenient.
Signed gradients are never fed into a positive mode bound; physical
β integral or its known positive table is assigned consistently.

The local modal-threshold strategy is not just an unchecked
distance cutoff. For a mesh with each individual site diameter
at most h, the true sum distance differs from a leaf lower endpoint
by at most 6h if using independent per-edge exact ranges.
Under the bounded balanced site measures the weighted volume
of the near-triple set h_xy+h_xu+h_yu≤r is O(r^4) for r≤1:
root at u and both other sites lie in balls of radius r, using
the exact hyperbolic ball area and the fixed site-density maxima.
Therefore 1/(sum distance) is integrable with respect to the total
weighted carrier; outside L≤12h the exact range bound ell_C≥L/2.
With a mass-proportional error budget this bounds the *mass-weighted*
number of local mode evaluations by
O(log(1/η_target)+K_* h^4) (also add a constant for ceil).
It is not an unweighted cell count or arithmetic/time bound.
For the spatial/radial tolerance one may use the previously proved
graded Fermi geometry on the balanced carrier or simply take
nested compact partitions and refine with independently directed
site moments. This yields convergence without assuming cancellation
among modes, and the exact local convex lower/upper remain valid
through collisions. No new large contraction is needed for the
conformal upper itself.

Exact constants and K* replay:
 python3 ht_mixed_K5_neighbor_2334343332_exchange_and_adaptive_budget_20261221.py
