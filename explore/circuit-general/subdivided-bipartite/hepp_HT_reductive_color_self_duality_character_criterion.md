# Representation-level criterion for all finite off-shell bulk-curvature coefficients

Let g be a complex reductive Lie algebra, V a finite-dimensional ordinary representation, and use the flat rank-two HT cotangent matter model and curvature Ward sector already specified: one exterior-degree-zero gauge test, one bulk two-form curvature insertion and any number of exterior-degree-one probes, orientation summed with edge-attached equal reverse cutoff weights. The spatial setting is the all-direct half-space or the actual normalized double; no separate assertion about reflected-only kernel pieces or wall contacts. All necessity examples have separated compact support and both time cutoffs removable.

## Theorem

The following are equivalent:
1. Every such polarized off-shell bulk-curvature coefficient at every fixed order vanishes for all Lie-valued probes (in any instance where the coefficient is defined).
2. They vanish already for profiles whose color lies in one fixed Cartan direction X, tested for each X in a Cartan (one generic separating X suffices).
3. The Cartan weight multiset of the semisimplification V_ss is invariant under λ↦−λ.
4. V_ss is self-dual as a Lie-algebra module.

For completely reducible V this is exactly self-duality of V. In general trace words cannot distinguish extensions. The statement is about the Lie-algebra representation or the restriction of a group representation to its connected identity component; a disconnected group's extra character data are not being probed.

## Necessity from commuting strict witnesses

Take all external color directions equal to a fixed Cartan element X. The bracket curvature part vanishes and every ordered color factor becomes tr_V(ρ(X)^r). The strict odd-arm geometric witness of hepp_HT_U1_curvature_all_odd_ord_sign_symmetry.md applies verbatim: its proof only uses the common scalar color factor and a nonzero spatial signed path sum, so no assumption of real eigenvalues is needed for the color step. In particular at every odd r≥3 there is a compact separated probe with nonzero geometric coefficient (and the same actual-double witness after translating into the interior). If all these values vanish, tr ρ(X)^(2k+3)=0 for all k≥0.

Choose X outside the finite collection of hyperplanes which identify distinct functionals among the weights and their negatives, or evaluate a nonzero weight to zero. In a compact real form one may equally take a generic real Cartan generator and use its common imaginary-eigenvalue convention. For the generic complex Cartan case the Vandermonde argument is unchanged: the distinct nonzero pairs of eigenvalues ±μ have distinct μ², and the odd moment equations Σ d_μ μ³(μ²)^k force all signed multiplicity differences to vanish. Separation by X then distinguishes the original weight labels, not just their values on X. Trace words on a composition series equal the sum of the traces on its successive quotients, so these weights and equations apply to V_ss even when the center acts with Jordan blocks. Equality of the formal Cartan character with its negation is precisely equality of characters of V_ss and V_ss*. For finite-dimensional completely reducible reductive modules such formal characters are injective (separate the central character and use the maximal highest weight of each remaining summand). Hence V_ss is self-dual.

## Sufficiency on every Lie direction

For the semisimple direct sum V_ss≅V_ss*, choose a nondegenerate invariant bilinear form. It need not have a single symmetry type on every block; only ρ(x)^T=−Bρ(x)B^(-1) is needed. Reversing a trace word of r Lie matrices consequently multiplies it by (−1)^r. In the rank-two exterior sector the curvature word has the exact reversal factor (−1)^(r−1): the two-form determinant exchanges its arguments and each of the r−2 one-form contractions picks up its reversed-edge minus (see hepp_HT_quartic_curvature_color_reversal.md). Therefore the color-dressed bulk density reverses by −1 and the equal-weight orientations cancel. The statement applies to every Lie matrix represented in the curvature, including [A,B], without asking that the sources commute. One- and two-arm terms are already exterior zero. Since all original trace words agree with those of the semisimplification, the sufficiency returns to V itself.

For clarity the distinction from literal self-duality for a general Lie module is real: take a one-dimensional abelian reductive Lie algebra with generator represented by a two-by-two Jordan block at eigenvalue +1 and two separate one-dimensional eigenvalues −1. Its semisimplification is sign-symmetric, so all the traced coefficients here vanish, but the module is not self-dual because negated transpose puts the size-two Jordan block at −1. In the compact group representation setting this defect is absent by complete reducibility.

This is an exact color representation criterion for one off-shell bulk-curvature source sector, isolated from local wall B/J terms and any physical gauge-cohomology or anomaly assertion.
