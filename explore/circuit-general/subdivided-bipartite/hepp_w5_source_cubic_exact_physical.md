# Exact cubic reduction on one balanced source line

This note concerns only the ordered six-loop graph of the exact signed W5 evaluation, with edge order
`01,02,03,04,05,12,23,34,45,56,61,07,73`, the same primitive axis and the same normalization. At vertices 0 through 7 put
$$
  \lambda(s)=(-3,1,-1,1,-1,1,1,1)
       +s(0,1,1,0,-1,-1,0,0).
$$
The edge orientation and positive-domain time chart are the ones used for the published (K(1)). This specifies the problem without adding an ordinary current word to the six-loop graph.

## Why the source dependence is cubic

The exact ear transfer leaves the common beta factor π/2, the (p)-integral over the unit interval, and the signed face sum
$$
        K=-Q_{23}+Q_{34}+Q_{56}-Q_{61}.
$$
The other six singleton faces vanish before integration. The source at vertex 7 is fixed to 1. On each surviving face there are five ordinary current factors; each is linear in the injected source, independently of the two Wick pairings. Therefore the signed coefficient is a polynomial of degree at most five.

Graph reflection sends (1↔5, 2↔4) and fixes (0,3,6,7). It sends (s) to (-s) and exchanges each signed pair of faces, so (K) is odd. The (s^5) term in the W5 pair vanishes because the two source shifts differ by where the *fixed* vertex-6 injection goes. Their (s)-directions coincide and have no vertex-6 component. In W4 the two directed marks are exchanged by the even canonical automorphism ((0,2,1,4,3,5)), without reversing the mark direction. At pure antisymmetric source ((0,1,-1,1,-1,0)), the all-current Wick numerator in the first marked graph is identically zero, by exact coefficient collection; thus the second marked quintic vanishes as well. See the separate sign and quintic-zero replays. Consequently
$$
       K(s)=s\,K(1)+(s^3-s)\,C,\qquad C=[s^3]K(s).
$$
The already computed exact (K(1)) is used only in this polynomial identity, never as a W4 cubic datum.

## W4 normalization and extraction

Write (M_e) for the marked canonical W4 form in case 3 of the boundary reduction, with zero-based edge index (e). In face 23 its canonical injection is
((1,1+s,1-s,p+s,-1-s,-2-p)).
The face-34 injection equals its reflected value at (-s); the directed mark switches from 7 to 8. The inherited two-face transfer is −π/3 times the canonical marked coefficient: the primitive transfer has the displayed minus, the parallel fraction integral is (2/3) and the ear beta is π/2. Hence the signed cubic contribution equals 2π/3 times the cubic coefficient of the mark-7 canonical integral.

For an odd polynomial of degree at most three, (M(2)-M(-2)-2M(1)+2M(-1)) is 12 times its cubic coefficient. After taking that coefficient the (p)-degree is at most two, since only two of the five source slots remain, so the Simpson weights (1/6,4/6,1/6) at (0,1/2,1) are exact. The marked quotient computation yields ((-424/81,3961/7560)) in its (π², π⁴) normalization, giving
$$
         C_4=-\frac{848}{243}\pi^3+\frac{3961}{11340}\pi^5.
$$
Cold replay: 28 Wick blocks, 575085 monomials, 63363 nonzero scalar orbits, and independent modular comparisons with the direct grounded covariance formula at two rational time points. The distinct cubic packet must have quantity `physical_coefficient_s3_W4_pi3_pi5`.

## W5 exact reconstruction

The state archive is an exact integer mixture of the five-rim scalar modes on this source line, after applying the cubic stencil to the *difference* of the two W5 injections at the midpoint (p=1/2). This single-point average is exact for the W5 cubic: the two endpoint shifts differ by a constant direction, leaving only a linear dependence on the ear fraction p after cubic extraction: in the symmetric polarization of the degree-five current product, the cubic term contains three antisymmetric directions and two background directions; the difference of the two background squares factors as their constant difference times their linear sum. On the final normalized archive, the exact shifts/scale agree with the direct signed grounded Wick normalization, whose packed numerator is 240 times (U^7) times the raw cubic. The state archive hash binds the modal and pole receipts.

Put (x=n+15/2, y=4x^2). The modal function has the form
$$
 \mathcal R(x)=\frac{P(y)}{D_0 D(y)},\quad
 D_0=480(15!!)^{5}2^{14}14!,\quad
 D(y)=y^2 \prod_{j=1}^{14}(y-j^2)^{m_j},
$$
where (m_j=3) for odd (j), and (m_j=5) for even (j). The compact denominator has degree 58. The leading coefficients are
$$
 \mathcal R(x)=-\frac{3553}{56}x^{-8}
             -\frac{7500383}{512}x^{-10}+O(x^{-12}).
$$
Thus the first two numerator coefficients at degrees 54 and 53 are known independently of any finite mode.

At a pole candidate (x=z/2), use a contour variable (u) around a left intercept and put (δ=x−z/2). If (p,r) ladders collide, the only singular terms are the regular part times (u^{-p}(u−2δ)^{-r}). Taking the (u^{-1}) coefficient gives the exact local Laurent jet; odd (z) loses one order from the angular prefactor. Values and first derivatives at all 15 nodes come from these residue calculations, not from radial-mode interpolation. A finite integer support census at (z=14) finds 197988 pairs, all (p = r = 1), giving (P''(196)=P'''(196)=0) in addition to the two known zero values. Its simple (x)-residue (16068927/536870912) fixes the nonzero fourth Taylor coefficient there through (dy/dx=56). At (y=144,169), two independently replayed second Taylor coefficients complete the five extra constraints. Their lower Laurent coefficients were reproduced exactly and the higher-jet formula was independently checked against 58 radial-DP modes on signed state fixtures.

These are 35 finite Hermite constraints at distinct nodes, counting multiplicities (5) at 196, (3) at 144 and 169, and (2) elsewhere. For the residual polynomial of degree at most 52, their common nullspace consists of the multiples of a fixed monic degree-35 product. Hence there remain exactly 18 free coefficients. Fit them using the actual finite modes indexed 0 through 17. The modes at 18 and 19 must be measured independently and checked *after* fitting; further measured modes are additional holdouts. Symmetry/root data alone are not a final-amplitude check.

## Compact exact replay

The cheap replay consumes the sealed numerical receipts, not the large packed state archive:

```text
python -B hepp_w5_source_cubic_18mode_assembler.py \
  projectors.log derivatives.log modes.json \
  hepp_w5_source_cubic_w4_receipt.json \
  hepp_w5_source_cubic_pole_support_receipt.json \
  hepp_w5_source_cubic_endpoint_coefficient_receipt.json \
  hepp_w5_source_cubic_second_jet_receipt.json
```

Keep the same-directory exact-arithmetic helpers `hepp_w5_source_cubic_verified_second_hermite.py`, `hepp_w5_full_mode_certificate.py` (for the integer linear-factor multiplier only), `hepp_w5_independent_mode_partial_fraction.py`, and `hepp_wheel_exact_harmonic_quadrature.py`; the repository's standard `cores` directory should be on PYTHONPATH. The assembler checks archive SHA tags, both positive-axis endpoint conventions, every available held-out measured mode, and the absence of the forbidden ζ(6) channel. It independently sums partial fractions in (y) and in (n); the latter additionally checks the cancellation of the odd-zeta, harmonic and log-2 channels. It never invokes the old source assembly routine.

If the W5-only output in the basis π³(1, ζ(2), ζ(4)) is ((z_0,z_2,z_4)), the full cubic coefficient is
$$
  C=\left(z_0-\frac{848}{243}\right)\pi^3
       +\left(\frac{z_2}{6}+\frac{3961}{11340}\right)\pi^5
       +\frac{z_4}{90}\pi^7.
$$
This is the precise conversion used in the replay. Insert the measured final result and receipt hashes only after the physical holdouts pass. No general-source or all-loop evaluation follows from this one line.

## Verified complete physical result

The cubic coefficient is exactly

$$
C=-\frac{846277}{1403325}\pi^3-\frac{293441}{1871100}\pi^5+\frac{153}{7040}\pi^7.
$$

Consequently the linear coefficient is $-23388077\pi^3/11226600+685823\pi^5/6652800+40087\pi^7/3548160$. This determines the entire signed graph on the specified source line. The 18-mode fit held out seven independent physical modes, 18 through 24; their exact values and two independent partial-fraction sums agree. A separate cold replay of the sealed receipt also passed. Independent orientation and marked-density checks were applied to the separate W4 cubic coefficient rather than borrowing the old value at s=1.

Certified intervals from rational Machin bounds show C is negative, the linear coefficient is positive, and there is precisely one strictly positive nonzero root s in [1.011630319858277,1.011630319858278]. The unique positive local maximum is at s in [0.584065037490563,0.584065037490564]. These concern the signed amplitude on this source line; they are not general amplitude positivity statements.

Run `PYTHONPATH=../cores python hepp_w5_source_cubic_receipt_replay.py` from this directory. The sealed JSON SHA-256 is `4410580f2a6fbdf11adad4b99e7b637e0ebf046d4ec3b139cdb2bf39e280208b`. In the Hermite verification loop, zeros added beyond the already checked value and derivative start at derivative order two. The P and P′ values at 144 and 169 are checked against their actual (nonzero) data, not set to zero; at 196 the first two do vanish. This verification distinction leaves both held-outs intact.
