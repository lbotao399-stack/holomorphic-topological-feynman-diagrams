# Preproduction directed high-channel estimate (existing receipts only)

    python3 intervals.py --prereq-root PREREQ_ROOT

Reads 11 pinned predecessor interval receipts, then uses only exact rational Minkowski interval arithmetic and the already checked Hermite recipe. No integration, raw lattice, postprocessing, low k0–2 recovery, or phase proof. Coefficients use P(z)=10^28·4^(−7) Q(4,4z,0). Compact-era source variables t=xi/1000 and z_t require 1000^(−k); Q1 additionally has its original positive normalization J. Recover finite raw Q2,k and Q3,k from scaled c by multiplying r^(7−k)/10^28. The k6 enclosure intersects the independent finite-count recipe with the boundary-jet recipe; k7 is the fixed top coefficient. Bounds are exact in preflight.json; decimal table deliberately rounded outward:

| k | Enclosure | biggest separate error contributor | approximate halfwidth from contributor |
|---|---|---|---:|
| 3 | (21.7574,21.8397) | pure r1 | 0.03516 |
| 4 | (1.4487,1.5894) | limiting R4 | 0.03607 |
| 5 | (−8.2126,−7.8805) | pure r1 | 0.11030 |
| 6 | (22.3187,22.4198) | pure r1 (with R6 expanded) | 0.02877 |
| 7 | (−2.9584,−2.8618) | pure r1 | 0.04827 |

Only k3 uses a 14-loop interval; its separate propagated 14-loop halfwidth is <0.001690, compared to >0.03515 from the pure r1 input. In particular these estimates are not the 14-loop box carried forward. Separate errors are ordinary triangle-inequality contributions; no independence assumption is needed. A new directly precombined directed R4 integration can exploit numerator cancellations missing here.

For w=xi/4 and y=1/g, the table evaluates only Σ[k=3..7] c_k E[(w+y V8/4)^k] with heat weights computed by the exact eight-dimensional cube endpoint antiderivative:

| (w,y) | high-only enclosure | dominant channel radius |
|---|---|---|
| (0,1) | (46.3243,47.4417) | 5 |
| (1/4,1) | (116.7775,119.9458) | 5 |
| (1,1) | (1106.1411,1143.6498) | 7 |
| (1,0) | (34.3540,35.1063) | 5 |

Neither these sample signs nor the positive high-only lower bounds determine the signs of the *full* R4 amplitude: all three missing lows may contribute. No synthetic file here matches the directed runner's raw/anchor/withheld contract.
