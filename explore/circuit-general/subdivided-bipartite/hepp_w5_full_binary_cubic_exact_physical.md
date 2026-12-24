# Exact full binary cubic of the signed six-loop source

Use the same graph and base source as the [verified diagonal amplitude](hepp_w5_source_cubic_exact_physical.md). The balanced base on vertices (0,1,2,3,4,5,6,7) is (-3,1,-1,1,-1,1,1,1). The doubled rim basis on the contracted W5 wheel is U=(2,0,0,0,-2) and V=(0,2,0,-2,0); their undoubled increments on the original source are (0,1,0,0,0,-1,0,0) and (0,0,1,0,-1,0,0,0). In this basis the homogeneous cubic is the polynomial with the following rational coefficient vectors, in (π³,π⁵,π⁷):
 
| Monomial | π³ | π⁵ | π⁷ |
|---|---:|---:|---:|
| s³ | 4336/10395 | −2549/138600 | −179/73920 |
| s²t | −18383/5775 | 632/14175 | 3329/118272 |
| st² | 5353451/1403325 | −474137/1871100 | −4019/295680 |
| t³ | −70243/42525 | 29263/415800 | 811/84480 |

D=U+V and O=U−V are the diagonal and orthogonal cubic probes. For arbitrary U,V parameters s,t the two mixed coefficients are [P(D)−P(O)]/2−P(V) and [P(D)+P(O)]/2−P(U), respectively. The [machine-readable table](hepp_w5_full_binary_cubic_coefficients.json) includes both coordinate systems. A separate rational replay checked the two original directions and three values away from either axis. This gives the full cubic for this source plane, not the missing orthogonal *linear* coefficient.

## New inner-pair verification

The pinned V archive has 2,170,608 states, SHA-256 933618db2c7aa864debc5795af1d458b5796f3f25caa8c0f1cc7dbdc8c626045. The inner-pair W4 term is (−4079/9450,157/3780) in (π³,π⁵). W5 is (−593/486,11993/69300,2433/2816,0) in π³ times (1,ζ(2),ζ(4),ζ(6)). The independent direct simple residue at x=7 is 5460315/2147483648 (143,668 collisions). The 21-fit reconstruction checks modes 21,22; including the direct Taylor slot gives a separate exact CRT reconstruction with 20 fits and holdouts 20,21,22. Both agree channelwise by independent y and n summations. The latter has exact numerator hash 51ae38fc774dabcce3ed2d748f6e734d721de9a259a5f3a772087d03c27a4313. These use distinct source and projector tags and no shared physical coefficients with U.

Replay the [inner receipt](hepp_w5_v_inner_cubic_compact_receipt.json) with the [exact compact CRT script](hepp_w5_uv_bundle_crt_replay.py) and local analytic helpers:
```sh
PYTHONPATH=../cores python hepp_w5_uv_bundle_crt_replay.py v hepp_w5_v_inner_cubic_compact_receipt.json \
  --sha256 933618db2c7aa864debc5795af1d458b5796f3f25caa8c0f1cc7dbdc8c626045 \
  --bundle-sha256 431438c1f23fa1d5a2e47cedf8f28d33818e8960c8f559e5fc0c0d336f1f6768
```
The other three probes are separately documented in the [diagonal](hepp_w5_source_cubic_exact_physical.md), [orthogonal](hepp_w5_orthogonal_exact_physical_cubic.md), and [outer](hepp_w5_u_outer_exact_physical_cubic.md) receipts.

## A unique real cubic-null source direction

All four U/V coefficients are strictly negative. The real cubic P(U+rV) has negative discriminant, so exactly one of its three projective zeros is real. A [rational interval replay](hepp_w5_cubic_real_direction_verify.py), using the alternating Machin arctangent series to bound π, isolates that slope in (−0.378094351934027,−0.378094351934026). The point U=0 is not a projective root because P(V)≠0. This cancels the homogeneous cubic only; it is not a real zero of the full amplitude along that direction unless the linear term also vanishes.
