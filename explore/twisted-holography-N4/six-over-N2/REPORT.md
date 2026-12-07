# Boundary 6/N² and the punctured bulk supercharge

Tags: [chk] exact check in a script of this folder; [drv] derived; [open] not done.

## Replay

```bash
python3 color_ribbon.py color_ribbon.json   # ALL_OK, 0.6 s
python3 sun_direct.py                       # ALL_OK, 1.2 s
python3 gauge_shift.py                      # ALL_OK
python3 dictionary_counts.py                # ALL_OK
```

## 1. Source of 6/N² [chk]

Input: non-closed cochain O = tr(β1β2β3γ^I) ([NOTE.md](../NOTE.md) l.84–96; [independent_bulk_reconstruction](../independent_bulk_reconstruction/README.md) l.140–158).

Σ_σ tr(t_A t_B t_C t_F) C_{σ(A)DR} C_{σ(B)RS} C_{σ(C)SE} = −τ³(N²+6) C_DEF

Q_2 O = ig²τ³(N²+6)/(48(32π²)²) · C_DEF (γ^I)^F (∂∂c^D)(∂∂c^E)

Ribbon contraction, N symbolic (h handles, f empty faces):

| n | colour polynomial | (h,f): coefficient |
|---|---|---|
| 2 | N²+6 | (0,2):1, (1,0):6 |
| 3 | N³+12N | (0,3):1, (1,1):12 |
| 4 | N⁴+36N²+120 | (0,4):1, (1,2):36, (2,0):120 |
| 5 | N⁵+63N³+360N | (0,5):1, (1,3):63, (2,1):360 |

tr(DFE) carries (−1)^{n+1}; multi-trace terms contain tr D, tr E or tr F and vanish on traceless matrices. Direct SU(N) contraction: (N²+6) tr([D,E]F) at N = 2, 3, 4 (240, −390, 1276).

## 2. Bulk counterpart [drv]

One input trace, one output trace: f = n − 2h, ħ^n N^f = ħ^{2h}(ħN)^f; empty face → flux insertion NF, handle → bulk genus.

n = 2: N² ↔ genus 0, flux order 2; 6 ↔ genus 1, flux order 0. No N¹ term at n = 2 [chk]; flux-linear genus-one terms first at n = 3 (h=1, f=1, coefficient 12).

Bulk term ν_in ν_out λ^{2h−2+e} Φ^f A_{h,f}, boundary term μ ħ^n N^f b_h, b_0 = 1, b_1 = 6, ħ = cλ, Φ = κλN:

A_{1,0}/A_{0,2} = 6κ², independent of c, ν, μ, e, τ, g [chk]. κ not fixed in the repo [open].

## 3. Scheme dependence of the raw 6 [chk]

P_H = H(∂_c, ∂_γ) tr(cγ), Q_0 c = −gcc, Q_0 γ = −g[c,γ]:

Q_0 P_H |_{ε+ε−} = g tr([D,E]F) [H(p,q+s) + H(q,p+s) − H(p+q,s)]   (H = [ps]², random H of degree ≤ 4)

Q → e^{ħ²S} Q e^{−ħ²S}: Q_2 → Q_2 + [Q_0,S]. S(O) = (α/g) P_K, K(p,s) = [ps]², S = 0 on the rest of a basis; S(Q_0 O) = 0 (five letters).

κ_2(N²+6)[pq]² → κ_2(N²+6)[pq]² + 2α[pq]²

α = −3κ_2: N²;  α = −κ_2N²/2: 6;  α = κ_2(y/2 − 3): N² + y.

## 4. Invariant part [drv]

1→1 channel, order ħ², N⁰: [Q_0, Q_2^{(h=1)}] = −B_21 B_12 (B_12, B_21: split/join parts of Q_1).

Single-graviton representatives ι with Q_k ι = 0 (LLC; NOTE §4 H3):

π(Q_2^{(1)} + B_21 h B_12) ι = 0.

Two structures agreeing through ħ¹ differ by closed X with πXι = 0, X = [Q_0,S].

Bulk: q_out = l − p + 2n + 2 + b + Σ s_v ([README](../README.md) l.1667–1675); genus ≥ 1, one input, q_out ∉ {0,2} [chk for n ≤ 4, b ≤ 4, Σs ≤ 3].

Genus-one 1→1 comparison on cohomology: 0 = 0.

## 5. Open

- Bulk split/join at genus 0, zero flux: Q_{b,0} I_1 + Q_{b,1} I_0 = I_0 Q_1 + I_1 Q_0 (N⁰ part, order ħ¹).
- κ; cochain-level dictionary I_0.
- Gauge equivalence beyond the 1→1 projection.
- Str(β1β2β3γ^I) sourced by w_I ∂_{w1}∧∂_{w2}∧∂_{w3}: same N²+6?
- A_{1,0}, A_{0,2} not evaluated.
