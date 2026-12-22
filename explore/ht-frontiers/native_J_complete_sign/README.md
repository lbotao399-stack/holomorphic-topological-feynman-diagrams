# Strictly positive total native Gaussian unit-cutoff J

For the original compensated Gaussian \(a=-1\), in normalized amplitude \(\mathcal A=(96\sqrt\pi/5)xF_H\), the **actual unit-cutoff renormalized finite part** \(J=\int_0^\infty j(b)\,db\) obeys
\[
0.181409286156587927<J<0.533954463481739071.
\]
In particular its sign is positive. This is not the unrenormalized width derivative, a cutoff-independent sign, or pointwise positivity of the whole density. The origin gives a genuinely negative contribution.

### Full disjoint cover and outward bounds

| Native interval | Integral lower | Integral upper | Proof or replay |
|---:|---:|---:|:---|
| 0–1 | −0.227293310 | −0.154286487 | [Analytic endcap and exact compact replay](../native_J_two_signed_bands/LOW.md) |
| 1–4 | 0.227192992 | 0.281684925 | [Exact compact replay](../DN_GAUSSIAN_NATIVE_J_COMPACT_1_TO_4.md) |
| 4–8 | 0.063014106977997982 | 0.080130021122633352 | [Replay](band04_08.cjs) |
| 8–16 | 0.042872138352307175 | 0.054163972801644594 | [Replay](band08_16.cjs) |
| 16–32 | 0.028898109002805535 | 0.037585177546126073 | [Replay](band16_32.cjs) |
| 32–64 | 0.019053898120056308 | 0.025855355315718430 | [Replay](band32_64.cjs) |
| 64–80 | 0.004538110922312481 | 0.006482680292340320 | [Replay](band64_80.cjs) |
| 80–81 | 0.000233240781108446 | 0.000338818403276302 | [Exact compact replay](../native_J_two_signed_bands/HIGH.md) |
| 81–∞ | 0.0229 | 0.202 | [Analytic signed tail](tail.md) |

All five supplemental compact programs reconstruct the signed native radial envelope and actual BetaPrime pin masses, not independent sign surrogates; the directed Poisson tail and the log counterterm are carried in each opposing bound. Independent cold reruns reproduced each interval in the table. Run each linked program from the repository root as `node --max-old-space-size=240 <program>`; optionally pass the authenticated native input directory. [Exact rational addition](check_sum.py) checks the combined bounds and the scalar tail inequalities. The tail uses the full multiplier \(H_1K_0=25\pi h(1)/64\) in the unscaled mismatch, distinct from \(k=cH_1K_0\) in the log counterterm.
