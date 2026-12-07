# Paper II: quantum supercharges, anomalies and all-order quantization

Title (proposed): *Exact Feynman diagrams of twisted supersymmetric theories, II: Quantum supercharges, anomalies and all-order quantization*.

Paper II of the series in [`../SPLIT_PLAN.md`](../SPLIT_PLAN.md). Rooted-graph supercharges $Q=Q_0+\sum_n\hbar^nQ_n$ with Kirchhoff kernels and heat normalizations; 3d $\mathrm{GL}(2)$+1F spin-five differential; 5d commutative Chern–Simons anomaly, restriction to type A, all-order $\mathfrak{sl}_N$ quantization and $i_4$; central-field cancellation; Ward identities on $\mathbb C^{3|2}$, $\mathbb C^4$, $\mathbb C^5$, $\mathbb C^3$.

Sources (read only): `notes/flagship/flagship.tex`, `notes/3d-supercharge/`, `notes/5d-cs-all-orders/sections/`, `explore/six-d-Q3/`, `explore/taxonomy/{8d-order-three,10d-order-three,higher-order-completion}/`, `explore/physics/anomalies/q2-insertion/`.

Companions: `\cite{PaperI}`, `\cite{PaperIII}` from `../companions.bib`. Supplement pointers `\Sref{label}` (xr prefix `S:`).

## Files

| file | content | pages |
|---|---|---|
| `main.tex` | preamble (shared up to `%% ---- END SHARED PREAMBLE`), inputs | |
| `sec0_abstract.tex`, `sec1_intro.tex` | abstract; questions, Fig. 1.1 argument map, Table 1.1, status rules | 1–3 |
| `sec2_setup.tex` | rooted graphs, Kirchhoff kernel, theta closed forms, heat normalizations, GKW eq. 109 | 3–6 |
| `sec3_three.tex` | 3d: two-loop integral, Wick contraction, spin-five $d_2$, CS forms, four-loop Ward identity | 6–10 |
| `sec4_five_setting.tex` – `sec8_central.tex` | 5d: local cohomology; $o_2$, detector, Vogel table; classification, $i_2,i_3$, $\mathfrak{gl}_N$; $H^4$, all orders, $i_4$; central field, $\mathfrak{so}_5\oplus\mathbb C$ | 10–21 |
| `sec9_higher.tex` | $\mathbb C^{3\|2}$, $\mathbb C^4$, $\mathbb C^5$, $\mathbb C^3$ | 21–24 |
| `sec10_open.tex`, `appendix_certificates.tex` | open problems; statement → check → script | 24–26 |
| `supplement.tex`, `supp_*.tex` | S.1 CS forms; S.2 local cohomology proof; S.3 marked theta kernels, order 3; S.4 $\mathfrak{gl}_N$ brackets; S.5 $(x,a)$ pairs | 8 |
| `refs.bib`, `repo_links.tex`, `story.json`, `build.sh` | references, repository links, 17 story elements, build | |

## Build

```sh
zsh build.sh
```

main 26 pp, supplement 8 pp; 0 errors, 0 undefined, 0 Overfull.

## Status rules

Theorem/Proposition/Lemma/Corollary: proved in text or certificate recomputed independently. Computational result: exact replay. Remark: derivation without independent check. Open problem: not done. Theorem 7.4 uses the inherited integrated four-loop kernels (in its hypothesis).

## Review

`research-writing`, profile `article`: editorial 977.5/1000, strict reader 90/100, task 100/100; decision INCOMPLETE (citation pinpoints against external papers not reviewed). Open: A7.4/S.4 (no closing section), M.4, B1.4.
