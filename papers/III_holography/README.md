# Paper III: twisted holography, branes and line defects

Title (proposed): *Exact Feynman diagrams of twisted supersymmetric theories, III: Twisted holography, branes and line defects*.

Paper III of the series in [`../SPLIT_PLAN.md`](../SPLIT_PLAN.md). Sources (read only): `notes/twisted-holography-paper/` (backbone), `explore/twisted-holography-N4/` (`six-over-N2/`, `finiteN_k2/{threshold,supertranslations,stable-lift}/`), `notes/twisted-sugra-bulk-tests/`, `explore/sugra-11d-qme/curvature-coupling/`, `explore/line-defects/{4d-cs-crossing,wilson-cubic}/`.

Companions: `\cite{PaperI}`, `\cite{PaperII}` from `../companions.bib`. Supplement pointers `\Sref{label}` (xr-hyper prefix `S:`). Repository links `\ghkey{key}{text}` via `repo_links.tex`.

Status tags in the text: [P] proved here; [P+C] proved, finite instances replayed; [C] exact computation; [D] conditional (remarks); [S] imported; [O] open.

## Files

| file | content | pages |
|---|---|---|
| `main.tex` | preamble, §1–13, App. A, bibliography | 1–28 |
| | §1 introduction; §2 setup | 1–4 |
| | §3 ribbon genus law; colour polynomial $N^2+6$, invariance under connected local redefinitions (core calculation 1) | 4–7 |
| | §4 determinant sources at all orders | 7–8 |
| | §5 threshold state, 8,610-term relative brane cycle (core calculation 2) | 8–9 |
| | §6 supertranslations; §7 stable lift: Jucys–Murphy/Weingarten proof of surjectivity for $k\ge L$ [P+C], injectivity data and onset conjecture; §8 bulk-side computations | 9–12 |
| | §9 twisted supergravity bulk tests; §10 eleven-dimensional curvature coupling | 12–17 |
| | §11 Wilson lines in 4d Chern–Simons theory: crossing weights $(\pi-\theta)/(2\pi z^2)$, $\theta/(2\pi z^2)$ (core calculation 3), cubic trace, fusion [D], three-line vertex | 17–21 |
| | §12 open problems; §13 conclusion; App. A certificates | 21–23 |
| `supplement.tex` | S.1 threshold columns, S.2 supertranslation descent, S.3 stable-lift proof, S.4 curvature frames, S.5 density lift, S.6 $H(\theta)$, S.7 determinant fusion, S.8 three-line residues | 8 |
| `references.bib` | source bibliography + CWY I/II, Raghavendran–Saberi–Williams, Hahner–Paquette–Raghavendran, Haupt–Lukas–Stelle, Vafa–Witten, Nikulin | |
| `repo_links.tex`, `story.json`, `build.sh` | repository links, 16 story elements, build | |

## Build

```sh
sh build.sh
```

main 28 pp, supplement 11 pp; 0 errors, 0 undefined, 0 Overfull.

## Review

`research-writing`, profile `article --with visuals --with render`: editorial 1000/1000, strict reader 95/100, task 100/100, decision REVISE. Open: N.4 ($P,F,D,H$ reused across sections, inherited from the sources).
