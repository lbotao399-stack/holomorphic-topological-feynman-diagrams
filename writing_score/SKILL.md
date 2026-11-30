---
name: article-write-and-score
description: >-
  Combined scientific article writing and 24-axis quantitative 1000-point scoring
  system (+ 4 mandatory non-scored pass/fail gates) for theoretical-physics and
  mathematics manuscripts. Scores 4 macro-categories across 24 specific dimensions:
  Category I (300 pts, 7 axes) Front-Door Readability (Abstract, Introduction,
  Pre-Existing-QFT Obstacles, and Self-Contained Summary of Results); Category II
  (300 pts, 7 axes) Main Content Depth, Tight Deductive Logic, Zero-Leak Exposition
  ("反泄露 / not-防御"), and All-Loop Feynman-Diagram Calculation Content;
  Category III (150 pts, 5 axes) Custom Language & Physical-Naming Discipline and
  Reader-Background Bridging; Category IV (250 pts, 5 axes) Visual & Figure Usage
  Quality (comprehensive in-situ Feynman-rule/propagator/diagram figures and strict
  first-mention table/figure adjacency). Enforces MUST-PASS gates: Gate A
  (Bidirectional Zettelkasten Notation Sync Z <-> Article), Gate B (Clean Build &
  Direct Affirmative Prose), Gate C (Citation Integrity & Bibliographic Verification),
  and Gate D (GitHub Sync). Activate whenever writing, revising, auditing, or scoring an article.
---

# Scientific Article Writing & 24-Axis 1000-Point Scoring System (`article-write-and-score`)

This skill operates as a **high-resolution 1000-point write-and-score engine** for theoretical-physics and mathematics articles. Every manuscript drafted or revised under this skill must pass **Non-Scored Mandatory Hard Gates** (`0` pts, `MUST PASS`) and achieve **$\ge 920.0 / 1000.0$** (with **$\ge 80\%$** on each of the four macro-categories) across **24 fine-grained scoring axes** (`scripts/score_article.py`).

> **Separation of Concerns:** Formal mathematical rigor and symbolic algebra verification are intentionally excluded from this 1000-point rubric and handled by dedicated verification agents. This skill owns **front-door clarity, zero-leak main-text exposition, physically transparent variable/diagram naming, model generality, diagram-level physical transparency, custom language hygiene, reader-background accessibility, visual/figure craft, bidirectional Zettelkasten notation sync, and citation integrity**.

---

## 1. Three Mandatory Non-Scored Hard Gates (`0` Points — `MUST PASS`)

A manuscript is **blocked from release** regardless of its 100-point score if any Hard Gate has $> 0$ violations:

1. **Gate A — Bidirectional Ospero Zettelkasten Notation Sync (`Z <-> Article`):**
   - *Forward Lock (`Z -> Article`):* 100% compliance with [references/zettelkasten-notation-ledger.md](references/zettelkasten-notation-ledger.md) and `/Users/libotao/.gemini/antigravity/scratch/knowledge-vault/` (default Euclidean signature stated once upfront with Boltzmann weight $\mathrm{e}^{-S/\hbar}$ and $S = -\mathrm{i}S_{\mathrm{Lor}}$, **omitting `_E` subscripts** on $S, \mathcal{L}, \Gamma, j^\mu$ and banning `S_{\mathrm{BV}} = -S` sign-flip clutter; always $s\mathcal{O} := \{S, \mathcal{O}\}$; **intrinsic gauge-independent $\QBV := \{\SfreeBV, -\}$ in canonical unshifted BV coordinates**—never `\QBV(\sigma)` or gauge-shifted `\QBV`; uniform $\delta_{\mathrm{gauge}}\phi^I = -\mathrm{i}g\ghc^A(t_A)^I{}_J\phi^J$; `\ddagger` antifields; `{F,G}` antibrackets; `\ghc/\ghc'` ghosts; `(-\nabla^2)` scalar Laplacian vs.\ `\nabla_\mu`; Weinberg $(\sigma^\mu)_{a\dot{b}} / (\bar{\sigma}^\mu)^{\dot{a}b}$ and Weinberg–Srednicki 4-spinors $\lambda_\alpha{}^A$, $\bar{\lambda}^{\alpha A} := \lambda_\beta{}^A C^{\beta\alpha}$ with $\{\gamma^\mu,\gamma^\nu\} = 2g^{\mu\nu}\mathbf{1}_4$ and **zero** spinor transpose `^T`; `\dot{+},\dot{-}`; zero dual `^*` on linear maps $\iota,\pi,\PacZ$; and semantic `\substack{...\\\mathrm{label}}` on every discrete `\sum_`).
   - *Reverse Feedback (`Article -> Z`, 反哺):* Newly established canonical notations, block operators, propagators, and macros must be synced back into `knowledge-vault/notes/*.md` & `ospero.toml` and verified via `ospero_build.py build /Users/libotao/.gemini/antigravity/scratch/knowledge-vault --strict`.
2. **Gate B — Clean Compilation, Zero PUA Figure Glyphs & Direct Affirmative Prose Gate:**
   - `0` LaTeX errors, `0` undefined references/citations, `0` `Overfull \hbox`/`\vbox`, `0` missing glyphs, 100% embedded fonts, **zero Private-Use-Area (`U+E000–U+F8FF`) Unicode glyphs in external PDF figures** (such as Mathematica `\[ScriptCapitalD]` / `\[GothicC]` / `\[Rule]` PUA exports that turn invisible in PDF.js), and `0` banned vague/negative tokens (`\sim, \approx, \propto`, `only`, `does not`, `do not`, `proportional to`, raw Markdown `**`).
3. **Gate C — Citation Integrity & Bibliographic Verification Gate (`文献引用强制门禁`):**
   - `0` undefined `\cite` keys, `0` uncited orphan `\bibitem`s, `0` duplicate keys, `0` empty/placeholder citations, complete title + year/`arXiv` metadata on every entry, non-breaking `~\cite` ties, and primary-source/web verification of arXiv IDs, author lists, titles, and `[Theorem/Section]` locators.
4. **Gate D — Mandatory GitHub Synchronization (`GitHub 自动同步门禁`, user rule 2026-11-28, updated 2026-11-29):**
   - Whenever an article or lecture monograph has a corresponding GitHub repository, **every creation or revision must synchronize (`git add`, `git commit`, `git push`) BOTH the updated `.tex` sources + compiled `.pdf` AND this `article-write-and-score` skill (`writing_score/` in the repository, including `SKILL.md`, `scripts/score_article.py`, `scripts/strict_audit.py`, `references/`, and `story.json`) to that GitHub repository** before release.

---

## 2. The 24-Axis 1000-Point Quantitative Scoring System

### Category I — Abstract, Introduction, Obstacles & Summary of Results (`300 pts` · 7 Axes · Floor `240.0`)

| Axis | Pts | Specific Requirement & Anti-Pattern Checked |
| :--- | :-: | :--- |
| **`A1` Abstract Brevity & Structure** | **40** | Single compact paragraph (`100–165` words, `3–5` crisp sentences), readable in one breath; penalizes multi-paragraph or $>175$-word Abstracts. |
| **`A2` Abstract Physical Essence vs.\ Clutter** | **40** | Weaves minimal background into physical Ward-identity essence + familiar-regulator reproduction + intuitive steps + fundamental Feynman-diagram demonstration + pAQFT framework; zero software names (`FeynArts`), zero tuples (`(t,t')`), zero misleading `"linearly dressing"`. |
| **`A3` Intro Opening & Mechanism Generality** | **40** | Motivates the physical question immediately and attributes mechanisms at their true generality (`in SCFTs such as N=4 SYM`, `can lift some unprotected classes`). |
| **`A4` Pre-Existing-QFT Obstacle Framing** | **60** | States obstacles strictly in universal QFT objects every physicist already knows ($\dsusy\Psi_{\mathrm{gf}} \neq 0$ in $\partial^\mu V_\mu = 0$; nonlocal $(-\nabla^2)^{-1}$ poles; physical $\nabla_{+\dot{a}}$ vs.\ twisted $\partial_{+\dot{a}}$ & $V_{+\dot{a}}$ loop contraction; $W = (\Wb)^\dagger \neq 0$)—**zero** leaked solution macros (`\QLF,\Qstd,\Qsplit,\PacZ,\BPS_r,dZ_I`). |
| **`A5` Summary of Results Self-Containment** | **50** | **Unconditional First-Appearance Definition Law (`C102`, zero exemption for front-matter summaries):** every symbol appearing in `Abstract`, `Introduction`, `Overview of Principal Results`, `Figure 1.1`, or `Roadmap` MUST be explicitly defined at or before its very first occurrence (checked per symbol, never masked by an unrelated `:=` on the same line); **zero** cold body symbols (`\ff`, `\rho_\lambda`, `S_{\mathrm{int}}`, `\kappa^{\cR}`, `\Psi_\xi`, `\ghc`, `\ghb`, `scale-$L$`, `\xi^-`, `J_L`, `\Delta_{\mathrm{can}}`, `\Wmarg`, `D_0`, `\Xi_L`, `\chi`, `\log\frac{3}{2}`, `0.5 + 1`), **zero** `"unmarked"` (`C101`), and **zero** confusing `"linear field dressing"`. |
| **`A6` Section Roadmap Clarity** | **40** | Closing roadmap introduces each section's goal from the reader's epistemic state without premature presuppositions (`how s_1, ..., s_n are defined and what consistency conditions they must satisfy`, `illustrates this by the familiar example of scale invariance and scale-invariance breaking in dimensional regularization`, `BPS pairs`, `algebraic (local, non-propagating) retraction`)—never `"why they are defined as they are"` (`C106`), `"ordered BPS pairs"` (`C104`), bare `"algebraic retraction"` (`C105`), or raw unintroduced symbol lists (`C103`). |
| **`A7` Pedagogical Tone & Genesis Framing** | **30** | Candidly communicates target audience and pedagogical intent across Abstract, Introduction, and Acknowledgments. |

### Category II — Main Content Depth, Tight Deductive Logic, Zero-Leak Discipline ("反泄露 / not-防御") & All-Loop Diagram Calculation (`300 pts` · 7 Axes · Floor `240.0`)

| Axis | Pts | Specific Requirement & Anti-Pattern Checked |
| :--- | :-: | :--- |
| **`B1` Zero-Leak Discipline & Notation Economy (`反泄露 / 模型一般性 / 新记号可约性严控`)** | **60** | **Cover-to-Cover Multi-Axis Anti-Leak & Notation-Economy Engine (whenever one leak is spotted, audit the ENTIRE manuscript):** (i) **Zero Prompt/Rubric Meta-Leaks** (`"physics-first"`, `"problem-first"`, `"front-door"`, `"non-defensive"`, `"In-Situ"`); (ii) **Zero Software/Package Name Leaks** (`FeynArts`, `FormCalc`, `FeynCalc`, `QGRAF`, `Mathematica`, `SymPy`, `Maple`, `Python`); (iii) **Strict Notation Economy & Zero Reducible / Single-Letter / Colliding New Symbols (`C98–C100`)**—minimize total new symbols globally; **never** coin single-letter or ad-hoc aliases for expressions already clear in standard symbols (`u_{\dot{a}} := p_{1,+\dot{a}}, v_{\dot{a}} := p_{2,+\dot{a}}` instead of $p_1, p_2$ and $\partial_{+\dot{a}}$; `\varepsilon_+(u,v)` instead of $\partial_{+\dot{a}}\otimes\partial_+{}^{\dot{a}}$; `\ff^A := \frac{\ii}{2}\fhat{}^A`; `\rho_{\mathrm{DR}}`; `q_0, q_1`; `M_1, M_2, M_3`; `z, \zeta_n, \mathcal{Z}` instead of $\hbar^n\delta S_n$ and $\mathcal{O}_n$; `\Pi := \iota\pi`; `s_1(t), s_2(t)` colliding with loop supercharges $s_1, s_2$; `P := s_0\mathcal{O}` colliding with propagator $P$; `\mathcal{B}_{\mathrm{phys}}`); temporary helper shorthands are permitted **solely inside a strictly local proof/derivation block (`<= 45` lines, used multiple times)** and never for one-off expressions; (iv) **Unconditional First-Appearance Definition & Zero Forward-Definition / Forward-Eqref Leaks (`C102a`)**—every symbol in `Abstract`, `Introduction`, `Summary of Results`, `Figure 1.1`, and body text is defined at/before its very first occurrence (`\Pi_1\Pi_2`, `P_{\mathrm{ac},0}^{(2)}`, `T_2 = \{r_1 + r_2 \le 1\}` banned), with **Zero Redundant Dependent Letters** (never carry separate $\bar{\lambda}_{\dot{a}}$ rows once $\bar{\lambda}_{\dot{a}} \simeq \frac{1}{2}\partial_{+\dot{a}}\ghc$ is established); (v) **Strict Pedagogical Analogy Isolation (`C102b`)**—standalone pedagogical warm-up analogies (e.g., §2.2 classical scale/dilatation breaking in DR) must be explicitly bounded and **never** bleed into or be cited inside SUSY/twist/RG theorems (`\rho_\lambda`, `"scale dilations"`, `eq:dil-*` banned outside §2.2; formulate RG flow purely via subtraction scale $\mu \mapsto \lambda\mu$); (vi) **Zero Internal Negative-Contrast Jargon (`C101`), Toy-Model, Certificate, or Repo Leaks** (`"unmarked"` banned alongside `"untwisted"`; zero `over \mathbb{Q}(\ii,\sqrt{2}) \oplus \mathbb{Q}(\ii,\sqrt{2})\log\frac{3}{2}`, `stage25`, `.py`, `GV3/GH3`) and **Zero Defensive Hedging**. |
| **`B2` Explicit General-Momentum Operators, Stripped Feynman Rules & Stage-by-Stage Propagator Transfer** | **40** | Zero schematic shorthand (`Vector (s_1, s_2)`), **zero artificial $q_\mu = 0$ vs.\ `\mathrm{deriv}` splits**, and **zero Lagrangian-monomial or opaque fibre-Wick sign tables as substitutes for Feynman rules**: displays explicit gauge-fixing actions $S_{\mathrm{gf},\sigma}$ in equations (not prose), intrinsic $\sigma$-free $\QBV$ with all $\sigma$-dependence in $\QGF_{\mathrm{cov}}(\sigma)$, complete $\sigma$-dependent propagators with full Lie/Kronecker tensors ($\delta^A{}_B, \kappa^{AB}$), **true stripped momentum-space Feynman vertex tensors** across all physical + BV-antifield vertices, explicit schedules $(s_1(t), s_2(t))$, side-by-side forward ($\delta_0$) vs.\ backward ($\PacZ$) contractible-pair tables, and **complete stage-by-stage propagator-transfer tables** across both $t \in [0,1]$ and $t' \in [0,1]$. |
| **`B3` All-Loop Feynman-Diagram Content, Cut Physics, Twist Contrast & Counterterm Trio** | **50** | Obeys **`Figure + Formula > Display Equation > Inline Math + Text > Pure Prose`**: derives **both one-loop $s_1\mathcal{O}$ and higher-loop $s_n\mathcal{O}$ ($n \ge 2$) directly from first principles** (`(6.1)`–`(6.2)`), explicitly proving why $s_n\mathcal{O}$ is UV-finite, how singular counterterms lock to cut-graph UV poles, what $s_{n-k}$ acts on (subtracting $-\sum_{m=0}^{n-1}\hbar^m(s_m\mathcal{O})_\eps[L]$ to cancel nonlocal $L$-dependent tails vs.\ acting on finite scheme shifts $\mathcal{R}_k$), why $\check{K}_\eps = K_\eps - K_0$ vanishes on bridges and localizes 1PI loops, and **why $(\Ehol, \dbar^*)$ has zero $-1$ ($-K_0$) subtraction** ($\dbar\Ihol = 0 \implies +\Khol_\eps$); analyzes the **counterterm trio** ($\mathcal{O}_n^{\mathrm{CT}}$, $s_0(\mathcal{O}_n^{\mathrm{CT}})$, $(s_0\mathcal{O})_n^{\mathrm{CT}}$); unifies multi-gauge $(t,t')$ diagram contractions into one multi-tier figure with self-documenting diagram names; and evaluates $\lim_{\eps\to 0^+}$ at fixed finite $L > 0$. |
| **`B4` Independent Multi-Regulator Grounding & Unified DR BV Cuts** | **40** | Cross-checks abstract homological/twist formulas in an independent standard QFT regulator/gauge (e.g., BMHV dimensional regularization across general $\fg, \cR, W, \Wb$), drawing DR antibracket insertions ($E_{\mathcal{O}}$, $\Delta_0$, $\Delta_{\mathrm{dil},0}$, $\Delta_{\mathrm{BRST}}$) as explicit Dirac-delta BV cut edges ($\delta^{(d)}(x-y)$ driven by $d$-dimensional hat spinor/dimension algebra) rather than point-like $\delta(0)$ blobs. |
| **`B5` Boxed Step-by-Step Proofs & Off-Shell BV Intuition** | **30** | **Every `\begin{proof}...\end{proof}` sits inside a clean breakable `tcolorbox` block (`\tcolorboxenvironment{proof}{breakable,...}`)** and carries complete step-by-step derivations (explicit loop integrands, momentum shifts, determinant cancellations, and proper-time integrals rather than compressed one-sentence sketches) alongside physical/algebraic off-shell BV intuition. |
| **`B6` Tight Deductive Logic & Single-Topic Paragraph Flow** | **40** | Every formal block (`Definition`, `Proposition`, `Theorem`, `Lemma`, `Corollary`, `Example`) is **motivated beforehand** so readers always know *what* is being done and *why* the previous step forces the next—**zero cold back-to-back formal-block jumps** (`< 8` prose words between blocks), and single-topic paragraphs ($\le 265$ words). |
| **`B7` Standard arXiv Heading Hierarchy, `DR before Costello BV` Order & Body/Appendix Split** | **40** | **Standard arXiv / JHEP three-level numbered heading hierarchy** (`\section` `\Large\bfseries`, `\subsection` `\large\bfseries`, `\subsubsection` `\normalsize\bfseries` with `secnumdepth=3`, `tocdepth=2`, zero structural `\paragraph` subheadings, clean boxed proofs and numbered `\begin{example}` blocks); standard-QFT / dimensional-regularization one-loop derivations sit **wholly ahead of Costello's BV formalism** with higher-loop DR in an Appendix; concrete actions, gauges, Feynman rules, and diagram amplitudes precede abstract pAQFT formalisms; sector-specific background enters as an in-situ `Background Card` right where first needed; spinor/bispinor/superspace conventions live in Appendices. |

### Category III — Custom Language, Physical Variable Naming & Reader-Background Bridging (`150 pts` · 5 Axes · Floor `120.0`)

| Axis | Pts | Specific Requirement & Anti-Pattern Checked |
| :--- | :-: | :--- |
| **`C1` Custom Language, Physically Transparent Naming & Anti-Pollution Hygiene** | **30** | **Mandatory Physically Transparent Naming (`新变量与费曼图必须物理命名`)**: never name new variables, vertices, or Feynman diagrams with opaque arbitrary letters/numbers (`S_1..S_4`, `A_1, A_2, B, C`, `H_1..H_3`, `D_1..D_4`, `A + B + C + E`, bare `A_1` mixing vertex, bare `U_1` primitive)—always use self-documenting physical subscripts ($\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+}$, $\Gamma^{\mathrm{split}}_{\mathcal{O},\bar{F}^\ddagger}$, $\Gamma^{\mathrm{hol}}_{\mathcal{O},\beta^{(0)}}$, $\Gamma_{\mathrm{box},\bar{\lambda}}$, $S_{\lambda\ghc'}$, $\QGF_{\mathrm{hol}/\mathrm{in}/\mathrm{out}/\mathrm{ac}}$); zero twist-insider `"untwisted"` slang; zero `"Euclidean BV"` / `"Euclidean QME"` pollution and $\le 3$ `"Euclidean"` mentions total; zero `"antifield-independent"` slang; zero ad-hoc $c_2 := g^2 C_2(\fg)$; zero `"right-to-left momentum"` leaks; zero unanchored `"scale-$L$"`. |
| **`C2` Problem-First Ward-Identity Motivation** | **30** | Demonstrates the concrete familiar-QFT Ward-identity / tree-level Feynman-gauge breakdown *before* introducing BV antifields, $\Delta_{\mathrm{BV}}$, or proper-time cutoffs—showing explicit intermediate spinor/Clifford/contraction steps, addressing *"readers unfamiliar with the BV formalism"* (and adding a skip-ahead reader's note on non-axiomatic primer subsections), identifying $-\hbar\Delta_{\mathrm{BV}}S$ as the formal path-integral measure Jacobian ($\mathcal{D}\Phi$), deriving warm-up scale/QME showcases **directly by equations inside separated-point correlators ($x_i \neq x_j$) without unnecessary $\Gamma_{\mathrm{1PI}}$ detours**, identifying vanishing of the renormalized QME insertion with the Slavnov–Taylor identity, and framing QFT regularization regimes across *most ordinary QFTs*. |
| **`C3` Operational Translation of Specialist Jargon** | **30** | Every `--missing-bg` term (`antifield`, `antibracket`, `QME`, `Lagrangian submanifold`, `SDR`, `HPL`, `parametrix`, `Stückelberg--Petermann`, `operatope`, `BMHV`, `evanescent`) is translated into concrete QFT physics at/before first occurrence—explicitly naming familiar objects ($1/p^2$ ordinary scalar propagator, Feynman parameter $x = t_1/(t_1+t_2)$ as normalized Schwinger proper time, $H^0(\QBV) = \ker(-\nabla^2)$ as classical on-shell solutions, differential-order-zero $\PacZ$ as algebraic backward contraction collapsing contractible pairs to local $\delta^{(4)}$ contacts, Polchinski $\partial_L S_{\mathrm{int},\eps}[L]$ RG diagrams, and BV–RG intertwining). |
| **`C4` Worked Toy & Benchmark Examples** | **30** | Concrete worked examples (Grassmann/Gaussian toy integrals, Feynman-gauge SYM $\QLF$, separation of $Q_n$ vs.\ $s_n$ vs.\ $d_r$, $\mathcal{N}=4$ vs.\ Leigh--Strassler moduli) anchor abstract theorems. |
| **`C5` Turnkey Practitioner Recipe** | **30** | Provides an explicit step-by-step operational recipe summarizing how a physicist applies the paper's result to compute $Q_\hbar$ / $Q_n$ on any operator. |

### Category IV — Visual & Figure Usage Quality (`250 pts` · 5 Axes · Floor `200.0`)

> **High-Weight Principle:** Clear figures, visual propagator tracks, and graphical Feynman rules communicate physical mechanisms far more rapidly and transparently than walls of words or equations; Category IV therefore carries **one full quarter (`250 / 1000` pts)** of the manuscript score.

| Axis | Pts | Specific Requirement & Anti-Pattern Checked |
| :--- | :-: | :--- |
| **`D1` Unique Self-Contained Main Logic Chart** | **40** | At most **one** text-box architecture flowchart (`Figure 1.1`) in the entire paper, and `Figure 1.1` itself contains **zero** unintroduced Section 3–6 symbols (`\PacZ, \Ehol, \Ihol, \Phi_r, R_n, \text{scale-}L`). |
| **`D2` Minimal-Text Purity & True Stripped Feynman-Rule Factors in Figures** | **50** | Zero paragraph callout boxes, zero $>5$-word prose nodes inside `tikzpicture`, zero wordy subfigure banners, zero duplicated display equations, **explicit visual line-style legends** distinguishing wavy/dotted/solid/dashed/contact/Dolbeault propagators, and **true stripped Feynman-rule tensors / pole values** in Feynman-rule and loop diagrams. |
| **`D3` Comprehensive In-Situ Visual & Feynman-Diagram Coverage** | **60** | Rich vector diagram atlases ($\ge 12$ figures globally, with **every major action/gauge/calculation body section $\ge 160$ lines carrying dedicated visual figures**) illustrate both **in-situ graphical Feynman rules at each gauge** ($\QLF\to\Qstd\to\Qmid\to\Qsplit\to\dbar^*$) and every calculated loop topology (including two-loop $s_2\mathcal{O}$ anatomy, tree & 1-loop self-energy / BRST / 12-class SUSY Slavnov–Taylor diagrams, scale-anomaly $\beta$/$\gamma_{\mathcal{O}}$ graphs, composite-operator mechanisms, Wick/BV-cut rules, and 2-leg & 3-leg $V_\mu$ graphs). |
| **`D4` Geometric Proportions & Zero Distortion** | **50** | Loop circle radii $\ge 0.36\mathrm{cm}$, zero `\resizebox` text distortion, aligned panel baselines, and PNG-verified zero label/line overlaps. |
| **`D5` Strict First-Mention Figure/Table Proximity & Equation-Linked Captions** | **50** | Every figure (`fig:...`) and every table (`tab:...`) carries `\caption` and `\label`, defines visual conventions, links panels to numbered equations, and **sits immediately adjacent to its VERY FIRST `\ref{...}` mention** ($\le 38$ source lines from first mention via `[H]` or `\captionof{table/figure}`, never drifting across pages). |

---

## 3. Mandatory Automated Scoring & Visual Inspection Workflow

```bash
/Library/TeX/texbin/latexmk -pdf -interaction=nonstopmode <main.tex>
python3 /Users/libotao/.gemini/config/skills/article-write-and-score/scripts/score_article.py <main.tex> \
  --signature euclidean \
  --missing-bg bv,costello,paqft,twist,sdr,bmhv \
  --vault /Users/libotao/.gemini/antigravity/scratch/knowledge-vault
python3 /Users/libotao/.gemini/config/skills/pdf-research-paper/scripts/audit_paper_tex.py <main.tex>
```
Render modified pages with `pdftoppm -png -r 140` and inspect every figure and front-matter page visually via `read_file`.

---

## 4. Continuous Comment-Driven Skill Evolution Protocol (`评注驱动进化机制`)

Every inline PDF comment or chat critique from the user must be:
1. Abstracted to its general structural, non-defensive, custom-language, citation, or visual principle;
2. Recorded in [references/comment-evolution-log.md](references/comment-evolution-log.md);
3. Enforced in `SKILL.md` and `scripts/score_article.py` (mirrored to `/Users/libotao/.codex/skills/article-write-and-score/`).

---

## 5. Strict Reader Audit (comments C82–C86, 2026-11-29)

The 24-axis score above is necessary and insufficient: it has been tuned to by writers and passes text that still leaks detail (C82). Every release therefore also runs the article-agnostic strict audit and must reach **≥ 85 / 100** with zero provenance findings:

```bash
python3 /Users/libotao/.gemini/config/skills/article-write-and-score/scripts/strict_audit.py <main.tex> \
  --story <story.json> --math-files <foundations-chapter-stem> --skip-files <conventions-appendix-stem>
```

| Cat. | Pts | What is measured (all article-agnostic) |
| :-: | :-: | :--- |
| **L** Detail leaks | 25 | provenance, internal contrast jargon (`unmarked`, `untwisted`), combinatorial/slot/canonicalization leaks (`ordered BPS pairs`, `slot order`, `largest free index`, `normal-form network`, `LIM`), premature presuppositions before definition (`why ... are defined as they are`, `why define ... this way`), unexplained `algebraic retraction` (must clarify `(local, non-propagating)`), and process talk (C101, C103–C106); raw & `$N$`-wrapped counts of components, coordinates, species, families, monomials, ghosts; hedge clusters; parenthetical asides over 22 words; paper-defined macros or front-matter symbols used before their symbol-local defining line (C102) |
| **N** Notation economy | 20 | total count of newly coined symbols (`:=` and custom macros); ban on reducible single-letter aliases (`u := p_{1+}`, `z, \zeta`, `\Pi := \iota\pi`), symbol collisions (`s_1(t)` vs.\ loop `s_1`, `P := s_0\mathcal{O}` vs.\ propagator `P`), unused/single-use `:=` shorthands, and helper shorthands escaping local proof scope (`<= 45` lines) (C98–C100) |
| **M** Communication mode | 25 | the hierarchy *figure + equation ≫ figure ≈ equation > inline math + words ≫ words* (C83): word walls (≥ 380 prose words with no display, figure, table or formal block), inline-math soup, the fraction of figures standing next to the equation they explain and citing it (target 60%), figure coverage of long chapters |
| **S** Story | 15 | a story spec written **before** drafting from the agent materials (C86): the claims the reader must take away, each with the chapter where it must be told in the reader's language (C84, C85, C97) |
| **J** Jargon placement | 15 | formal-framework vocabulary (pAQFT, Kan complexes, homotopy transfer, effective families, prescription changes, ...) outside the designated foundations chapter and outside Background Cards |

Writing rules that the audit enforces:
1. **Definition → physical vs.\ coordinate freedom → invariant.** Define each central quantity in physical terms; separate **exact field/antifield redefinitions $\{S, F_n\}$** (pure coordinate redundancy leaving physics unchanged) from **non-exact coupling shifts $[\delta S_n] \in H^0(s_0)$** (genuine physical changes of couplings $g, W, \Wb$) (C97); write action and operator shifts directly as $\hbar^n\delta S_n$ and $\mathcal{O}_n$ without inventing ad-hoc letters $z, \zeta, \mathcal{Z}$ (C98); display the ambiguity formula; name the invariant (C84).
2. **Strict notation economy & local-only shorthands.** Never coin single-letter or wrapper shorthands for already-clear expressions (`p_1, p_2`, `\partial_{+\dot{a}}`, `\fhat`, `\iota\pi`, `\min(2t,1)`); eliminate dependent cohomology letters (`\bar{\lambda}_{\dot{a}} \simeq \frac{1}{2}\partial_{+\dot{a}}\ghc`) once identified; permit auxiliary shorthands solely inside a tight local derivation block (`<= 45` lines, used multiple times) (C99–C100).
3. **Explain forced forms where they first appear** (C85).
4. **Evidence stays with the author.** A computer check, a test suite or a numerical cross-check becomes a sentence about what is established, with no mention of how it was run (C86).
5. **Pair every mechanism figure with its equation** and put the equation number in the caption (C83).
6. **Coverage (2026-11-29 evening).** The audit reads prose inside paragraphs that also hold displays, footnotes (asides over 22 words), figure captions and formal-block titles; a count such as "eleven pure-SYM letter pairs" or "fourteen-diagram atlas" is a leak wherever it stands.
