#!/usr/bin/env python3
"""High-resolution 24-axis (1000-point) scientific article scorer + 3 mandatory
non-scored pass/fail hard gates for theoretical-physics and mathematics LaTeX papers.

Mandatory Non-Scored Hard Gates (0 pts; ALL THREE MUST PASS):
  Gate A: Bidirectional Ospero Zettelkasten Notation Sync (Z <-> Article)
  Gate B: Clean Build & Direct Affirmative Prose Gate
  Gate C: Citation Integrity & Bibliographic Completeness Gate

24 Specific Scored Axes = 1000.0 Points (Release >= 920.0/1000 and >= 80% per Category):
  Category I   (300 pts, 7 axes A1-A7): Abstract, Introduction, Obstacles & Summary of Results
  Category II  (300 pts, 7 axes B1-B7): Main Content, Tight Deductive Logic, Zero-Leak & All-Loop Diagrams
  Category III (150 pts, 5 axes C1-C5): Custom Language, Physical Variable Naming & Reader Bridging
  Category IV  (250 pts, 5 axes D1-D5): Visual & Figure Usage Quality
"""

from __future__ import annotations

import argparse
from collections import Counter
import dataclasses
import json
import pathlib
import re
import shutil
import subprocess
import sys


@dataclasses.dataclass
class GateViolation:
    gate: str
    location: str
    message: str


@dataclasses.dataclass
class AxisScore:
    code: str
    category: int
    title: str
    max_pts: float
    earned: float
    deductions: list[tuple[str, float, str]]


@dataclasses.dataclass
class LineRec:
    file: str
    lineno: int
    global_idx: int
    raw: str
    clean: str
    section: str
    in_abstract: bool
    in_intro: bool
    in_obstacles: bool
    in_overview_block: bool
    in_overview_fig: bool
    in_intro_roadmap: bool


INPUT_RE = re.compile(r"\\(?:input|include)\{([^}]+)\}")
SECTION_RE = re.compile(r"\\section\*?\{([^}]*)\}")
DEF_MARKERS = re.compile(
    r"(?::=|\\coloneqq|\\equiv|\bdenote[sd]?\b|\bdefine[sd]?\b|\bwrite\b|\bset\b|\bwhere\b|\bi\.e\.|\bnamely\b|\bmeaning\b|\bcalled\b)",
    re.IGNORECASE,
)

BG_JARGON: dict[str, list[tuple[str, re.Pattern[str]]]] = {
    "bv": [
        ("antifield", re.compile(r"\bantifield", re.IGNORECASE)),
        ("antibracket", re.compile(r"\bantibracket", re.IGNORECASE)),
        ("Quantum Master Equation / QME", re.compile(r"\b(?:Quantum Master Equation|QME)\b")),
        ("Lagrangian submanifold", re.compile(r"\bLagrangian\s+(?:submanifold|slice)\b", re.IGNORECASE)),
    ],
    "costello": [
        ("parametrix", re.compile(r"\bparametri(?:x|ces)\b", re.IGNORECASE)),
        ("Kan complex", re.compile(r"\bKan\s+complex\b")),
        ("prefactorization", re.compile(r"\bprefactorization\b", re.IGNORECASE)),
    ],
    "paqft": [
        ("Stueckelberg-Petermann", re.compile(r"St\\\"uckelberg|Stueckelberg|Stückelberg")),
        ("Bogoliubov formula/operator", re.compile(r"\bBogoliubov\b")),
        ("Master Ward Identity / AMWI", re.compile(r"\b(?:Master Ward Identity|AMWI)\b")),
    ],
    "twist": [
        ("Dolbeault", re.compile(r"\bDolbeault\b")),
        ("operatope", re.compile(r"\boperatope\b", re.IGNORECASE)),
        ("holomorphic twist", re.compile(r"\bholomorphic\s+twist\b", re.IGNORECASE)),
    ],
    "sdr": [
        ("strong deformation retraction / SDR", re.compile(r"\b(?:strong deformation retraction|SDR)\b")),
        ("homological perturbation / HPL", re.compile(r"\b(?:homological perturbation|HPL)\b", re.IGNORECASE)),
    ],
    "bmhv": [
        ("evanescent operator/breaking", re.compile(r"\bevanescent\b", re.IGNORECASE)),
        ("BMHV scheme", re.compile(r"\bBMHV\b")),
    ],
}

# Solution macros that must NEVER appear inside Introduction Obstacles (Axis A4)
OBSTACLE_SOLUTION_LEAKS: list[tuple[re.Pattern[str], str]] = [
    (re.compile(r"\\(?:QLF|Qstd|Qmid|Qsplit)\b"), "Leaked paper-specific gauge operator ('\\QLF/\\Qstd/\\Qmid/\\Qsplit') in Obstacles; use standard QFT ('\\delta_{\\mathrm{susy}}\\Psi_{\\mathrm{gf}} \\neq 0' in Lorenz-Feynman gauge)."),
    (re.compile(r"\\PacZ?\b"), "Leaked contact-propagator macro ('\\PacZ') in Obstacles before Section 4 defines it."),
    (re.compile(r"\\BPS_r\b|\bd_r\b"), "Leaked spectral-sequence symbol ('\\BPS_r' / 'd_r') in Obstacles."),
    (re.compile(r"\bdZ_I\b|St\\\"uckelberg|Stueckelberg|Stückelberg"), "Specialist pAQFT notation ('dZ_I' / 'Stueckelberg-Petermann') in Obstacles; state in plain QFT ('UV counterterms and operator mixing')."),
]

# Unintroduced Section 2-7 symbols that must NOT appear cold in Overview / Fig 1.1 / Intro Roadmap (Axes A5, A6, D1)
SEC1_UNINTRODUCED_SYMBOLS: list[tuple[re.Pattern[str], str]] = [
    (re.compile(r"scale-\$?L\b|\bfinite\s+scale\s+\$L\$", re.IGNORECASE), "Unintroduced 'scale-L' in Section 1 before Section 2 defines cutoff scale L; write 'finite infrared cutoff scale'."),
    (re.compile(r"\\(?:Wmarg|SsusyBV|SPG|Xi_L|PacZ|Pac|Ehol|Eac|Ihol)\b"), "Unintroduced body macro ('\\Wmarg/\\SsusyBV/\\SPG/\\Xi_L/\\PacZ/\\Ehol/\\Eac/\\Ihol') in Section 1; state in plain words."),
    (re.compile(r"\\(?:ff|ghc|ghb|QBV|QGF)\b|\\kappa\^\{\\cR\}|\\Psi_\\xi\b|S_\{\\mathrm\{int\}\}|\\rho_\\lambda\b"), "Unintroduced body symbol ('\\ff/\\ghc/\\ghb/\\QBV/\\QGF/\\kappa^{\\cR}/\\Psi_\\xi/S_{\\mathrm{int}}/\\rho_\\lambda') in Section 1; every symbol in front matter must be defined at first appearance or stated in plain QFT language (C102)."),
    (re.compile(r"\bH\^0\(D_0\)|\bD_0\b|\\Phi_r\b|\bd_r\b"), "Unintroduced ghost/page symbol ('D_0', '\\Phi_r', 'd_r') in Section 1."),
    (re.compile(r"\\Delta_\{\\mathrm\{can\}\}|\bJ_L\b|\\xi\^-"), "Unintroduced quantum-number/ghost symbol ('\\Delta_{\\mathrm{can}}', 'J_L', '\\xi^-') in Section 1; write 'classical scaling dimension plus spin' / 'chiral supercharge Q_-'."),
    (re.compile(r"\bR_(?:1|n)\b|Q_1\^\{\(0\)\}|Q_n\^\{\(1-n\)\}|\(\s*t\s*,\s*t'\s*\)"), "Unintroduced technical index/domain symbol ('R_1/R_n', 'Q_1^{(0)}', 'Q_n^{(1-n)}', '(t, t')') in Section 1."),
    (re.compile(r"\bsterile[- ]partner\b|\b0\.5\s*\+\s*1\b|\bhalf[- ]step\s+plus\s+two[- ]step\b", re.IGNORECASE), "Unintroduced body-specific construction slogan ('sterile-partner' / '0.5 + 1 step' / 'half-step plus two-step') in Section 1; state the physical mechanism directly (C102)."),
    (re.compile(r"\\log\s*\\(?:tfrac|frac)\{[34]\}\{[23]\}"), "Calculation micro-detail ('log(3/2)' or 'log(4/3)') in Section 1."),
]

# Non-elementary symbols permitted in Abstract / Section 1 ONLY if explicitly defined at or before their very first occurrence (C102a)
SEC1_MUST_DEFINE_AT_FIRST_USE: list[tuple[str, re.Pattern[str], re.Pattern[str]]] = [
    ("Q_-", re.compile(r"\bQ_-"), re.compile(r"supercharge\s+\$Q_-\$|Q_-\^2\s*=\s*0")),
    ("Q_\\hbar", re.compile(r"\bQ_\\hbar\b"), re.compile(r"Q_\\hbar\s*=\s*Q_0|supercharge\s+\$Q_\\hbar\$")),
    ("\\Wb(\\hbar)", re.compile(r"\\Wb\(\\hbar\)"), re.compile(r"\\Wb\(\\hbar\)\s*:=")),
    ("\\Pi_{\\mathrm{comp},\\hbar}", re.compile(r"\\Pi_\{\\mathrm\{comp\},\\hbar\}"), re.compile(r"(?:operator\s+lift|intertwining\s+map)\s+\$\\Pi_\{\\mathrm\{comp\},\\hbar\}\$\s+mapping|\\Pi_\{\\mathrm\{comp\},\\hbar\}\s*:=")),
    ("\\hat{s}^{\\mathrm{hol}}", re.compile(r"\\hat\{s\}\^\{\\mathrm\{hol\}\}"), re.compile(r"(?:holomorphic\s+quantum\s+(?:BV\s+)?differential\s+\$\\hat\{s\}\^\{\\mathrm\{hol\}\}|\\hat\{s\}\^\{\\mathrm\{hol\}\}[^=]{0,25}:=)")),
    ("\\nabla_{+\\dot{a}}", re.compile(r"\\nabla_\{\+\\dot\{a\}\}"), re.compile(r"\\nabla_\{\+\\dot\{a\}\}\s*:?=")),
    ("\\Psi_{\\mathrm{gf}}", re.compile(r"\\Psi_\{\\mathrm\{gf\}\}"), re.compile(r"gauge-fixing\s+fermion\s+\$\\Psi_\{\\mathrm\{gf\}\}\$|\\Psi_\{\\mathrm\{gf\}\}\s*:?=")),
    ("\\delta_{\\mathrm{susy}}", re.compile(r"\\delta_\{\\mathrm\{susy\}\}"), re.compile(r"supersymmetry\s+variation\s+\$\\delta_\{\\mathrm\{susy\}\}|\\delta_\{\\mathrm\{susy\}\}\s*:?=")),
    ("s_1..s_n", re.compile(r"\bs_(?:1|2|n)\b"), re.compile(r"quantum\s+loop\s+corrections\s+\$s_1|one-loop\s+(?:BV\s+)?(?:differential|variation)|s_1\\cO|s_0\s*:?=")),
]

# Custom-language anti-patterns (Axes A2, A5, C1)
CUSTOM_LANG_POLLUTION: list[tuple[re.Pattern[str], str]] = [
    (re.compile(r"\buntwisted\b|\\mathrm\{untw\}", re.IGNORECASE), "Twist-insider vocabulary pollution ('untwisted'); call it 'physical perturbative quantization' or 'physical 4D gauge theory'."),
    (re.compile(r"\bunmarked\b", re.IGNORECASE), "Internal negative-contrast graph jargon ('unmarked'); refer directly to ordinary renormalized Feynman diagrams or composite-operator diagrams (C101)."),
    (re.compile(r"\blinear(?:ly)?\s+(?:scale-\$?L\s+)?(?:field\s+)?dressing\b", re.IGNORECASE), "Confusing 'linear field dressing' phrase (misleads readers because composite operators are nonlinear); say 'shifting elementary fields by antifields to absorb quadratic Q_- terms'."),
    (re.compile(r"\bphysical\s+existence\s+requires\b", re.IGNORECASE), "Telegraphic shorthand 'physical existence requires'; write 'the existence of a physical perturbative quantization requires'."),
    (re.compile(r"\bEuclidean\s+(?:BV|QME|Batalin)\b"), "Redundant signature-jargon pollution ('Euclidean BV' / 'Euclidean QME'); once Euclidean signature is fixed, write 'BV' / 'QME' without inventing 'Euclidean BV'."),
    (re.compile(r"\bantifield[- ]independent\b", re.IGNORECASE), "Truncation-jargon pollution ('antifield-independent'); display the complete BV functional including antifield terms."),
    (re.compile(r"\bc_2\s*:=\s*g\^2\s*C_2"), "Unnecessary ad-hoc Casimir abbreviation ('c_2 := g^2 C_2'); write g^2 C_2(\\fg) explicitly."),
    (re.compile(r"A\s*\+\s*B\s*\+\s*C\s*\+\s*E"), "Opaque alphabet block notation ('A + B + C + E'); use self-explanatory physical subscripts ('Q^GF_hol + Q^GF_in + Q^GF_out + Q^GF_ac')."),
    (re.compile(r"\\mathrm\{(?:S_[1-4]|S_r|S_\{[1-4r]F\}|A_[12]|B|C|H_[123]|D_[1-4])\}"), "Opaque alphanumeric diagram label ('\\mathrm{S}_1..\\mathrm{S}_4 / \\mathrm{A}_1..\\mathrm{C} / \\mathrm{H}_1..\\mathrm{H}_3 / \\mathrm{D}_1..\\mathrm{D}_4'); name diagrams by their physical/BV meaning (e.g. '\\Gamma^{\\mathrm{std}}_{\\mathcal{O},\\psi_+}', '\\Gamma_{\\mathrm{box},\\bar{\\lambda}}')."),
    (re.compile(r"\bA_1\s*:=\s*(?:\\ii\s*\\int|\(\\bar\{\\xi\})|_{0,A_1}|_\{A_1\}|\bBRST--\$?A_1\$?"), "Opaque mixing-vertex name ('A_1'); use a self-documenting physical symbol such as 'S_{\\lambda\\ghc\'}'."),
    (re.compile(r"\b(?:primitive|gauge\s+change)\s+\$?U_1\$?"), "Undefined opaque symbol ('U_1') for gauge-change primitive; state 'gauge-homotopy coboundary' directly."),
    (re.compile(r"\\pi_\{\\mathrm\{coh\}\}\s*(?:\\!|\\big|\\Big|\\left)?\s*\(\s*\\(?:ee|mathrm\{e\})\^\{\\hbar"), "Ill-typed '\\pi_{\\mathrm{coh}}(\\mathrm{e}^{\\hbar\\partial_P}...)' on functionals; write explicit fiber evaluation '[...]_{\\Phi = \\Phi_0 \\in \\ker H}' and prove observable closure \\hat{s}\\mathcal{O} = 0 for slice independence (C133)."),
]

# Prompt / Rubric / Skill Meta-Writing Leaks that must NEVER appear in manuscript text or titles (Gate B & Axis B1)
PROMPT_RUBRIC_LEAKS: list[tuple[re.Pattern[str], str]] = [
    (re.compile(r"\bphysics[- ]first\b", re.IGNORECASE), "Prompt/rubric meta-phrase leak ('physics-first') in manuscript prose; never mention rubric or prompt rules in the article."),
    (re.compile(r"\bproblem[- ]first\b", re.IGNORECASE), "Prompt/rubric meta-phrase leak ('problem-first') in manuscript prose."),
    (re.compile(r"\bfront[- ]door\b", re.IGNORECASE), "Prompt/rubric meta-phrase leak ('front-door') in manuscript prose."),
    (re.compile(r"\bnon[- ]defensive\b", re.IGNORECASE), "Prompt/rubric meta-phrase leak ('non-defensive') in manuscript prose."),
    (re.compile(r"\bIn[- ]Situ\s+(?:Graphical|Interpolating|Background|Feynman)|\bsummarized\s+in\s+situ\b"), "Skill buzzword leak ('In-Situ ...' / 'summarized in situ'); present the rules directly without meta-labels."),
    (re.compile(r"\b(?:scoring\s+axis|hard\s+gate|rubric)\b", re.IGNORECASE), "Scoring-system meta-leak inside manuscript."),
    (re.compile(r"\bWeinberg(?:--|–|-)\s*Srednicki\b|\bWeinberg\s+connection\s+matrix\b", re.IGNORECASE), "Prompt-coined notation-system name leak ('Weinberg-Srednicki' / 'Weinberg connection matrix'); cite Appendix conventions directly without inventing named notation systems (C107)."),
    (re.compile(r"\bwithout\s+(?:invoking|resorting\s+to)\s+(?:a\s+)?1PI\b|opaque\s+point[- ]like\s+blob|(?:``|\"|')tree\s+minus\s+tree(?:''|\"|')", re.IGNORECASE), "Negative prompt-constraint echo leak ('without invoking a 1PI...' / 'opaque point-like blob' / 'tree minus tree'); never echo negative prompt instructions in prose (C113)."),
]

# Defensive writing ("防御性写作") and Detail-Leak / Code-Name Pollution detectors in Main Content (Axis B1)
DEFENSIVE_PATTERNS: list[tuple[re.Pattern[str], str]] = [
    (re.compile(r"\bobeying\s+the\s+endpoint\s+condition\b", re.IGNORECASE), "Undefined defensive condition ('obeying the endpoint condition'); name the explicit physical operators ('completed BPS letters and \\partial_{+\\dot{a}}')."),
    (re.compile(r"\bindependent\s+of\s+undifferentiated\s+\\ghc", re.IGNORECASE), "Defensive negative legalese ('independent of undifferentiated \\ghc'); state directly ('gauge-invariant composite operators built from physical fields and covariant derivatives')."),
    (re.compile(r"up\s+to\s+\$\\?\(?\\Wmarg[^$]*\$\s+modulo\s+\$\\exp"), "Stacked formalistic 'up to (...) modulo exp(...)' without plain-English explanation ('up to flavour-inequivalent marginal superpotential deformations')."),
    (re.compile(r"\\texttt\{[^}]*(?:stage\d+|\.py|\.wl|\.json)[^}]*\}|\bstage\d+\b", re.IGNORECASE), "Internal repo script/filename leak ('stage24/stage25/.py/.json'); state the mathematical result directly."),
    (re.compile(r"\b(?:GV3|GH3|LV3|GV4)\b|\\mathrm\{(?:GV3|GH3|LV3|GV4)\}"), "Internal FeynArts vertex code-name leak ('GV3/GH3/LV3/GV4'); use physical topology names ('gluon loop', 'ghost loop', 'gaugino loop', 'gluon tadpole')."),
    (re.compile(r"\b(?:716\s+(?:evaluated\s+)?(?:output\s+)?components|170\s+closed-trace)\b"), "Internal test-script array-count leak; state the mathematical scope cleanly."),
    (re.compile(r"\bright[- ]to[- ]left\b|\bleft[- ]to[- ]right\b", re.IGNORECASE), "Redundant momentum-flow micro-detail leak ('right-to-left / left-to-right'); <phi_1(-k) phi_2(k)> already specifies Fourier arguments."),
    (re.compile(r"\\mathcal\{M\}_\{\\mathrm\{deriv\}\}"), "Opaque auxiliary perturbation symbol ('\\mathcal{M}_{\\mathrm{deriv}}'); write the HPL geometric series (\\id + \\delta' h_0)^{-1} directly."),
    (re.compile(r"\\alpha\s*\(\s*t'\s*\)|splitting\s+weight\s+\$\\alpha"), "Redundant wrapper parameter leak ('\\alpha(t')' / 'splitting weight \\alpha'); express weights directly in terms of t' \\in [0, 1]."),
    (re.compile(r"\b(?:FeynArts|FormCalc|FeynCalc|QGRAF|Mathematica|SymPy|Maple|Python)\b", re.IGNORECASE), "Software/package name leak ('FeynArts/FormCalc/Mathematica/SymPy/...'); software tools are not physics methods and must be excluded from headings, captions, and calculation prose."),
    (re.compile(r"(?:S_\{\\mathrm\{int\}[^}]*\}|\\mathcal\{O\}|\(s_0\\mathcal\{O\}\))\s*\[\s*\\(?:eps|varepsilon)\s*,\s*L\s*\]"), "Symmetric '[\\eps, L]' scale bracket on action/operator; place UV regulator \\eps as subscript and physical scale L in brackets ('S_{\\mathrm{int},\\eps}[L]', '\\mathcal{O}_\\eps[L]')."),
    (re.compile(r"Before\s+evaluating\s+individual\s+triangles", re.IGNORECASE), "Premature topology leak ('Before evaluating individual triangles') ahead of deriving the general diagram calculation workflow."),
    (re.compile(r"\\xrightarrow\{\s*e_[123]\s*\}|\bcut\s+\$?e_[123]\b|\bedge\s+\$?e_[123]\b", re.IGNORECASE), "Prose edge-index momentum leak ('e_1, e_2, e_3'); label loop and external momenta directly on the Feynman diagram instead of prose."),
    (re.compile(r"\bU_1\s*V_2\s*:=|\\ghc_[12]\b|\\ff_[12]\b|\\fhat\{?\}_[12]\b|\\hat\{\\psi\}_\{\+,[12]\}"), "Internal subscript shorthand leak ('U_1 V_2', '\\ghc_1\\ghc_2', '\\ff_1\\ghc_2', '\\hat{\\psi}_{+,1}'); write explicit derivatives '(\\partial_{+\\dot{a}}U|_{x_1})(\\partial_+^{\\dot{a}}V|_{x_2})' or momentum arguments '\\ghc(u)\\ghc(v)' directly."),
    (re.compile(r"\bT_2\s*=\s*\\\{\s*r_1\s*\+\s*r_2|\\int_\{T_2\}"), "Unanchored simplex shorthand leak ('T_2 = {r_1 + r_2 <= 1}' or '\\int_{T_2}'); write '\\int_{\\substack{r_1,r_2\\ge 0\\\\r_1+r_2\\le 1}}' with explicit x_1, x_2 definitions."),
    (re.compile(r"\\Pi_1\s*\\Pi_2|P_\{\\mathrm\{ac\},0\}\^\{\(2\)\}|P_\{\\mathrm\{ac\},0,[12]\}"), "Undefined slot-projector / two-leg homotopy shorthand leak ('\\Pi_1\\Pi_2', 'P_{\\mathrm{ac},0}^{(2)}'); define two-site operators explicitly via tensor products '(\\iota\\pi \\otimes \\iota\\pi)' and 'h_{\\mathrm{ac},0}^{(2)}' beforehand."),
    (re.compile(r"40-coordinate|\\mathfrak\{gl\}_N|\\frac\{\\bar\{y\}\}\{3\}\s*\\tr\s*\\bar\{\\phi\}\^3|\\bar\{y\}\s*\\tr\s*\(\\bar\{\\Phi\}_3"), "Toy-model / special-superpotential leak ('40-coordinate \\mathfrak{gl}_N', '\\Wb = \\frac{\\bar{y}}{3}\\tr\\bar{\\phi}^3', '\\bar{y}\\tr(\\bar{\\Phi}_3[\\bar{\\Phi}_1,\\bar{\\Phi}_2])'); formulate theorems, propositions, and tables for completely general (\\fg, \\cR, W, \\Wb)."),
    (re.compile(r"\\mathcal\{B\}_\{\\mathrm\{(?:phys|hol)\}\}"), "Unnecessary undefined wrapper-notation leak ('\\mathcal{B}_{\\mathrm{phys}}' / '\\mathcal{B}_{\\mathrm{hol}}'); express results directly in standard operators s_1[X(x') Y(x'')], Q_1[X(x') Y(x'')], or <X, Y>_1."),
    (re.compile(r"\\mathbb\{Q\}\s*\(\s*\\(?:ii|mathrm\{i\}|sqrt\{2\})|\\oplus\s*\\mathbb\{Q\}\s*\("), "Algebraic number-field certificate leak ('over \\mathbb{Q}(i, \\sqrt{2}) \\oplus \\mathbb{Q}(i, \\sqrt{2})\\log(3/2)'); explain in plain physics and link companion GitHub scripts cleanly."),
    (re.compile(r"\b[uv]_\\dot\{a\}\s*:=|\\varepsilon_\+\s*\("), "Reducible momentum-alias / skew-wrapper leak ('u_{\\dot{a}} := p_{1,+\\dot{a}}', 'v_{\\dot{a}} := p_{2,+\\dot{a}}', '\\varepsilon_+(u,v)'); use p_1, p_2 and position-space \\partial_{+\\dot{a}} directly (C99)."),
    (re.compile(r"\\ff\^A\s*:=|\\rho_\{\\mathrm\{DR\}\}|=:\s*q_[01]\b|\bM_[123]\s*:=\s*\\ii"), "Reducible single-use / colliding DR wrapper ('\\ff^A := \\frac{\\ii}{2}\\fhat^A', '\\rho_{\\mathrm{DR}}', 'q_0, q_1', 'M_1..M_3'); write directly in \\fhat, p_1, p_2, and \\partial_{+\\dot{a}} (C99-C100)."),
    (re.compile(r"\\zeta_(?:n|1|L)\b|\\zeta\s*\(\\mathcal\{O\}\)|\\mathcal\{Z\}\\mathcal\{O\}|\+\s*\\hbar(?:\^n)?\s*z(?:_1)?\b"), "Ad-hoc counterterm letter leak ('z, z_1, \\zeta_n, \\zeta_L, \\mathcal{Z}\\mathcal{O}'); write natural variations \\hbar^n\\delta S_n and \\mathcal{O}_n directly (C98)."),
    (re.compile(r"\bs_[12]\(t\)\s*:=|\bP\s*:=\s*s_[04]\\mathcal\{O\}|\\mathcal\{R\}_k\(\\mathcal\{O\}\)|H_3\^\{\\mathrm\{conv\}\}|K_3\^\{\\mathrm\{sub\}\}"), "Colliding or single-use shorthand ('s_1(t), s_2(t)' colliding with loop s_1, s_2; 'P := s_0\\mathcal{O}' colliding with propagator P; '\\mathcal{R}_k(\\mathcal{O})'; 'H_3^{\\mathrm{conv}}/K_3^{\\mathrm{sub}}'); inline directly (C100)."),
    (re.compile(r"exact\s+field\s+redefinition\s+\{S,\s*F\}\s+or\s+(?:non-exact\s+)?coupling\s+(?:shift|redefinition)", re.IGNORECASE), "Lumped coordinate-vs.-physical counterterm freedom; explicitly contrast exact field/antifield redefinitions {S, F_n} (pure coordinate redundancy) against non-exact coupling shifts (genuine physical changes of g, W, \\Wb) (C97)."),
    (re.compile(r"\bunmarked\b", re.IGNORECASE), "Internal negative-contrast graph jargon ('unmarked'); refer directly to ordinary renormalized Feynman diagrams or composite-operator diagrams (C101)."),
    (re.compile(r"\bordered\s+(?:BPS|pairs?\s+of\s+BPS)|Ordered\s+(?:Pair|External\s+Slots)|\bslot\s+order\b"), "Combinatorial/slot indexing detail leak ('ordered BPS pair' / 'Ordered Pair' / 'slot order'); write 'BPS pairs' / 'External Legs' directly (C104)."),
    (re.compile(r"\blargest\s+free\s+index\b|\bnormal[- ]form\s+(?:identit|colour|network)|\bnetwork\s+by\s+network\b|cut-triangle\s+counts?|\(\d+\s+antifld\)"), "Algorithmic canonicalization or raw script graph-count leak ('largest free index', 'normal-form network', 'network by network', 'cut-triangle counts', '(8 antifld)'); state physical interaction mechanisms directly (C104)."),
    (re.compile(r"\\mathrm\{LIM\}"), "Zimmermann/script shorthand leak ('\\mathrm{LIM}'); write standard '\\lim_{\\eps\\to 0}' directly."),
    (re.compile(r"\bdefined\s+as\s+(?:they\s+are|it\s+is)\b|\bWhy\s+define\b[^?]{0,45}\bthis\s+way\b", re.IGNORECASE), "Premature epistemic presupposition leak ('defined as they are' / 'Why define ... this way?') before defining s_1, ..., s_n; explain how s_1, ..., s_n are defined and what consistency conditions they must satisfy (C106)."),
    (re.compile(r"\b(?:constant\s+)?algebraic\s+(?:retraction|backward\s+contraction|contact\s+propagator)\b", re.IGNORECASE), "Unexplained mathematical adjective 'algebraic' on retraction/contraction; clarify as 'algebraic (local, non-propagating)' (C105)."),
    (re.compile(r"(?-i:\b1PI\b|1\\mathrm\{PI\}|\\mathrm\{1PI\}|\\Gamma\^\{\([12n]\)\}|\\cdot\s*\\Gamma\b)|(?<!\\substack)\{(?-i:\s*\\Gamma\s*,\s*(?:\\Gamma|\[))|\bone[- ]particle[- ]irreducible\b"), "Leaked 1PI / effective-action '\\Gamma' language ('1PI', '\\cdot\\Gamma', '\\Gamma^{(1)}', '{\\Gamma, ...}'); formulate all Ward identities and loop extractions directly in BV correlation-function / bridgeless ('\\mathrm{irr}') graph language (C129)."),
    (re.compile(r"\bs_4\b|\bS_4\b|\bs_d\b"), "Dimension-vs.-loop subscript collision ('s_4', 'S_4', 's_d'); reserve integer subscripts n = 0, 1, 2, ... on s_n and S_n strictly for loop order (use s_0 := {S, -} and {S_d, -}_d) (C129)."),
    (re.compile(r"\\mathcal\{O\}_d\b|\\mathcal\{O\}_\{[^}]*,d\}|\\fhat\{\}_\{?d|\(s_[04]\\mathcal\{O\}\)_d"), "Meaningless dimension subscript 'd' on composite operator ('\\mathcal{O}_d', '\\fhat{}_{d,A}'); once spinor projections are fixed, write '\\mathcal{O}' and '\\fhat{}_A' directly (C129)."),
    (re.compile(r"\bE_\{\\(?:mathcal\{O\}|fhat|bar|hat|ghc)"), "Ad-hoc subtracted operator-defect symbol ('E_{\\mathcal{O}}'); define \\hat{s}\\mathcal{O} uniformly across all loop orders via {S_tot, [\\mathcal{O}]}_d - (1/\\hbar)(1/2){S_tot, S_tot}_d [\\mathcal{O}] and write {S_d, \\mathcal{O}}_d explicitly (C129)."),
    (re.compile(r"\b(?:quantum\s+)?action[- ]principle\b", re.IGNORECASE), "Misapplied 'action principle' terminology (which refers specifically to equations of motion) for BV Ward identities; use sourced BV master equation / Ward identity language directly (C129)."),
    (re.compile(r"\bat\s+zero\s+external\s+antifields\b", re.IGNORECASE), "Premature 'at zero external antifields' truncation in BV Ward theorem; keep all external fields and antifields nonzero throughout and set \\Phi^\\ddagger = \\ghc = 0 solely at the final physical Q_n readout (C129)."),
]

# Chronological Forward-Definition Leak specifications:
# (symbol_label, usage_regex, definition_locus_regex)
FORWARD_DEF_SYMBOLS: list[tuple[str, re.Pattern[str], re.Pattern[str]]] = [
    ("\\QLF", re.compile(r"\\QLF\b"), re.compile(r"\\QLF\s*:?=|gauge-fixing\s+operator\s+\$\\QLF\$")),
    ("\\Qstd", re.compile(r"\\Qstd\b"), re.compile(r"\\Qstd\s*:=")),
    ("\\Qmid", re.compile(r"\\Qmid\b"), re.compile(r"\\Qmid\s*:=")),
    ("\\Qsplit", re.compile(r"\\Qsplit\b"), re.compile(r"\\Qsplit\s*:=")),
    ("\\PacZ", re.compile(r"\\PacZ\b"), re.compile(r"\\PacZ\s*:\s*\\sE\s*\\to\s*\\sE|\\PacZ\s*:=")),
    ("\\Pac", re.compile(r"\\Pac\b"), re.compile(r"\\Pac\(\\eps,\s*L\)\s*(?:\(x,y\))?\s*:=")),
    ("\\check{K}_\\eps", re.compile(r"\\check\{K\}_\\eps\b"), re.compile(r"\\check\{K\}_\\eps\s*\(k\)\s*:=")),
    ("embedding \\iota", re.compile(r"\\iota(?:\s*:\s*\\Ehol|\s*\()"), re.compile(r"\\iota\s*:\s*\\Ehol\s*\\hookrightarrow\s*\\sE")),
    ("projection \\pi", re.compile(r"\\pi(?:\s*:\s*\\sE|\s*\()"), re.compile(r"\\pi\s*:\s*\\sE\s*\\twoheadrightarrow\s*\\Ehol")),
    ("\\pi_\\infty", re.compile(r"\\pi_\\infty\b"), re.compile(r"\\pi_\\infty\s*:=")),
    ("\\iota_\\infty", re.compile(r"\\iota_\\infty\b"), re.compile(r"\\iota_\\infty\s*:=")),
    ("P_{\\mathrm{ac},\\infty}", re.compile(r"P_\{\\mathrm\{ac\},\\infty\}"), re.compile(r"P_\{\\mathrm\{ac\},\\infty\}\s*:=")),
    ("heat-kernel limit K_0", re.compile(r"\bK_0\s*(?:\(|=)"), re.compile(r"K_0\s*:=\s*\\lim_\{t\\to\s*0")),
    ("\\Xi_L", re.compile(r"\\Xi_L\b"), re.compile(r"\\Xi_L\s*:=")),
    ("\\Ttwist", re.compile(r"\\Ttwist\b"), re.compile(r"\\Ttwist\s*:")),
    ("\\Ehol", re.compile(r"\\Ehol\b"), re.compile(r"\\Ehol\s*:=")),
    ("\\Eac", re.compile(r"\\Eac\b"), re.compile(r"\\Eac\s*:=")),
    ("\\Ihol", re.compile(r"\\Ihol\b"), re.compile(r"\\Ihol\s*:=")),
    ("\\BPS_1", re.compile(r"\\BPS_1\b"), re.compile(r"\\BPS_1\s*:?=\s*H")),
    ("\\BPS_r", re.compile(r"\\BPS_r\b"), re.compile(r"\(\\BPS_r,\s*d_r\)")),
    ("\\Wmarg", re.compile(r"\\Wmarg\b"), re.compile(r"\\Wmarg\s*:=")),
    ("\\Oloc", re.compile(r"\\Oloc\b"), re.compile(r"local\s+functionals\s+\$\\Oloc|\\Oloc\(\\sE\)\s*\\subset")),
    ("\\hat{\\psi}_+", re.compile(r"\\hat\{\\psi\}_\+"), re.compile(r"\\hat\{\\psi\}_\+\{\}\^I\s*:=")),
    ("symplectic SDR", re.compile(r"\b(?:odd-)?symplectic\s+(?:strong\s+deformation\s+retraction|SDR)\b", re.IGNORECASE), re.compile(r"Background\s+Card:.*Symplectic\s+Strong\s+Deformation\s+Retractions|uses\s+the\s+mathematical\s+notion\s+of\s+a\s+\\emph\{symplectic\s+strong\s+deformation\s+retraction\}")),
    ("chiral charge \\chi", re.compile(r"chiral\s+charge\s+\$\\chi"), re.compile(r"\\chi\s*:=")),
    ("\\SPG", re.compile(r"\\SPG\b"), re.compile(r"\\in\s*\\SPG\s+of\s+the\s+St")),
    ("h_{\\mathrm{ac},0}^{(2)}", re.compile(r"h_\{\\mathrm\{ac\},0\}\^\{\(2\)\}"), re.compile(r"h_\{\\mathrm\{ac\},0\}\^\{\(2\)\}\s*:=")),
    ("chamber R_n", re.compile(r"\bR_n\b"), re.compile(r"R_n\s*:=")),
]

# Twist / bispinor macros that must NEVER leak into universal 4D QFT primer sections before the twist action section
PRIMER_FORWARD_LEAKS: list[tuple[re.Pattern[str], str]] = [
    (re.compile(r"\\(?:Qstd|Qmid|Qsplit|PacZ|Pac|Ehol|Eac|Ihol|fpp|fhat)\b"), "Forward-leaked twist/split-gauge macro inside Section 2 primer before Section 3 defines the holomorphic twist."),
    (re.compile(r"V_\{\+\\dot\{a\}\}|\\partial_\{\+\\dot\{a\}\}|\\nabla_\{\+\\dot\{a\}\}"), "Forward-leaked bispinor '+\\dot{a}' coordinate/field inside Section 2 primer before Section 3 introduces bispinors."),
    (re.compile(r"\\mathrm\{LIM\}|\[\s*\\Delta_0[^\]]*\]\s*\\cdot\s*\\Gamma"), "Undefined action-principle shorthand ('LIM' or '[\\Delta_0]\\cdot\\Gamma') inside Section 2 primer; use established BV correlator language '<... \\Delta_0>'."),
]


def strip_comment(line: str) -> str:
    return re.sub(r"(?<!\\)%.*", "", line)


def latex_to_plain_words(tex: str) -> list[str]:
    s = re.sub(r"\\(?:cite|ref|eqref|label)\{[^}]*\}", " ", tex)
    s = re.sub(r"\$\$?[^$]*\$\$?", " MATH ", s)
    s = re.sub(r"\\[a-zA-Z]+\*?", " ", s)
    s = re.sub(r"[{}\[\]()~^_\\]", " ", s)
    s = re.sub(r"---?", " ", s)
    return [w for w in s.split() if any(ch.isalpha() for ch in w)]


def expand_project(main_tex: pathlib.Path) -> tuple[list[LineRec], list[tuple[str, int, str]]]:
    base_dir = main_tex.parent
    raw_lines: list[tuple[str, int, str]] = []

    def load_file(path: pathlib.Path) -> None:
        if not path.exists() and path.suffix == "":
            path = path.with_suffix(".tex")
        if not path.exists():
            return
        for idx, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
            clean = strip_comment(line)
            m = INPUT_RE.search(clean)
            if m and not clean.lstrip().startswith("\\newcommand"):
                sub = (base_dir / m.group(1)).resolve()
                if not sub.exists() and sub.suffix == "":
                    sub = sub.with_suffix(".tex")
                if sub.exists() and sub != path.resolve():
                    load_file(sub)
                    continue
            raw_lines.append((path.name, idx, line))

    load_file(main_tex.resolve())

    records: list[LineRec] = []
    bib_lines: list[tuple[str, int, str]] = []
    in_doc = False
    in_bib = False
    in_abstract = False
    current_sec = "Preamble"
    in_overview = False
    in_obstacles = False
    pending_obstacles = False
    in_intro_fig = False
    seen_overview_fig = False
    gidx = 0

    for fname, lno, raw in raw_lines:
        clean = strip_comment(raw)
        if r"\begin{document}" in clean:
            in_doc = True
            current_sec = "Frontmatter"
            continue
        if not in_doc:
            continue
        if r"\begin{thebibliography}" in clean:
            in_bib = True
            continue
        if r"\end{thebibliography}" in clean:
            in_bib = False
            continue
        if in_bib:
            bib_lines.append((fname, lno, clean))
            continue

        if r"\begin{abstract}" in clean:
            in_abstract = True
            continue
        if r"\end{abstract}" in clean:
            in_abstract = False
            continue

        sm = SECTION_RE.search(clean)
        if sm:
            current_sec = sm.group(1).strip()
            pending_obstacles = False
            in_obstacles = False
            in_intro_fig = False

        is_intro = current_sec.lower().startswith("introduction")
        if is_intro and re.search(r"\b(?:obstacles|challenges)\b", clean, re.IGNORECASE):
            pending_obstacles = True
        if pending_obstacles and r"\begin{enumerate}" in clean:
            in_obstacles = True
            pending_obstacles = False
        elif in_obstacles and r"\end{enumerate}" in clean:
            in_obstacles = False

        if r"\begin{summaryblock}" in clean and any(
            k in clean.lower() for k in ("overview", "principal results", "main results")
        ):
            in_overview = True
        elif r"\end{summaryblock}" in clean and in_overview:
            in_overview = False

        if is_intro and r"\begin{figure}" in clean:
            in_intro_fig = True
        elif is_intro and r"\end{figure}" in clean and in_intro_fig:
            in_intro_fig = False
            seen_overview_fig = True
            gidx += 1
            records.append(
                LineRec(fname, lno, gidx, raw, clean, current_sec, in_abstract, is_intro, False, False, True, False)
            )
            continue

        is_roadmap = is_intro and seen_overview_fig and not in_intro_fig and bool(clean.strip())

        gidx += 1
        records.append(
            LineRec(
                file=fname,
                lineno=lno,
                global_idx=gidx,
                raw=raw,
                clean=clean,
                section=current_sec,
                in_abstract=in_abstract,
                in_intro=is_intro,
                in_obstacles=in_obstacles,
                in_overview_block=in_overview,
                in_overview_fig=in_intro_fig,
                in_intro_roadmap=is_roadmap,
            )
        )
    return records, bib_lines


# ============================================================================
# Hard Non-Scored Gates A, B, C
# ============================================================================

def check_gate_a(records: list[LineRec], signature: str, vault_dir: pathlib.Path | None, profile: str = "general") -> list[GateViolation]:
    violations: list[GateViolation] = []
    has_brace_bv = any(r"\{S" in r.clean or r"\{F,\s*G\}" in r.clean for r in records)
    has_bv_context = any(re.search(r"\\ddagger|Batalin|antifield|quantum\s+master\s+equation", r.clean, re.I) for r in records)
    has_ghc = any(r"\ghc" in r.clean for r in records)

    for r in records:
        c = r.clean
        loc = f"{r.file}:{r.lineno}"
        if signature == "euclidean" and re.search(r"\\eta\^\{\\mu\\nu\}|\\eta_\{\\mu\\nu\}|p\^2\s*-\s*\\ii\s*0|\\ee\^\{\\ii\s*S", c) and "S = -\\ii S" not in c and "S_E = -\\ii S" not in c:
            violations.append(GateViolation("Gate A", loc, "Minkowski expression ('\\eta', 'p^2 - i0', or 'e^{iS/hbar}') in pure-Euclidean manuscript."))
        if signature == "euclidean" and re.search(r"\bS_E\b|S_\{E,|\\Gamma_E\b|\\mathcal\{L\}_\{E,", c):
            violations.append(GateViolation("Gate A", loc, "Redundant '_E' subscript on Euclidean action/Lagrangian/effective action; state Euclidean signature once and write S, \\mathcal{L}, \\Gamma."))
        if re.search(r"\\(?:phi|varphi|psi|lambda|ghc)\^\+", c):
            violations.append(GateViolation("Gate A", loc, "Forbidden '+' superscript antifield; use '\\ddagger'."))
        if re.search(r"\\(?:iota|pi|PacZ)(?:_\\infty)?\^\*", c):
            violations.append(GateViolation("Gate A", loc, "Forbidden dual '^*' superscript on linear map (\\iota, \\pi, \\PacZ)."))
        if (has_brace_bv or has_bv_context) and re.search(r"\(\s*S(?:_\{?(?:BV|\\mathrm\{BV\}|d|4|tot)\}?)?\s*,\s*(?:S|\\mathcal\{O\}|O|\\bar|\\lambda|\\psi|\\phi|\\mathcal\{F\}|[^)]{1,24}\\ddagger)|\b\([FX],\s*[GY]\)\s*(?::?=|\\coloneqq)\s*\\int", c):
            violations.append(GateViolation("Gate A", loc, "Parenthesis BV antibracket '(S, S)' / '(X, Y)' violates Zettelkasten convention; always use curly braces '{F, G}' (C140)."))
        if has_ghc and re.search(r"\\bar\{c\}_|\\bar\\ghc", c):
            violations.append(GateViolation("Gate A", loc, "Ghost notation drift ('\\bar{c}' instead of '\\ghc / \\ghc'')."))
        if re.search(r"\\dot\{?[12]\}?", c):
            violations.append(GateViolation("Gate A", loc, "Dotted spinor index '\\dot{1}, \\dot{2}' mixed with '\\dot{+}, \\dot{-}'."))
        if re.search(r"\\sum_(?!\{\\substack\b)", c):
            violations.append(GateViolation("Gate A", loc, "Bare '\\sum_' without '\\substack{...\\\\\\mathrm{label}}'."))
        if re.search(r"\\Omega\s*(?:\^\{[^{}]+\}\s*\{\}?_\{[^{}]+\}|_\{[^{}]+\}\s*\{\}?\^\{[^{}]+\})", c):
            violations.append(GateViolation("Gate A", loc, "Hybrid up-down indices on symplectic form '\\Omega'."))
        if re.search(r"\\(?:Lambda|Xi|psi|lambda|xi|zeta|chi)\s*'?\s*\^\s*\{?\s*(?:T|\\mathsf\{T\}|\\top)\b|\)\s*\^\s*\{?\s*(?:T|\\mathsf\{T\})\b", c):
            violations.append(GateViolation("Gate A", loc, "Forbidden spinor transpose '^T'; write explicit spinor indices (e.g. \\bar{\\lambda}^{\\alpha} := \\lambda_\\beta C^{\\beta\\alpha})."))
        if signature == "euclidean" and re.search(r"-S_\{E,\s*\\mathrm\{BV\}\}|S_\{\\mathrm\{BV\}\}\s*:?=\s*-S", c):
            violations.append(GateViolation("Gate A", loc, "Forbidden sign-flipped action '-S'; work purely in S (e^{-S/\\hbar}, s\\mathcal{O} := \\{S, \\mathcal{O}\\})."))
        if re.search(r"(?:\\QBV|Q_\{\\mathrm\{BV\}\})\s*\(\s*\\sigma\s*\)", c):
            violations.append(GateViolation("Gate A", loc, "Forbidden gauge-shifted '\\QBV(\\sigma)'; Q_BV := \\{S_free, -\\} is intrinsic and gauge-fixing independent."))
        if re.search(r"\\Sigma\s*(?:\^|_)\s*\{?(?:\\mu\\nu|MN|\\rho\\tau|\\rho\\sigma)\b", c):
            violations.append(GateViolation("Gate A", loc, "Forbidden '\\Sigma^{\\mu\\nu}' spin generator; always use S^{\\mu\\nu} := -(i/4)[\\gamma^\\mu, \\gamma^\\nu]_- (C108)."))
        if re.search(r"\\(?:bar\{)?\\?sigma\}?\s*(?:\^|_)\s*\{(?:\\mu\\nu|\\rho\\tau|\\rho\\sigma|MN|mn)\}", c):
            violations.append(GateViolation("Gate A", loc, "Forbidden two-index '\\sigma^{\\mu\\nu}' / '\\bar{\\sigma}^{\\mu\\nu}'; retain solely S^{\\mu\\nu} and its chiral/antichiral blocks (S_L^{\\mu\\nu})_a{}^b, (S_R^{\\mu\\nu})^{\\dot{a}}{}_{\\dot{b}} (C135)."))
        if re.search(r"\\delta_\{\\mathrm\{gauge\}\}\\phi\^I\s*=\s*\+\s*\\(?:ii|mathrm\{i\})\s*g|\\partial_\\mu\s*\\phi\^I\s*\+\s*\\(?:ii|mathrm\{i\})\s*g\s*V_\\mu|s_\{\\mathrm\{BRST\}\}V_\\mu(?:\{\}\^A|\^A)\s*=\s*\+?\(\\nabla_\\mu\\ghc\)", c):
            violations.append(GateViolation("Gate A", loc, "Mismatched gauge/covariant-derivative sign; pair \\nabla_\\mu = \\partial_\\mu - \\ii g V_\\mu uniformly with s_{\\mathrm{BRST}}V_\\mu{}^A = -(\\nabla_\\mu\\ghc)^A = -\\partial_\\mu\\ghc^A - g C^A{}_{BC}V_\\mu{}^B\\ghc^C and \\delta_{\\mathrm{gauge}}\\phi^I = -\\ii g\\ghc^A(t_A)^I{}_J\\phi^J (C135)."))
        if re.search(r"\\(?:min|max)\s*\(\s*(?:2\s*t|1\s*-\s*2\s*t|2\s*-\s*2\s*t)|1\s*-\s*\|\s*2\s*t\s*-\s*1\s*\|", c):
            violations.append(GateViolation("Gate A", loc, "Forbidden piecewise ramp function (min(2t,1) / max(2t-1,0) / max(1-2t,0) / 1-|2t-1|) in gauge homotopy; use sequential linear parameters (t, t', t'') in [0,1]^3 with zero piecewise functions (C136)."))
        if re.search(r"\(\s*1\s*-\s*\\sigma\s*\)\s*\(?\\nabla_\{-\s*\\dot\{[a-z]\}\}\s*\\bar\{\\lambda\}", c):
            violations.append(GateViolation("Gate A", loc, "Incorrect general-g cross-term '(1-\\sigma)\\nabla_{-\\dot{c}}\\bar{\\lambda}^{\\dot{c}}\\ghc'' in S_{gf,\\sigma}; V^{\\mu\\ddagger}=\\partial^\\mu\\ghc' gives ordinary \\partial_{-\\dot{c}}\\bar{\\lambda}^{\\dot{c}} while D^\\ddagger=-i\\sigma\\ghc' gives -\\sigma(\\nabla_{-\\dot{c}}\\bar{\\lambda}^{\\dot{c}} + i g [c,D]), leaving (1-\\sigma)(\\partial_{-\\dot{c}}\\bar{\\lambda}^{\\dot{c}A})\\ghc'_A - \\sigma g C^A{}_{BC}(V_{-\\dot{c}}{}^B\\bar{\\lambda}^{\\dot{c}C} + i\\ghc^B D^C)\\ghc'_A (C136)."))
        if re.search(r"\\mathrm\{U\}\(2\)_\{\\mathrm\{tw\}\}\text\{-equivariant\}", c):
            violations.append(GateViolation("Gate A", loc, "Overclaimed U(2)_tw-equivariance on SDR (W, Wbar or anomalies may break U(1)_R); state translation- and SU(2)_- -equivariance (C136)."))

    if profile == "n1-twist" and vault_dir is not None and vault_dir.exists():
        twist_note = vault_dir / "notes" / "22-4d-holomorphic-twist.md"
        if twist_note.exists():
            vtxt = twist_note.read_text(encoding="utf-8")
            if r"\iota_\infty^*" in vtxt or r"h_0^*" in vtxt:
                violations.append(GateViolation("Gate A (Z Sync)", twist_note.name, "Stale '\\iota_\\infty^*' or 'h_0^*' in Zettelkasten vault."))
            if r"\langle V_\mu" not in vtxt:
                violations.append(GateViolation("Gate A (Z Sync)", twist_note.name, "Propagator '<V_mu V_nu>_t' not fed back into 22-4d-holomorphic-twist.md."))
            if r"S(\varphi; \xi_0)" not in vtxt or r"S_E" in vtxt:
                violations.append(GateViolation("Gate A (Z Sync)", twist_note.name, "Default '_E'-free action 'S(\\varphi; \\xi_0)' not synced into 22-4d-holomorphic-twist.md."))
            if r"s_{\mathrm{BRST}}V_\mu{}^A = -(\nabla_\mu\ghc)^A" not in vtxt or (r"\delta_{\mathrm{gauge}}\phi^I = -\mathrm{i}g" not in vtxt and r"\delta_{\mathrm{gauge}}\phi^I = -\ii g" not in vtxt):
                violations.append(GateViolation("Gate A (Z Sync)", twist_note.name, "Standard gauge pairing 's_BRST V_mu^A = -(nabla_mu c)^A, delta_gauge phi^I = -i g c^A (t_A)^I_J phi^J' not synced into 22-4d-holomorphic-twist.md (C135)."))
            if r"\sigma^{\mu\nu}" in vtxt or r"\bar{\sigma}^{\mu\nu}" in vtxt:
                violations.append(GateViolation("Gate A (Z Sync)", twist_note.name, "Stale '\\sigma^{\\mu\\nu}' in 22-4d-holomorphic-twist.md; use S_L^{\\mu\\nu}, S_R^{\\mu\\nu} (C135)."))
            if r"\max(1 - 2t, 0)" in vtxt or r"\min(2t, 1)" in vtxt:
                violations.append(GateViolation("Gate A (Z Sync)", twist_note.name, "Stale piecewise ramp '\\max(1-2t,0)' in 22-4d-holomorphic-twist.md; use linear (t, t', t'') homotopies (C136)."))
        spin_note = vault_dir / "notes" / "20-spinors-twists.md"
        if spin_note.exists():
            stxt = spin_note.read_text(encoding="utf-8")
            if "Weinberg–Srednicki" in stxt or "Weinberg--Srednicki" in stxt:
                violations.append(GateViolation("Gate A (Z Sync)", spin_note.name, "Stale 'Weinberg-Srednicki' label in 20-spinors-twists.md (C107)."))
            if r"\sigma^{\mu\nu}" in stxt or r"\bar{\sigma}^{\mu\nu}" in stxt:
                violations.append(GateViolation("Gate A (Z Sync)", spin_note.name, "Stale '\\sigma^{\\mu\\nu}' in 20-spinors-twists.md; use S_L^{\\mu\\nu}, S_R^{\\mu\\nu} (C135)."))
    return violations


def check_gate_b(main_tex: pathlib.Path, records: list[LineRec]) -> list[GateViolation]:
    violations: list[GateViolation] = []
    prose_checks = [
        ("word 'only'", re.compile(r"\bonly\b", re.IGNORECASE)),
        ("phrase 'does not'", re.compile(r"\bdoes\s+not\b", re.IGNORECASE)),
        ("phrase 'do not'", re.compile(r"\bdo\s+not\b", re.IGNORECASE)),
        ("phrase 'proportional to'", re.compile(r"\bproportional\s+to\b", re.IGNORECASE)),
        ("command \\sim", re.compile(r"\\sim(?![a-zA-Z])")),
        ("command \\approx", re.compile(r"\\approx(?![a-zA-Z])")),
        ("command \\propto", re.compile(r"\\propto(?![a-zA-Z])")),
        ("Markdown '**'", re.compile(r"\*\*")),
    ]
    for r in records:
        for label, pat in prose_checks:
            if pat.search(r.clean):
                violations.append(GateViolation("Gate B", f"{r.file}:{r.lineno}", f"Prose hygiene violation: {label}."))
        for pat, msg in PROMPT_RUBRIC_LEAKS:
            if pat.search(r.clean):
                violations.append(GateViolation("Gate B (Prompt Leak)", f"{r.file}:{r.lineno}", msg))

    log_path = main_tex.with_suffix(".log")
    if not log_path.exists():
        violations.append(GateViolation("Gate B", log_path.name, "Missing .log file; compile with latexmk -pdf before scoring."))
    else:
        log = log_path.read_text(encoding="utf-8", errors="replace")
        for m in re.finditer(r"^! .*", log, re.MULTILINE):
            violations.append(GateViolation("Gate B", log_path.name, f"LaTeX error: {m.group(0)}"))
        for m in re.finditer(r"Overfull \\[hv]box[^\n]*", log):
            violations.append(GateViolation("Gate B", log_path.name, f"Layout overflow: {m.group(0)}"))
        for m in re.finditer(r"LaTeX Warning: (?:Reference|Citation|There were undefined references|Label\(s\) may have changed)[^\n]*", log):
            violations.append(GateViolation("Gate B", log_path.name, f"Cross-reference warning: {m.group(0)}"))
        for m in re.finditer(r"Missing character: There is no [^\n]*", log):
            violations.append(GateViolation("Gate B", log_path.name, f"Missing font glyph: {m.group(0)}"))

    pdftotext_bin = shutil.which("pdftotext")
    if pdftotext_bin:
        seen_figs: set[pathlib.Path] = set()
        inc_re = re.compile(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}")
        for r in records:
            for m in inc_re.finditer(r.clean):
                fpath = (main_tex.parent / m.group(1)).resolve()
                if fpath.suffix == "":
                    fpath = fpath.with_suffix(".pdf")
                if fpath.suffix.lower() == ".pdf" and fpath.exists() and fpath not in seen_figs:
                    seen_figs.add(fpath)
                    proc = subprocess.run([pdftotext_bin, str(fpath), "-"], capture_output=True, text=True, check=False)
                    pua = sorted({f"U+{ord(ch):04X}" for ch in proc.stdout if 0xE000 <= ord(ch) <= 0xF8FF})
                    if pua:
                        violations.append(
                            GateViolation(
                                "Gate B (PUA Glyph)",
                                fpath.name,
                                f"External PDF figure embeds Private-Use-Area glyph(s) {', '.join(pua[:6])}; use standard STIX Unicode or native LaTeX/TikZ.",
                            )
                        )
    return violations


def check_gate_c(main_tex: pathlib.Path, records: list[LineRec], bib_lines: list[tuple[str, int, str]]) -> list[GateViolation]:
    violations: list[GateViolation] = []
    bib_keys: list[str] = []
    bib_entries: list[tuple[str, str, str]] = []
    cur_key, cur_loc, cur_buf = "", "", []

    for fname, lno, clean in bib_lines:
        m = re.match(r"\s*\\bibitem(?:\[[^\]]*\])?\{([^}]+)\}(.*)", clean)
        if m:
            if cur_key:
                bib_entries.append((cur_key, cur_loc, " ".join(cur_buf)))
            cur_key, cur_loc, cur_buf = m.group(1).strip(), f"{fname}:{lno}", [m.group(2).strip()]
            bib_keys.append(cur_key)
        elif cur_key and clean.strip():
            cur_buf.append(clean.strip())
    if cur_key:
        bib_entries.append((cur_key, cur_loc, " ".join(cur_buf)))

    if not bib_keys:
        violations.append(GateViolation("Gate C", main_tex.name, "No bibliography entries found ('\\bibitem')."))
        return violations

    for k, cnt in Counter(bib_keys).items():
        if cnt > 1:
            violations.append(GateViolation("Gate C", main_tex.name, f"Duplicate '\\bibitem{{{k}}}' ({cnt}x)."))

    cited_keys: set[str] = set()
    cite_re = re.compile(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}")
    for r in records:
        c, loc = r.clean, f"{r.file}:{r.lineno}"
        if r"[?]" in c or re.search(r"\\cite(?:\[[^\]]*\])?\{\s*\}", c):
            violations.append(GateViolation("Gate C", loc, "Empty or placeholder citation ('\\cite{}' or '[?]')."))
        for m in cite_re.finditer(c):
            if m.start() > 0:
                prev = c[:m.start()]
                if not prev.endswith(("~", "{", "(")) and not re.search(r",\s+$", prev):
                    violations.append(GateViolation("Gate C", loc, f"Untied citation '{m.group(0)}'; use '~\\cite{{...}}'."))
            for raw_k in m.group(1).split(","):
                if raw_k.strip():
                    cited_keys.add(raw_k.strip())

    for _, _, bbody in bib_entries:
        for m in cite_re.finditer(bbody):
            for raw_k in m.group(1).split(","):
                if raw_k.strip():
                    cited_keys.add(raw_k.strip())

    bib_set = set(bib_keys)
    for mk in sorted(cited_keys - bib_set):
        violations.append(GateViolation("Gate C", main_tex.name, f"Undefined citation key '\\cite{{{mk}}}'."))
    for uk in sorted(bib_set - cited_keys):
        violations.append(GateViolation("Gate C", main_tex.name, f"Uncited orphan '\\bibitem{{{uk}}}'."))
    for key, loc, body in bib_entries:
        if r"\emph{" not in body and r"\textit{" not in body:
            violations.append(GateViolation("Gate C", loc, f"Entry '{key}' missing italicized title ('\\emph{{...}}')."))
        if not re.search(r"\b(?:19|20)\d{2}\b|arXiv:", body):
            violations.append(GateViolation("Gate C", loc, f"Entry '{key}' missing publication year or 'arXiv:' ID."))
    # Standard arXiv bibliography naming & in-body citation requirement (C140)
    body_recs = [r for r in records if not any(k in r.section.lower() for k in ("acknowledg", "source", "reference"))]
    body_cites = sum(len(cite_re.findall(r.clean)) for r in body_recs)
    if len(body_recs) >= 180 and body_cites == 0:
        violations.append(GateViolation("Gate C", main_tex.name, "Zero in-body citations across the entire main text (all citations isolated in Acknowledgments); cite prior literature where methods and results enter (C140)."))
    return violations


def check_gate_f_arxiv(main_tex: pathlib.Path, records: list[LineRec], preamble_text: str) -> list[GateViolation]:
    """Gate F: arXiv-submittable publication typography, equation numbering & anti-brochure check (C140)."""
    violations: list[GateViolation] = []
    pre_only = preamble_text.split(r"\begin{document}", 1)[0]
    pre_clean_lines = [strip_comment(ln) for ln in pre_only.splitlines()]
    pre_clean = "\n".join(pre_clean_lines)

    # 1. Standard arXiv title + author block required
    has_title = bool(re.search(r"\\title\s*(?:\[[^\]]*\])?\{", preamble_text))
    has_author = bool(re.search(r"\\author\s*(?:\[[^\]]*\])?\{", preamble_text))
    if not has_title or not has_author:
        violations.append(GateViolation("Gate F (arXiv Format)", main_tex.name, "Missing standard arXiv \\title{...} and \\author{...} frontmatter (authorless brochure layout forbidden; C140)."))

    # 2. Ban non-arXiv magazine/brochure colored headings, colored page numbers, colored headers/subtitles
    neutral_colors = {"black", "darkgray", "gray", "grey", "white"}
    color_in_chrome_re = re.compile(
        r"\\(?:titleformat|sectionfont|subsectionfont|subsubsectionfont|allsectionsfont|fancyhead|fancyfoot)\b[^\n]*\\(?:text)?color\{([^}]+)\}"
        r"|\\(?:text)?color\{([^}]+)\}\s*\{?\s*\\thepage\b"
    )
    for idx_l, cln in enumerate(pre_clean_lines, start=1):
        for m in color_in_chrome_re.finditer(cln):
            cname = (m.group(1) or m.group(2) or "").strip()
            base_c = cname.split("!")[0].strip().lower()
            if base_c and base_c not in neutral_colors:
                violations.append(GateViolation("Gate F (arXiv Format)", f"{main_tex.name}:{idx_l}", f"Non-arXiv colored chrome/heading/page-number ('{cname}'); arXiv papers must use black headings, black page numbers, and neutral monochrome typography (C140)."))

    # Ban chromatic green/teal/red/cyan/orange/emerald heading or proof-box styling
    fancy_color_re = re.compile(r"\b(?:teal|green|pinegreen|forest|emerald|olive|cyan|crimson|brickred|red|orange|magenta|purple|accent|brand|subheadcolor|headcolor)\b", re.I)
    for idx_l, cln in enumerate(pre_clean_lines, start=1):
        if re.search(r"\\(?:titleformat|fancyhead|fancyfoot|newcommand\s*\{\\(?:subhead|topic|minisec|parhead|blockhead|runin|subtitle))", cln, re.I) and (r"\color" in cln or r"\textcolor" in cln or fancy_color_re.search(cln)):
            violations.append(GateViolation("Gate F (arXiv Format)", f"{main_tex.name}:{idx_l}", f"Magazine/brochure colored heading or running-header definition in preamble ('{cln.strip()[:72]}'); use standard monochrome arXiv headings (C140)."))
        if re.search(r"background\s+rectangle/\.style\s*=\s*\{[^}]*fill\s*=|show\s+background\s+rectangle", cln, re.I):
            violations.append(GateViolation("Gate F (arXiv Format)", f"{main_tex.name}:{idx_l}", "Tinted TikZ figure background slab ('background rectangle'); arXiv figures must sit cleanly on a pure white page background (C140)."))

    # Check proof tcolorbox for garish brochure colors (allow neutral monochrome AND dignified low-saturation slate-navy helper boxes, C141)
    dignified_box_colors = neutral_colors | {
        "slate", "slatenavy", "slatehead", "slatebg", "navy", "navyblue",
        "midnightblue", "steelblue", "bluegray", "propblue", "thmblue",
        "thmframe", "thmbg", "proofbar", "proofbg", "proofframe",
    }
    m_proof_box = re.search(r"\\(?:tcolorboxenvironment\{proof\}|newtcolorbox\{proof)\s*\{([^}]*(?:\{[^}]*\}[^}]*)*)\}", pre_clean, re.S)
    if m_proof_box:
        pbox_opts = m_proof_box.group(1)
        for mcol in re.finditer(r"col(?:back|frame|title)\s*=\s*([A-Za-z0-9!_]+)", pbox_opts):
            cbase = mcol.group(1).split("!")[0].lower()
            if cbase not in dignified_box_colors:
                violations.append(GateViolation("Gate F (arXiv Format)", main_tex.name, f"Garish brochure-colored proof box ('{mcol.group(0)}'); use standard amsthm proof, neutral black/gray, or subtle slate-navy framing (C140/C141)."))

    # Ban renaming References to Sources
    if re.search(r"\\renewcommand\{\\(?:refname|bibname)\}\{Sources\}|\\section\*?\{Sources\}", preamble_text):
        violations.append(GateViolation("Gate F (arXiv Format)", main_tex.name, "Non-standard bibliography heading 'Sources'; arXiv papers must use standard 'References' (C140)."))

    # 3. Body checks: colored inline fake headings, tinted TikZ slabs, workspace leaks, equation numbering, formal structure
    body_recs = [r for r in records if r.section not in ("Preamble", "Frontmatter")]
    num_eq_envs = 0
    unnum_eq_envs = 0
    in_num_align = False
    colored_mini_heads = 0
    unnum_subsecs = 0
    for r in body_recs:
        c = r.clean
        loc = f"{r.file}:{r.lineno}"
        if re.search(r"\\begin\{(?:equation|align|gather|multline|flalign|alignat)\}", c):
            if r"\nonumber" not in c and r"\notag" not in c:
                num_eq_envs += 1
            in_num_align = True
        elif re.search(r"\\end\{(?:equation|align|gather|multline|flalign|alignat)\}", c):
            in_num_align = False
        elif in_num_align and r"\\" in c and r"\nonumber" not in c and r"\notag" not in c:
            num_eq_envs += 1
        if re.search(r"\\begin\{(?:equation|align|gather|multline|flalign|alignat)\*\}|\\\[", c):
            unnum_eq_envs += 1
        if re.search(r"show\s+background\s+rectangle|background\s+rectangle/\.style\s*=\s*\{[^}]*fill", c, re.I):
            violations.append(GateViolation("Gate F (arXiv Format)", loc, "Tinted background slab behind TikZ figure; use pure white background for arXiv submission (C140)."))
        if re.search(r"^\s*\\noindent\s*(?:\\textcolor\{[^}]+\}\s*\{\s*\\textbf|\{\s*\\color\{[^}]+\}\s*\\bfseries)", c):
            colored_mini_heads += 1
        if re.search(r"^\s*\\(?:subhead|topic|minisec|parhead|blockhead|subsection\*)\{", c) and not any(k in c.lower() for k in ("acknowledg", "reference")):
            unnum_subsecs += 1
        if re.search(r"\bAntigravity\s+notation\b|\bComponent\s+dictionary,\s*chapter\s+\d+|\bchapter\s+\d+,\s*line\s+\d+", c, re.I):
            violations.append(GateViolation("Gate F (arXiv Format)", loc, "Internal workspace/note reference leaked into paper text or footer ('Antigravity notation / chapter X, line Y') (C140)."))

    if colored_mini_heads > 0:
        violations.append(GateViolation("Gate F (arXiv Format)", main_tex.name, f"Found {colored_mini_heads} colored unnumbered inline mini-headings; use standard black numbered \\subsection / \\subsubsection (C140)."))
    if unnum_subsecs > 4:
        violations.append(GateViolation("Gate F (arXiv Format)", main_tex.name, f"Found {unnum_subsecs} unnumbered/custom mini-headings bypassing standard arXiv sectioning; use numbered \\subsection / \\subsubsection (C140)."))

    total_disp = num_eq_envs + unnum_eq_envs
    if len(body_recs) >= 200:
        if num_eq_envs < 10:
            violations.append(GateViolation("Gate F (arXiv Format)", main_tex.name, f"Only {num_eq_envs} numbered equations in a {len(body_recs)}-line paper (minimum >= 10); arXiv papers must number key equations with \\numberwithin{{equation}}{{section}} and cite via \\eqref (C140)."))
        elif total_disp > 0 and (unnum_eq_envs / total_disp) > 0.65:
            violations.append(GateViolation("Gate F (arXiv Format)", main_tex.name, f"{unnum_eq_envs}/{total_disp} ({100*unnum_eq_envs/total_disp:.0f}%) display equations are unnumbered (> 65% max); number key display equations (C140)."))

    n_formal_claims = sum(1 for r in body_recs if re.search(r"\\begin\{(?:theorem|proposition|lemma|corollary)\}", r.clean))
    if len(body_recs) >= 300 and n_formal_claims <= 1 and (unnum_subsecs + colored_mini_heads) >= 8:
        violations.append(GateViolation("Gate F (arXiv Format)", main_tex.name, f"Telegraphic brochure skeleton: only {n_formal_claims} formal theorem/proposition vs. {unnum_subsecs + colored_mini_heads} unnumbered mini-headings in {len(body_recs)} lines (C140)."))

    return violations


def mk_axis(code: str, cat: int, title: str, max_pts: float, deds: list[tuple[str, float, str]], scale: float = 10.0) -> AxisScore:
    scaled_max = round(max_pts * scale, 2)
    scaled_deds = [(loc, round(p * scale, 2), msg) for loc, p, msg in deds]
    tot_ded = min(scaled_max, sum(p for _, p, _ in scaled_deds))
    return AxisScore(code, cat, title, scaled_max, round(scaled_max - tot_ded, 2), scaled_deds)


# ============================================================================
# 24 Specific Scored Axes (Categories I, II, III, IV)
# ============================================================================

PRIMER_FILES: set[str] = {"sec2_primer.tex"}


def evaluate_24_axes(records: list[LineRec], missing_bg: list[str], preamble_text: str = "", profile: str = "general") -> list[AxisScore]:
    out: list[AxisScore] = []
    full_text = "\n".join(r.clean for r in records)

    # ---- CATEGORY I (30 pts: A1..A7) ----
    abs_recs = [r for r in records if r.in_abstract]
    d_a1: list[tuple[str, float, str]] = []
    d_a2: list[tuple[str, float, str]] = []
    if not abs_recs:
        d_a1.append(("Abstract", 4.0, "Missing Abstract."))
        d_a2.append(("Abstract", 4.0, "Missing Abstract."))
    else:
        aloc = f"{abs_recs[0].file}:{abs_recs[0].lineno}"
        alines = [r.clean.strip() for r in abs_recs if r.clean.strip() != r"\noindent"]
        aparas = [p.strip() for p in "\n".join(alines).split("\n\n") if p.strip()]
        atext = " ".join(alines)
        n_words = len([w for w in latex_to_plain_words(atext) if w != "MATH"])
        sclean = re.sub(r"\b(?:cf|e\.g|i\.e|vs|al)\.", "", atext)
        n_sents = len([s for s in re.split(r"\.(?:\s+|$)", sclean.strip()) if s.strip()])
        if n_words > 220:
            d_a1.append((aloc, 4.0, f"Abstract far too long ({n_words} words > 175 max)."))
        elif n_words > 175:
            d_a1.append((aloc, 2.5, f"Abstract exceeds 175-word budget ({n_words} words)."))
        elif n_words < 60:
            d_a1.append((aloc, 2.0, f"Abstract too telegraphic ({n_words} words)."))
        if len(aparas) > 1:
            d_a1.append((aloc, 1.5, f"Abstract spans {len(aparas)} paragraphs; use 1 compact paragraph."))
        if n_sents > 6:
            d_a1.append((aloc, 1.5, f"Abstract has {n_sents} sentences (target 3-5)."))

        if re.search(r"FeynArts|Mathematica|SymPy|\(\s*t\s*,\s*t'\s*\)|\\texttt\{", atext, re.I):
            d_a2.append((aloc, 2.5, "Abstract cites software/files or auxiliary parameter tuple '(t, t')'."))
        for pat, msg in CUSTOM_LANG_POLLUTION:
            if pat.search(atext):
                d_a2.append((aloc, 2.5, msg))
        if "Feynman diagram" not in atext and "diagram" not in atext.lower():
            d_a2.append((aloc, 2.0, "Abstract omits fundamental Feynman-diagram level demonstration."))
    out.append(mk_axis("A1", 1, "Abstract Brevity & Single-Paragraph Structure", 4.0, d_a1))
    out.append(mk_axis("A2", 1, "Abstract Physical Essence vs. Clutter", 4.0, d_a2))

    # A3: Intro Opening & Mechanism Generality
    d_a3: list[tuple[str, float, str]] = []
    intro_recs = [r for r in records if r.in_intro]
    intro_open = " ".join(r.clean for r in intro_recs[:8])
    if "radial quantization" in intro_open and "superconformal" not in intro_open.lower() and "scft" not in intro_open.lower():
        d_a3.append(("sec1_intro:3", 2.5, "Radial quantization attributed narrowly without naming general SCFTs ('in superconformal field theories such as...')."))
    if re.search(r"\banomalous\s+terms\s+lift\s+unprotected\b", intro_open):
        d_a3.append(("sec1_intro:3", 1.5, "Over-sweeping 'lift unprotected classes'; write 'can lift some unprotected classical classes'."))
    out.append(mk_axis("A3", 1, "Intro Opening & Mechanism Generality", 4.0, d_a3))

    # A4: Pre-Existing-QFT Obstacle Framing
    d_a4: list[tuple[str, float, str]] = []
    obs_recs = [r for r in records if r.in_obstacles]
    if profile == "n1-twist" and not obs_recs:
        d_a4.append(("Section 1", 3.0, "No structured Obstacles enumeration found in Introduction."))
    for r in obs_recs:
        for pat, msg in OBSTACLE_SOLUTION_LEAKS:
            if pat.search(r.clean):
                d_a4.append((f"{r.file}:{r.lineno}", 2.5, msg))
        if re.search(r"\bin\s+covariant\s+gauge\b", r.clean) and "Lorenz" not in r.clean and "Feynman" not in r.clean:
            d_a4.append((f"{r.file}:{r.lineno}", 1.5, "Vague 'in covariant gauge' in Obstacles without naming e.g. Lorenz-Feynman gauge (\\partial^\\mu V_\\mu = 0)."))
    out.append(mk_axis("A4", 1, "Pre-Existing-QFT Obstacle Framing", 6.0, d_a4))

    # A5: Summary of Principal Results Self-Containment
    d_a5: list[tuple[str, float, str]] = []
    ov_recs = [r for r in records if r.in_overview_block]
    if profile == "n1-twist" and not ov_recs:
        d_a5.append(("Section 1", 5.0, "Missing Overview of Principal Results summaryblock in Section 1."))
    for r in ov_recs:
        for pat, msg in SEC1_UNINTRODUCED_SYMBOLS:
            for m in pat.finditer(r.clean):
                if not re.match(r"^\s*:=", r.clean[m.end():]):
                    d_a5.append((f"{r.file}:{r.lineno}", 2.0, msg))
                    break
        for pat, msg in CUSTOM_LANG_POLLUTION:
            if pat.search(r.clean):
                d_a5.append((f"{r.file}:{r.lineno}", 2.5, msg))

    # Unconditional First-Appearance Definition Check across Abstract + Section 1 (C102a)
    front_recs = abs_recs + [r for r in records if r.in_intro]
    for sym_lbl, use_re, def_re in SEC1_MUST_DEFINE_AT_FIRST_USE:
        first_u = next((r for r in front_recs if use_re.search(r.clean)), None)
        if first_u is None:
            continue
        first_d = next((r for r in front_recs if def_re.search(r.clean)), None)
        if first_d is None or first_d.global_idx > first_u.global_idx:
            target_d = d_a2 if first_u.in_abstract else d_a5
            target_d.append(
                (
                    f"{first_u.file}:{first_u.lineno}",
                    2.0,
                    f"Front-matter symbol '{sym_lbl}' used at first appearance without an explicit definition at or before that point (C102).",
                )
            )
    for r in abs_recs:
        for pat, msg in SEC1_UNINTRODUCED_SYMBOLS:
            if pat.search(r.clean):
                d_a2.append((f"{r.file}:{r.lineno}", 2.0, f"In Abstract: {msg}"))
    out.append(mk_axis("A5", 1, "Summary of Principal Results Self-Containment", 5.0, d_a5))

    # A6: Section-by-Section Roadmap Clarity
    d_a6: list[tuple[str, float, str]] = []
    rm_recs = [r for r in records if r.in_intro_roadmap]
    if not rm_recs:
        d_a6.append(("Section 1", 2.5, "Missing section-by-section roadmap at end of Introduction."))
    for r in rm_recs:
        for pat, msg in SEC1_UNINTRODUCED_SYMBOLS:
            if profile != "n1-twist" and "log(3/2)" in msg:
                continue
            if pat.search(r.clean):
                d_a6.append((f"{r.file}:{r.lineno}", 1.5, f"In Section 1 roadmap: {msg}"))
        for pat, msg in CUSTOM_LANG_POLLUTION:
            if pat.search(r.clean):
                d_a6.append((f"{r.file}:{r.lineno}", 2.0, f"In Section 1 roadmap: {msg}"))
    out.append(mk_axis("A6", 1, "Section-by-Section Roadmap Clarity", 4.0, d_a6))

    # A7: Pedagogical Tone & Genesis Framing (without forcing any rubric buzzword)
    d_a7: list[tuple[str, float, str]] = []
    has_ack = any("acknowledg" in r.section.lower() for r in records)
    if not has_ack:
        d_a7.append(("Acknowledgments", 1.5, "Missing Acknowledgments / genesis & audience framing."))
    if not re.search(r"readers\s+unfamiliar|already\s+familiar.*skip|self-contained", full_text, re.I):
        d_a7.append(("Global", 1.5, "Missing reader-guidance signposting (e.g., skip-ahead note for specialists / framing for non-specialist readers)."))
    out.append(mk_axis("A7", 1, "Audience Framing & Reader Signposting", 3.0, d_a7))

    # ---- CATEGORY II (30 pts: B1..B7) ----
    # B1: Zero-Leak Discipline (Prompt/Rubric Leaks, Chronological Forward-Definition Leaks, Cold Parameters, Detail Leaks)
    d_b1: list[tuple[str, float, str]] = []
    for r in records:
        for pat, msg in PROMPT_RUBRIC_LEAKS:
            if pat.search(r.clean):
                d_b1.append((f"{r.file}:{r.lineno}", 2.5, msg))
        for pat, msg in DEFENSIVE_PATTERNS:
            if pat.search(r.clean):
                d_b1.append((f"{r.file}:{r.lineno}", 2.0, msg))
        if r.file in PRIMER_FILES:
            for pat, msg in PRIMER_FORWARD_LEAKS:
                if pat.search(r.clean):
                    d_b1.append((f"{r.file}:{r.lineno}", 2.0, msg))
        else:
            if re.search(r"\bdilat(?:ion|ation|on)s?\b|\\rho_\\lambda\b|\\(?:eqref|ref)\{(?:eq:dil-|lem:dilat)[^}]*\}", r.clean, re.IGNORECASE):
                d_b1.append(
                    (
                        f"{r.file}:{r.lineno}",
                        2.5,
                        "Pedagogical analogy scope bleed ('dilatation / scale dilation / eq:dil- / \\rho_\\lambda' outside §2.2 primer): classical scale/dilatation breaking in §2.2 is a standalone DR warm-up analogy unrelated to supersymmetry; formulate RG flow directly via physical subtraction scale \\mu -> \\lambda\\mu (C102).",
                    )
                )

    # Chronological Forward-Definition Leak Detector across the entire manuscript:
    # Identify section-opening roadmap blocks (before first \subsection of each section) that carry explicit (§\ref{...}) pointers
    roadmap_allowed_gidxs: set[int] = set()
    cur_sec_open: list[LineRec] = []
    in_so = False
    for r in records:
        cl = r.clean.lstrip()
        if SECTION_RE.search(cl):
            cur_sec_open = [r]
            in_so = True
        elif in_so:
            if cl.startswith("\\subsection"):
                joined_so = "\n".join(x.clean for x in cur_sec_open)
                if r"\ref{subsec:" in joined_so or r"§\ref{" in joined_so:
                    for x in cur_sec_open:
                        roadmap_allowed_gidxs.add(x.global_idx)
                cur_sec_open = []
                in_so = False
            else:
                cur_sec_open.append(r)

    for sym_name, use_re, def_re in FORWARD_DEF_SYMBOLS:
        def_rec = next((r for r in records if def_re.search(r.clean)), None)
        if def_rec is None:
            continue
        for r in records:
            if r.global_idx >= def_rec.global_idx:
                break
            if r.global_idx in roadmap_allowed_gidxs:
                continue
            if use_re.search(r.clean) and not re.search(r"defined\s+in\s+(?:Theorem|Proposition|Lemma|Section)~\\ref", r.clean):
                d_b1.append(
                    (
                        f"{r.file}:{r.lineno}",
                        2.0,
                        f"Forward-definition leak: '{sym_name}' used before its definition at {def_rec.file}:{def_rec.lineno}.",
                    )
                )
                break

    # Check section openings (before first \subsection) for cold '(t, t')' without homotopy/transport explanation
    sec_open_buf: list[LineRec] = []
    in_sec_open = False
    for r in records:
        cl = r.clean.lstrip()
        if SECTION_RE.search(cl):
            if sec_open_buf:
                stxt = " ".join(x.clean for x in sec_open_buf)
                if re.search(r"\(\s*t\s*,\s*t'\s*\)", stxt) and not re.search(
                    r"\b(?:homotopy|transport\s+parameter|interpolat|deform|contract)", stxt, re.I
                ):
                    d_b1.append((f"{sec_open_buf[0].file}:{sec_open_buf[0].lineno}", 2.0, "Cold '(t, t')' parameter tuple in section opening without defining each homotopy/transport parameter."))
            sec_open_buf = [r]
            in_sec_open = True
        elif in_sec_open:
            if cl.startswith("\\subsection"):
                stxt = " ".join(x.clean for x in sec_open_buf)
                if re.search(r"\(\s*t\s*,\s*t'\s*\)", stxt) and not re.search(
                    r"\b(?:homotopy|transport\s+parameter|interpolat|deform|contract)", stxt, re.I
                ):
                    d_b1.append((f"{sec_open_buf[0].file}:{sec_open_buf[0].lineno}", 2.0, "Cold '(t, t')' parameter tuple in section opening without defining each homotopy/transport parameter."))
                sec_open_buf = []
                in_sec_open = False
            else:
                sec_open_buf.append(r)
    tree_def_idx = next((r.global_idx for r in records if r"\dP{P}^{\mathrm{tree}}(F, G)" in r.clean or r"\partial_P^{\mathrm{tree}}(F, G)" in r.clean), None)
    polchinski_idx = next((r.global_idx for r in records if r"\label{eq:primer-polchinski-rg}" in r.clean), None)
    if polchinski_idx is not None and (tree_def_idx is None or tree_def_idx > polchinski_idx):
        d_b1.append(("Costello Primer", 1.5, "Bilinear tree-sewing bracket \\partial_{\\dot{P}_L}^{\\mathrm{tree}}(F, G) used in Polchinski RG equation without prior explicit functional-derivative definition (C134)."))
    out.append(mk_axis("B1", 2, "Zero-Leak Discipline (Forward, Prompt & Detail)", 6.0, d_b1))

    # B2: Explicit General-Momentum Operators, Schedules & In-Situ Propagators
    d_b2: list[tuple[str, float, str]] = []
    if profile == "n1-twist":
        has_4d_homotopy_props = (
            r"\langle V" in full_text
            and (
                r"\QGF_{t,0}" in full_text
                or r"\QGF_{1,t'}" in full_text
                or r"\min(2t,1)" in full_text
                or r"\min(2t, 1)" in full_text
            )
        )
        has_ht_network_props = (r"[K_t" in full_text and r"D^*" in full_text and r"\Omega_\Gamma" in full_text)
        if not (has_4d_homotopy_props or has_ht_network_props):
            if r"\langle V" not in full_text and r"[K_t" not in full_text:
                d_b2.append(("Global", 2.5, "Missing explicit gauge/heat-kernel propagator ('<V, V>' or '[K_t]_\\Omega')."))
            else:
                d_b2.append(("Global", 1.5, "Missing explicit gauge schedule '(s_1(t), s_2(t))' or codifferential/network form '(D^*, \\Omega_\\Gamma)'."))
    for r in records:
        if re.search(r"Vector\s*\$\(\s*s_1\s*,\s*s_2\s*\)\$", r.clean):
            d_b2.append((f"{r.file}:{r.lineno}", 2.0, "Schematic 'Vector (s_1, s_2)' hides explicit propagators."))
        if re.search(r"\\big\|_\{q_\\mu=0\}|\\QBV\^\{\\mathrm\{deriv\}\}|\\dsusy\^\{\\mathrm\{deriv\}\}", r.clean):
            d_b2.append((f"{r.file}:{r.lineno}", 2.0, "Artificial 'q_mu = 0' vs. 'deriv' operator split; display full general-momentum differential directly."))
    out.append(mk_axis("B2", 2, "Explicit General-Momentum Operators & Rules", 4.0, d_b2))

    # B3: All-Loop Feynman-Diagram Content, Cut Physics, Twist Contrast & Amplitude Evaluation
    d_b3: list[tuple[str, float, str]] = []
    has_4d_cov_amps = (
        (r"\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+})" in full_text or r"\mathcal{A}(\mathrm{S}_1)" in full_text)
        and (r"\mathcal{A}(\Gamma_{\mathrm{box},\bar{\lambda}})" in full_text or r"\mathcal{A}_{\mathrm{box}}(\mathrm{D}_1)" in full_text or r"\nabla_{+\dot{a}}" in full_text)
    )
    has_ht_multiloop_amps = (r"\theta(n_1,n_2,n_3)" in full_text and (r"K_{\mathrm{path+edge}}" in full_text or r"K_{133}" in full_text) and (r"K_{K_{3,3}+e}" in full_text or r"\mathcal{T}_{\zeta(3)}" in full_text or r"i_4" in full_text))
    if profile == "n1-twist":
        if not (has_4d_cov_amps or has_ht_multiloop_amps):
            d_b3.append(("Diagram Section", 2.5, "Missing explicit diagram-by-diagram Feynman amplitude evaluations."))
        if has_4d_cov_amps:
            if r"(s_0\mathcal{O})_1^{\mathrm{CT}}" not in full_text:
                d_b3.append(("Diagram Section", 1.5, "Missing composite-operator counterterm trio analysis (O^CT vs. s_0(O^CT) vs. (s_0 O)^CT)."))
            if r"[1, L/\eps]^2" not in full_text and r"[1,\,L/\eps]^2" not in full_text:
                d_b3.append(("Diagram Section", 1.0, "Missing explicit fixed-finite-L proper-time domain [1, L/eps]^2 -> [1, infty)^2 as eps -> 0^+."))
            if r"s_n\mathcal{O}" not in full_text or (r"(s_m\mathcal{O})_\eps^B" not in full_text and r"(s_1\mathcal{O})_1^{\mathrm{CT}}" not in full_text):
                d_b3.append(("Diagram Section", 1.5, "Missing first-principles higher-loop s_n O recursion and subtraction of lower-loop (s_m O)_eps[L] + (s_m O)^CT."))
            if r"\dbar\Ihol = 0" not in full_text and r"+\Khol_\eps" not in full_text:
                d_b3.append(("Diagram Section", 1.0, "Missing physical contrast explaining why the holomorphic twist has zero -K_0 (-1) subtraction (+K^hol_eps vs. \\check{K}_eps)."))
            if r"\dbar X^{(0)} = 0" in full_text or r"\bar{\partial} X^{(0)} = 0" in full_text:
                d_b3.append(("Diagram Section", 1.5, "False '\\dbar X^{(0)} = 0' claim in twist -K_0 explanation (C137): Q_BV^{hol} O^{(0)} = 0 holds as a BV variation, whereas exterior \\dbar X^{(0)} != 0."))
            if r"fig:ct-trio-locking" not in full_text:
                d_b3.append(("Section 4.3", 1.0, "Missing dedicated Feynman-diagram proof figure ('fig:ct-trio-locking') for the general 1-loop counterterm locking lemma (C137)."))
            if r"\mathcal{O}_{\mathrm{Kon},I}{}^J" not in full_text or r"\Gamma^{\mathrm{std}}_{\mathcal{O},W\Wb}" not in full_text:
                d_b3.append(("Section 6.1", 1.5, "Konishi benchmark restricted to colour-traced or W=\\Wb=0 specialization; compute colour-open O_{Kon,I}^J at general (W, \\Wb) explicitly (C137)."))
            konishi_def_idx = next((r.global_idx for r in records if r.file == "sec4_diagrams" and r"\mathcal{O}_{\mathrm{Kon}" in r.clean), None)
            if konishi_def_idx is not None:
                for r in records:
                    if r.file == "sec4_diagrams" and r.global_idx < konishi_def_idx and (r"\check{K}_\eps" in r.clean or r"\tau_1" in r.clean):
                        d_b3.append((f"{r.file}:{r.lineno}", 2.0, "Severe forward leak in diagram-chapter opening: '\\check{K}_eps' or '\\tau_{1,2,3}' discussed before introducing the Konishi benchmark operator (C137)."))
                        break
    out.append(mk_axis("B3", 2, "All-Loop Diagram Content, Cut Physics & Amplitudes", 5.0, d_b3))

    # B4: Independent Multi-Regulator / Multi-Method Grounding
    d_b4: list[tuple[str, float, str]] = []
    if profile == "n1-twist":
        has_bmhv_check = bool(re.search(r"BMHV|dimensional\s+regularization", full_text, re.I) and re.search(r"DR\}?/\\mathrm\{HK\}|DR/HK|reproduc", full_text, re.I))
        has_multimethod_check = bool(re.search(r"parametric\s+annihilator|Pfaffian", full_text, re.I) and re.search(r"ForestCubeExpansion|ExactBulkSeries|Markov|Dirichlet\s+contact|3-terminal", full_text, re.I))
        if "bmhv" in missing_bg:
            if not has_bmhv_check:
                d_b4.append(("Section 3", 2.5, "Missing independent dimensional-regularization (BMHV) reproduction check."))
            else:
                if r"S_{1,\mathrm{sing}}^{\mathrm{CT}}" not in full_text or r"(s_0\mathcal{O})_{1,\mathrm{sing}}^{\mathrm{CT}}" not in full_text:
                    d_b4.append(("Section 3", 1.0, "Missing explicit singular-counterterm cancellation proof ({S_{1,sing}^CT, O}_d + {S_d, O_{1,sing}^CT}_d - (s_0 O)_{1,sing}^CT = 0) in DR (C130)."))
                if r"\nabla_{+\dot{b}}\ghc" not in full_text or r"subsec:bmhv-gaugino-equiv" not in full_text:
                    d_b4.append(("Section 3", 1.0, "Missing dedicated non-abelian cohomology equivalence subsection (\\bar{\\lambda}_{\\dot{b}}{}^B \\equiv -\\frac{1}{2}(\\nabla_{+\\dot{b}}\\ghc)^B) in DR (C130)."))
                if r"\mathcal{U}_{\mathrm{pt}}(x," not in full_text or r"\mathcal{B}_{\mathrm{glue}}^{(1)}" not in full_text:
                    d_b4.append(("Section 3", 1.0, "Missing full-g covariantization (g^2+g^3+g^4 glueball + parallel-transport Wilson lines \\mathcal{U}_{\\mathrm{pt}}(x,y)) in DR (C130)."))
                if r"subsec:bmhv-nonbps" not in full_text or r"s_1(s_0\mathcal{W})" not in full_text:
                    d_b4.append(("Section 3", 1.0, "Missing DR subsection proving single-letter vanishing and automatic s_0-exactness on antiholomorphic \\nabla_{-\\dot{a}} and non-BPS letters (C130)."))
                for r in records:
                    if "dr_oneloop" in r.file and re.search(r"\\mathcal\{[XY]\}\s*\(\s*x'", r.clean):
                        d_b4.append((f"{r.file}:{r.lineno}", 1.0, "Generic script placeholder '\\mathcal{X}(x') / \\mathcal{Y}(x'')' in DR chapter; write concrete physical letters (\\ghc^A, \\fhat{}_B, \\bar{\\phi}_I, \\hat{\\psi}_+{}^I) directly (C130)."))
                        break
                for r in records:
                    if re.search(r"\bsterile[- ]partners?\b|BMHV_\{\\mathrm\{ster\}\}|fig:bmhv-sterile", r.clean, re.I):
                        d_b4.append((f"{r.file}:{r.lineno}", 1.0, "Obsolete sterile-partner BMHV continuation; use unified single-Majorana spinors with chiral \\gamma_5 gauge coupling across all representations (C131)."))
                        break
                if r"fig_bmhv_matter_pure" not in full_text or r"fig_bmhv_matter_mixed" not in full_text or r"fig_bmhv_matter_fullg" not in full_text or r"prop:bmhv-matter-fullg" not in full_text:
                    d_b4.append(("Section 3.4", 1.0, "Missing staged diagram-by-diagram matter BMHV atlases (fig_bmhv_matter_pure, fig_bmhv_matter_mixed, fig_bmhv_matter_fullg) and full-g matter covariantization proposition (C131)."))
        elif not (has_bmhv_check or has_multimethod_check):
            d_b4.append(("Body", 2.5, "Missing independent multi-regulator or multi-method Feynman-integral cross-check."))
    out.append(mk_axis("B4", 2, "Independent Multi-Regulator Cross-Check", 4.0, d_b4))

    # B5: Clean Proofs & Substantive Derivation Depth
    d_b5: list[tuple[str, float, str]] = []
    n_proofs = sum(1 for r in records if r"\begin{proof}" in r.clean)
    n_thms = sum(1 for r in records if re.search(r"\\begin\{(?:theorem|proposition|lemma|corollary)\}", r.clean))
    if n_proofs < max(1, n_thms - 1):
        d_b5.append(("Global", 2.0, f"Unproved formal claims ({n_proofs} proofs for {n_thms} theorems/propositions/lemmas)."))
    if profile == "n1-twist" and n_proofs > 0 and r"\tcolorboxenvironment{proof}" not in (preamble_text + "\n" + full_text) and r"\newtcolorbox{proof" not in (preamble_text + "\n" + full_text):
        d_b5.append(("Preamble", 1.5, "Proof environments are unboxed; wrap all proofs in a neutral monochrome breakable tcolorbox block (\\tcolorboxenvironment{proof}{breakable,...})."))
    out.append(mk_axis("B5", 2, "Transparent Proof & Off-Shell BV Intuition", 3.0, d_b5))

    # B6: Tight Deductive Logic & Single-Topic Paragraph Flow
    d_b6: list[tuple[str, float, str]] = []
    pwords, pstart, in_env, fn_depth = 0, "", 0, 0
    e_open = re.compile(r"\\begin\{(?:equation|align|gather|tikzpicture|table|tabular|tabularx|figure|proof|center)\*?\}")
    e_close = re.compile(r"\\end\{(?:equation|align|gather|tikzpicture|table|tabular|tabularx|figure|proof|center)\*?\}")

    def _strip_fn_line(line_s: str, depth: int) -> tuple[str, int]:
        out_chars: list[str] = []
        idx_c, n_c = 0, len(line_s)
        while idx_c < n_c:
            if depth > 0:
                if line_s[idx_c] == "\\" and idx_c + 1 < n_c:
                    idx_c += 2
                    continue
                if line_s[idx_c] == "{":
                    depth += 1
                elif line_s[idx_c] == "}":
                    depth -= 1
                idx_c += 1
            else:
                m_fn = re.match(r"\\footnote\s*\{", line_s[idx_c:])
                if m_fn:
                    depth = 1
                    idx_c += m_fn.end()
                else:
                    out_chars.append(line_s[idx_c])
                    idx_c += 1
        return "".join(out_chars), depth

    for r in records:
        if e_open.search(r.clean):
            in_env += 1
        if e_close.search(r.clean):
            in_env = max(0, in_env - 1)
        if in_env > 0:
            continue
        raw_st = r.clean.strip()
        if not raw_st or raw_st.startswith(("\\section", "\\subsection", "\\subsubsection", "\\paragraph", "\\item")):
            if not raw_st:
                fn_depth = 0
            if pwords > 265:
                d_b6.append((pstart, 1.5, f"Overlong prose paragraph ({pwords} words > 265); split by topic."))
            pwords, pstart = 0, ""
            if raw_st:
                st_clean, fn_depth = _strip_fn_line(raw_st, fn_depth)
                pstart = f"{r.file}:{r.lineno}"
                pwords = len(st_clean.split())
        else:
            st_clean, fn_depth = _strip_fn_line(raw_st, fn_depth)
            if pwords == 0:
                pstart = f"{r.file}:{r.lineno}"
            pwords += len(st_clean.split())

    # Check for cold back-to-back formal blocks without motivating transition prose (body sections only)
    formal_close = re.compile(r"\\end\{(?:proof|theorem|proposition|lemma|corollary|definition|inputthm|remark|example)\}")
    formal_open = re.compile(r"\\begin\{(?:theorem|proposition|lemma|corollary|definition|inputthm|remark|example)\}")
    last_formal_end: LineRec | None = None
    bridge_buf: list[str] = []
    in_skip_float = 0
    for r in records:
        if r.file.startswith("appendix"):
            continue
        cl = r.clean.strip()
        if re.search(r"\\begin\{(?:figure|table|summaryblock)\}", cl):
            in_skip_float += 1
        if in_skip_float > 0:
            if re.search(r"\\end\{(?:figure|table|summaryblock)\}", cl):
                in_skip_float = max(0, in_skip_float - 1)
            continue
        if formal_close.search(cl):
            last_formal_end = r
            bridge_buf = []
            continue
        if last_formal_end is not None:
            if cl.startswith(("\\section", "\\subsection", "\\subsubsection", "\\paragraph")):
                last_formal_end = None
                bridge_buf = []
                continue
            if formal_open.search(cl):
                bwords = [w for w in latex_to_plain_words(" ".join(bridge_buf)) if w != "MATH"]
                if len(bwords) < 8:
                    d_b6.append(
                        (
                            f"{r.file}:{r.lineno}",
                            1.0,
                            f"Loose chapter logic: cold jump from {last_formal_end.file}:{last_formal_end.lineno} into formal block with {len(bwords)} bridge words (< 8 min); motivate what and why first.",
                        )
                    )
                last_formal_end = None
                bridge_buf = []
            else:
                bridge_buf.append(cl)
    out.append(mk_axis("B6", 2, "Tight Deductive Logic & Paragraph Flow", 4.0, d_b6))

    # B7: Physics-First Section Order & Clean Body/Appendix Architecture
    d_b7: list[tuple[str, float, str]] = []
    if not any("convention" in r.section.lower() and r.file.startswith("appendix") for r in records):
        d_b7.append(("Appendix", 1.5, "Foundational spinor/bispinor conventions not separated into an Appendix."))
    first_diag_idx = next((r.global_idx for r in records if r"\mathcal{A}(\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+})" in r.clean or r"\mathcal{A}(\mathrm{S}_1)" in r.clean or "fig:konishi-combined" in r.clean or "fig_konishi" in r.clean), None)
    first_paqft_idx = next((r.global_idx for r in records if "paqft" in r.section.lower() or "kan complex" in r.clean.lower()), None)
    if first_diag_idx is not None and first_paqft_idx is not None and first_paqft_idx < first_diag_idx:
        d_b7.append(("Section Order", 1.5, "Abstract pAQFT / Kan-complex formalism placed BEFORE concrete Feynman-diagram section; put physics first and non-prerequisite math formalism behind."))
    costello_primer_idx = next((r.global_idx for r in records if r"\label{subsec:costello-primer}" in r.clean or r"\label{sec:costello-primer}" in r.clean), None)
    dr_comp_idx = next((r.global_idx for r in records if r"\label{subsec:bmhv-composite}" in r.clean or r"\label{sec:dr-oneloop}" in r.clean), None)
    if costello_primer_idx is not None and dr_comp_idx is not None and costello_primer_idx < dr_comp_idx:
        d_b7.append(("Section Order", 1.5, "One-loop dimensional-regularization composite-operator recovery placed AFTER Costello's BV formalism; put all one-loop DR wholly in front of Costello's BV formalism."))
    sn_workflow_idx = next((r.global_idx for r in records if r"\label{eq:sn-master-workflow}" in r.clean), None)
    action_gauges_idx = next((r.global_idx for r in records if r"\label{sec:action-gauges}" in r.clean), None)
    if costello_primer_idx is not None and sn_workflow_idx is not None and action_gauges_idx is not None and sn_workflow_idx > action_gauges_idx:
        d_b7.append(("Section Order", 1.0, "Step-by-step proper-time BV computational definition of s_n O placed AFTER the twist action chapter instead of closing the Costello BV primer (C134)."))
    for r in records:
        if not r.file.startswith("appendix") and r"\label{prop:bmhv-s2}" in r.clean:
            d_b7.append((f"{r.file}:{r.lineno}", 1.0, "Higher-loop (>=2-loop) dimensional-regularization calculation placed in main body instead of an Appendix."))
        if r.clean.lstrip().startswith("\\paragraph{"):
            d_b7.append((f"{r.file}:{r.lineno}", 1.0, "Ad-hoc '\\paragraph{...}' subheading blurs heading hierarchy; use standard numbered '\\subsubsection{...}' (or '\\subsection{...}' in Appendices)."))
    out.append(mk_axis("B7", 2, "arXiv Heading Hierarchy & Body/Appendix Order", 4.0, d_b7))

    # ---- CATEGORY III (15 pts: C1..C5) ----
    # C1: Custom Language & Anti-Pollution Hygiene
    d_c1: list[tuple[str, float, str]] = []
    euc_locs: list[str] = []
    for r in records:
        for pat, msg in CUSTOM_LANG_POLLUTION:
            if pat.search(r.clean):
                d_c1.append((f"{r.file}:{r.lineno}", 1.5, msg))
        if re.search(r"\bEuclidean\b", r.clean):
            euc_locs.append(f"{r.file}:{r.lineno}")
    if len(euc_locs) > 3:
        d_c1.append((", ".join(euc_locs[:4]), 1.5, f"Over-repeated 'Euclidean' ({len(euc_locs)} times > 3 max); state default Euclidean signature once upfront (and in Appendix conventions) and omit redundant 'Euclidean' elsewhere."))
    slavnov_locs = [f"{r.file}:{r.lineno}" for r in records if not r.clean.lstrip().startswith("\\bibitem") and re.search(r"\bSlavnov", r.clean, re.IGNORECASE)]
    if len(slavnov_locs) > 1:
        d_c1.append((", ".join(slavnov_locs[:4]), 2.0, f"Over-repeated 'Slavnov--Taylor' ({len(slavnov_locs)} times > 1 max); mention Slavnov--Taylor at most once when noting equivalence with the renormalized BV master equation, and use BV master-equation / Ward-identity language everywhere else (C129)."))
    out.append(mk_axis("C1", 3, "Custom Language & Anti-Pollution Hygiene", 3.0, d_c1))

    # C2: Problem-First Ward-Identity Motivation
    d_c2: list[tuple[str, float, str]] = []
    early_txt = "\n".join(r.clean for r in records[: max(1, int(0.30 * len(records)))])
    if "Ward" not in early_txt or "Schwinger" not in early_txt:
        d_c2.append(("Section 2", 2.0, "Missing early Ward-identity / Schwinger-Dyson physical motivation before BV axioms."))
    in_scale_sub = False
    for r in records:
        if "subsec:scale-anomaly-showcase" in r.clean:
            in_scale_sub = True
            continue
        if in_scale_sub and r.clean.lstrip().startswith("\\subsection"):
            in_scale_sub = False
        if in_scale_sub and re.search(r"\\Gamma\(\\vartheta\)|\\mathrm\{1PI\}|\b1PI\b", r.clean):
            d_c2.append((f"{r.file}:{r.lineno}", 1.5, "Unnecessary 1PI mention or detour ('\\Gamma(\\vartheta)' / '1PI') in scale-anomaly warm-up; derive directly via separated-point correlation functions without mentioning 1PI (C113)."))
            break
    out.append(mk_axis("C2", 3, "Problem-First Ward-Identity Motivation", 3.0, d_c2))

    # C3: Operational Translation of Specialist Jargon
    d_c3: list[tuple[str, float, str]] = []
    for tag in missing_bg:
        for term_name, pat in BG_JARGON.get(tag, []):
            fidx = next((i for i, r in enumerate(records) if not r.clean.lstrip().startswith(("\\section", "\\subsection", "\\subsubsection")) and pat.search(r.clean)), None)
            if fidx is None:
                continue
            win = " ".join(x.clean for x in records[max(0, fidx - 6) : min(len(records), fidx + 9)])
            if not (DEF_MARKERS.search(win) or re.search(r"Section~\\ref|Appendix~\\ref|\\cite\{|\([^\)]{8,}\)|---", win)):
                r0 = records[fidx]
                d_c3.append((f"{r0.file}:{r0.lineno}", 1.5, f"Cold specialist jargon '{term_name}' ({tag}) without local explanation."))
    out.append(mk_axis("C3", 3, "Operational Translation of Specialist Jargon", 3.0, d_c3))

    # C4: Worked Toy & Benchmark Examples
    d_c4: list[tuple[str, float, str]] = []
    n_ex = sum(1 for r in records if re.search(r"\\begin\{example\}|Example Block|Moduli Example", r.clean))
    if n_ex < 3:
        d_c4.append(("Global", 1.5, f"Only {n_ex} worked example blocks (target >= 3)."))
    out.append(mk_axis("C4", 3, "Worked Toy & Benchmark Examples", 3.0, d_c4))

    # C5: Turnkey Practitioner Recipe
    d_c5: list[tuple[str, float, str]] = []
    if profile == "n1-twist" and "Operational Four-Step Recipe" not in full_text and "Step~1" not in full_text:
        d_c5.append(("Conclusion", 2.0, "Missing turnkey step-by-step recipe for computing Q_hbar / Q_n."))
    out.append(mk_axis("C5", 3, "Turnkey Operational Recipe for Practitioners", 3.0, d_c5))

    # ---- CATEGORY IV (25 pts: D1..D5) ----
    figures: list[tuple[str, str, list[str], list[LineRec]]] = []
    tables: list[tuple[str, str, list[str], list[LineRec]]] = []
    cur_f: list[LineRec] = []
    in_f, f_end_tok = False, ""
    for r in records:
        if not in_f and (r"\begin{figure}" in r.clean or r"\begin{table}" in r.clean or r"\begin{center}" in r.clean):
            in_f = True
            if r"\begin{figure}" in r.clean:
                f_end_tok = r"\end{figure}"
            elif r"\begin{table}" in r.clean:
                f_end_tok = r"\end{table}"
            else:
                f_end_tok = r"\end{center}"
            cur_f = [r]
            continue
        if in_f:
            cur_f.append(r)
            if f_end_tok in r.clean:
                in_f = False
                joined = "\n".join(x.clean for x in cur_f)
                loc = f"{cur_f[0].file}:{cur_f[0].lineno}"
                lbls = [m.group(1) for m in re.finditer(r"\\label\{([^}]+)\}", joined)]
                prim_lbl = lbls[0] if lbls else loc
                if f_end_tok == r"\end{figure}" or r"\captionof{figure}" in joined:
                    figures.append((loc, prim_lbl, lbls, cur_f))
                elif f_end_tok == r"\end{table}" or r"\captionof{table}" in joined:
                    tables.append((loc, prim_lbl, lbls, cur_f))
                cur_f = []

    d_d1: list[tuple[str, float, str]] = []
    d_d2: list[tuple[str, float, str]] = []
    d_d3: list[tuple[str, float, str]] = []
    d_d4: list[tuple[str, float, str]] = []
    d_d5: list[tuple[str, float, str]] = []

    textbox_charts: list[tuple[str, str]] = []
    for idx, (loc, lbl, all_lbls, flines) in enumerate(figures):
        ftext = "\n".join(x.clean for x in flines)
        canvas = "\n".join(
            x.clean for x in flines
            if not x.clean.lstrip().startswith(("\\caption", "\\label", "\\begin{figure}", "\\end{figure}", "\\centering"))
        )
        wide = [float(m.group(1)) for m in re.finditer(r"text\s+width\s*=\s*([0-9.]+)\s*cm", canvas) if float(m.group(1)) >= 2.5]
        if len(wide) >= 2:
            textbox_charts.append((loc, lbl))
        elif len(wide) == 1 and idx > 0:
            d_d2.append((f"{loc} ({lbl})", 3.0, f"Wide prose callout box (text width={wide[0]}cm) inside non-overview figure."))

        is_main = (idx == 0 and lbl == "fig:overview")
        if is_main:
            # Check Figure 1.1 self-containment!
            for x in flines:
                if x.clean.lstrip().startswith(("\\caption", "\\label")):
                    continue
                for pat, msg in SEC1_UNINTRODUCED_SYMBOLS:
                    if pat.search(x.clean):
                        d_d1.append((f"{x.file}:{x.lineno} ({lbl})", 1.5, f"In main logic chart: {msg}"))
                for pat, msg in CUSTOM_LANG_POLLUTION:
                    if pat.search(x.clean):
                        d_d1.append((f"{x.file}:{x.lineno} ({lbl})", 1.5, f"In main logic chart: {msg}"))
        else:
            for x in flines:
                cl = x.clean.strip()
                if cl.startswith(("\\caption", "\\label")):
                    continue
                for nm in re.finditer(r"\\node\b[^;]*?\{((?:[^{}]|\{[^{}]*\})*)\}\s*;", cl):
                    pw = [w for w in latex_to_plain_words(nm.group(1)) if w != "MATH"]
                    if len(pw) > 5:
                        d_d2.append((f"{x.file}:{x.lineno} ({lbl})", 2.0, f"Too much prose in figure node ({len(pw)} words)."))
                if r"\textbf{" in cl and r"\node" not in cl:
                    hw = [w for w in latex_to_plain_words(cl) if w != "MATH"]
                    if len(hw) > 6:
                        d_d2.append((f"{x.file}:{x.lineno} ({lbl})", 2.0, f"Wordy subfigure banner ({len(hw)} words); move to caption."))

        if r"\resizebox" in canvas:
            d_d4.append((f"{loc} ({lbl})", 2.0, "'\\resizebox' distorts figure font/stroke weights."))
        for cm in re.finditer(r"circle\s*(?:\[\s*radius\s*=\s*|\(\s*)([0-9.]+)\s*cm", canvas):
            rad = float(cm.group(1))
            if 0.13 <= rad < 0.35:
                d_d4.append((f"{loc} ({lbl})", 2.0, f"Cramped loop radius ({rad}cm < 0.36cm)."))

        if r"\caption" not in ftext or not all_lbls:
            d_d5.append((f"{loc} ({lbl})", 2.0, "Missing \\caption or \\label."))
        else:
            f_gidxs = {x.global_idx for x in flines}
            f_start, f_end = flines[0].global_idx, flines[-1].global_idx
            ref_pat = re.compile(r"\\ref\{(?:" + "|".join(re.escape(lb) for lb in all_lbls) + r")\}")
            ref_idxs = [r.global_idx for r in records if r.global_idx not in f_gidxs and ref_pat.search(r.clean)]
            if not ref_idxs:
                d_d5.append((f"{loc} ({lbl})", 1.5, f"Uncited figure '{lbl}'; reference every figure in body prose."))
            else:
                first_ref = ref_idxs[0]
                first_dist = min(abs(first_ref - f_start), abs(first_ref - f_end))
                if first_dist > 38:
                    d_d5.append((f"{loc} ({lbl})", 1.5, f"Figure '{lbl}' placed {first_dist} lines from its FIRST mention (> 38 max); place immediately adjacent via [H] or \\captionof{{figure}}."))

    for tloc, tlbl, t_all_lbls, tlines in tables:
        if any(x.file.startswith("appendix") for x in tlines):
            continue
        ttext = "\n".join(x.clean for x in tlines)
        if r"\caption" not in ttext or not t_all_lbls:
            d_d5.append((f"{tloc} ({tlbl})", 1.5, "Body table missing \\caption or \\label."))
        else:
            t_gidxs = {x.global_idx for x in tlines}
            t_start, t_end = tlines[0].global_idx, tlines[-1].global_idx
            ref_pat = re.compile(r"\\ref\{(?:" + "|".join(re.escape(lb) for lb in t_all_lbls) + r")\}")
            ref_idxs = [r.global_idx for r in records if r.global_idx not in t_gidxs and ref_pat.search(r.clean)]
            if not ref_idxs:
                d_d5.append((f"{tloc} ({tlbl})", 1.5, f"Uncited table '{tlbl}'; reference every body table."))
            else:
                first_ref = ref_idxs[0]
                first_dist = min(abs(first_ref - t_start), abs(first_ref - t_end))
                if first_dist > 38:
                    d_d5.append((f"{tloc} ({tlbl})", 1.5, f"Table '{tlbl}' placed {first_dist} lines from its FIRST mention (> 38 max); place right where first mentioned."))

    if len(textbox_charts) > 1:
        for eloc, elbl in textbox_charts[1:]:
            d_d1.append((f"{eloc} ({elbl})", 4.0, "Secondary text-box flowchart forbidden; use genuine visual diagram."))

    if profile == "n1-twist" and len(figures) < 12:
        d_d3.append(("Global", 2.5, f"Only {len(figures)} figures (target >= 12); every gauge/Feynman-rule/calculation stage needs visual figures."))
    elif profile == "general" and len(records) >= 500 and len(figures) < 3:
        d_d3.append(("Global", 2.0, f"Only {len(figures)} figures in a long paper ({len(records)} lines); add substantive mechanism/diagram figures."))
    # Check that every major action/gauge/diagram body section (>= 160 lines) includes >= 1 visual figure
    sec_lines: Counter[str] = Counter()
    sec_figs: Counter[str] = Counter()
    for r in records:
        if not r.file.startswith("appendix") and r.section not in ("Preamble", "Frontmatter"):
            sec_lines[r.file] += 1
    for _, _, _, fl in figures:
        sec_figs[fl[0].file] += 1
    for sfile, slen in sorted(sec_lines.items()):
        if slen >= 160 and sec_figs[sfile] == 0:
            d_d3.append((sfile, 2.0, f"Major body section '{sfile}' ({slen} lines) has ZERO visual figures; illustrate Feynman rules/mechanisms visually."))

    if profile == "n1-twist" and not any(
        any(tok in "\n".join(x.clean for x in fl) for tok in ("fig_konishi", "fig:konishi-combined", "fig:sixloop-k5", "fig:five-loop-forests", "fig:iec-and-theta"))
        for _, _, _, fl in figures
    ):
        d_d3.append(("Diagram Section", 2.0, "Missing dedicated multi-loop or component Feynman-diagram figures."))

    out.append(mk_axis("D1", 4, "Unique Self-Contained Main Logic Chart", 4.0, d_d1))
    out.append(mk_axis("D2", 4, "Minimal-Text Purity in Non-Overview Figures", 5.0, d_d2))
    out.append(mk_axis("D3", 4, "Comprehensive In-Situ Visual & Diagram Coverage", 6.0, d_d3))
    out.append(mk_axis("D4", 4, "Geometric Proportions & Zero Distortion", 5.0, d_d4))
    out.append(mk_axis("D5", 4, "Strict First-Mention Proximity & Captions", 5.0, d_d5))

    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("main_tex", type=pathlib.Path)
    ap.add_argument("--signature", choices=["euclidean", "lorentzian", "mixed"], default="euclidean")
    ap.add_argument("--missing-bg", default="bv,costello,paqft,twist,sdr,bmhv")
    ap.add_argument("--vault", type=pathlib.Path, default=pathlib.Path("/Users/libotao/.gemini/antigravity/scratch/knowledge-vault"))
    ap.add_argument("--story", type=pathlib.Path, default=None, help="Optional story spec JSON for integrated Strict Reader Audit (auto-detected if omitted)")
    ap.add_argument("--math-files", default=None, help="Comma-separated foundations file stems for Strict Reader Audit (auto-detected if omitted)")
    ap.add_argument("--skip-files", default=None, help="Comma-separated conventions file stems for Strict Reader Audit (auto-detected if omitted)")
    ap.add_argument("--primer-files", default="", help="Comma-separated file names of the pedagogical primer chapter (in addition to sec2_primer.tex) where the scale/dilatation warm-up vocabulary belongs")
    ap.add_argument("--profile", choices=["auto", "general", "n1-twist"], default="auto", help="Scoring profile: 'general' for standard arXiv papers, 'n1-twist' for the legacy N=1 holomorphic-twist atlas, 'auto' detects legacy multi-file layout")
    ap.add_argument("--json", type=pathlib.Path, default=None)
    args = ap.parse_args()

    if not args.main_tex.exists():
        print(f"ERROR: {args.main_tex} not found", file=sys.stderr)
        return 2

    records, bib_lines = expand_project(args.main_tex)
    bg_tags = [t.strip() for t in args.missing_bg.split(",") if t.strip()]
    base_dir = args.main_tex.parent
    if args.profile == "auto":
        profile = "n1-twist" if any((base_dir / fn).exists() for fn in ("sec2_primer.tex", "sec3_dr_oneloop.tex", "sec4_diagrams.tex")) else "general"
    else:
        profile = args.profile
    preamble_raw = args.main_tex.read_text(encoding="utf-8", errors="replace")

    gate_a = check_gate_a(records, args.signature, args.vault, profile=profile)
    gate_b = check_gate_b(args.main_tex, records)
    gate_c = check_gate_c(args.main_tex, records, bib_lines)
    gate_f = check_gate_f_arxiv(args.main_tex, records, preamble_raw)
    all_gates = gate_a + gate_b + gate_c + gate_f

    PRIMER_FILES.update(f.strip() for f in args.primer_files.split(",") if f.strip())
    axes = evaluate_24_axes(records, bg_tags, preamble_raw, profile=profile)

    # Integrated Strict Reader Audit (migrated into 24-axis scorer per C112):
    # Every finding in [L], [N], [M], [S], [J] feeds directly into the 24-axis score so
    # 1000.0/1000.0 requires 100.0/100.0 (0 findings) on Strict Reader Audit as well.
    strict_summary: dict | None = None
    strict_script = pathlib.Path(__file__).with_name("strict_audit.py")
    if strict_script.exists():
        import importlib.util
        spec = importlib.util.spec_from_file_location("strict_audit", strict_script)
        if spec and spec.loader:
            sa = importlib.util.module_from_spec(spec)
            sys.modules["strict_audit"] = sa
            spec.loader.exec_module(sa)  # type: ignore[union-attr]
            base_dir = args.main_tex.parent
            story_path = args.story
            if story_path is None:
                for cand_name in ("story_article.json", "story.json"):
                    cp = base_dir / cand_name
                    if cp.exists():
                        story_path = cp
                        break
            story_data = json.loads(story_path.read_text(encoding="utf-8")) if (story_path and story_path.exists()) else None
            if args.math_files is not None:
                math_list = [x.strip() for x in args.math_files.split(",") if x.strip()]
            else:
                math_list = [s for s in ("sec5_paqft_transfer", "ch08_foundations", "appendix_def") if (base_dir / f"{s}.tex").exists()]
            if args.skip_files is not None:
                skip_list = [x.strip() for x in args.skip_files.split(",") if x.strip()]
            else:
                skip_list = [s for s in ("appendix_conventions", "appA") if (base_dir / f"{s}.tex").exists()]
            s_res, s_rep = sa.audit(args.main_tex, story_data, math_list, skip_list, sa.DEFAULT_JARGON, set())
            strict_summary = {**s_res, "items": [dataclasses.asdict(it) for it in s_rep.items]}
            axis_by_code = {a.code: a for a in axes}
            for it in s_rep.items:
                if it.cat in ("L", "N"):
                    target_code = "B1"
                elif it.cat == "M" and it.sub == "pair":
                    target_code = "D5"
                elif it.cat == "M" and it.sub == "cover":
                    target_code = "D3"
                elif it.cat == "M":
                    target_code = "B6"
                elif it.cat == "S":
                    target_code = "A6"
                else:
                    target_code = "C3"
                ax = axis_by_code.get(target_code)
                if ax is not None:
                    ded_pts = round(it.pts * 2.0, 2)
                    ax.deductions.append((it.where, ded_pts, f"[Strict {it.cat}] {it.msg}"))
            for ax in axes:
                tot_d = min(ax.max_pts, sum(p for _, p, _ in ax.deductions))
                ax.earned = round(max(0.0, ax.max_pts - tot_d), 2)

    cat_meta = {
        1: ("Category I   (Abstract, Intro, Obstacles & Summary)", 300.0, 240.0),
        2: ("Category II  (Main Content, Zero-Leak & Diagrams)", 300.0, 240.0),
        3: ("Category III (Custom Language, Naming & Bridging)", 150.0, 120.0),
        4: ("Category IV  (Visual & Figure Usage Quality)", 250.0, 200.0),
    }
    cat_totals = {c: round(sum(a.earned for a in axes if a.category == c), 2) for c in cat_meta}
    total = round(sum(cat_totals.values()), 2)

    strict_ok = True
    if strict_summary is not None:
        has_prov = any(it.get("cat") == "L" and it.get("sub") == "prov" for it in strict_summary["items"])
        strict_ok = strict_summary["total"] >= 85.0 and not has_prov

    passed = (
        len(all_gates) == 0
        and total >= 920.0
        and all(cat_totals[c] >= cat_meta[c][2] for c in cat_meta)
        and strict_ok
    )

    print("=" * 86)
    print(f"24-AXIS ARTICLE QUALITY SCORE ({profile}): {total:.1f} / 1000.0   [{'PASS' if passed else 'NEEDS REVISION'}]")
    print("=" * 86)
    print(f"  [GATE A] Zettelkasten Bidirectional Notation: {'PASS (0)' if not gate_a else f'FAIL ({len(gate_a)})'}")
    print(f"  [GATE B] Clean Build & Direct Prose Hygiene:  {'PASS (0)' if not gate_b else f'FAIL ({len(gate_b)})'}")
    print(f"  [GATE C] Citation Integrity & Bibliography:   {'PASS (0)' if not gate_c else f'FAIL ({len(gate_c)})'}")
    print(f"  [GATE F] arXiv-Submittable Format & Numbering:{'PASS (0)' if not gate_f else f'FAIL ({len(gate_f)})'}")
    print("  [GATE G] Cold-Reader Self-Containment Audit:  MANUAL / REVIEWER-AGENT REQUIRED (Anti-Goodhart)")
    if strict_summary is not None:
        sc = strict_summary["categories"]
        s_parts = " ".join(f"[{k}] {v:.1f}" for k, v in sc.items() if v is not None)
        print(f"  [STRICT] Integrated Strict Reader Audit:      {strict_summary['total']:.1f} / 100.0 ({strict_summary['n_items']} findings; {s_parts})")
    print("-" * 86)
    for c, (cname, cmax, cfloor) in cat_meta.items():
        print(f"  {cname}: {cat_totals[c]:6.1f} / {cmax:5.1f}  (floor {cfloor:.1f})")
        for a in [x for x in axes if x.category == c]:
            flag = "OK" if a.earned == a.max_pts else "DEDUCTED"
            print(f"      [{a.code}] {a.title:<46} {a.earned:5.1f} / {a.max_pts:4.1f}  ({flag})")
    print("-" * 86)

    if all_gates:
        print("Hard-Gate Violations (MUST FIX):")
        for gv in all_gates:
            print(f"  [{gv.gate}] {gv.location}: {gv.message}")
    any_ded = False
    for a in axes:
        for loc, pts, msg in a.deductions:
            any_ded = True
            print(f"  [Axis {a.code} · -{pts:.1f} pt] {loc}: {msg}")
    if not all_gates and not any_ded:
        print("All Automated Hard Gates (A, B, C, F) PASSED, Strict Reader Audit = 100.0/100.0, and 24 Axes = 1000.0/1000.0.")
        print("REMINDER (Anti-Goodhart): Automated 1000/1000 is ONLY a hygiene floor. Complete Gate G (Cold-Reader Self-Containment & Global Symbol Audit) before release!")

    if args.json:
        args.json.write_text(
            json.dumps(
                {
                    "total": total,
                    "passed": passed,
                    "gates": {
                        "gate_a": len(gate_a) == 0,
                        "gate_b": len(gate_b) == 0,
                        "gate_c": len(gate_c) == 0,
                        "gate_f": len(gate_f) == 0,
                        "violations": [dataclasses.asdict(v) for v in all_gates],
                    },
                    "strict_audit": strict_summary,
                    "categories": cat_totals,
                    "axes": [dataclasses.asdict(a) for a in axes],
                },
                indent=2,
            ),
            encoding="utf-8",
        )
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
