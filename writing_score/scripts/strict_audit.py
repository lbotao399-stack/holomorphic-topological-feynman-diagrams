#!/usr/bin/env python3
"""Strict reader audit: an article-agnostic second scorer (comments C82-C86, C97-C100).

The 24-axis scorer (score_article.py) checks many article-specific rules and can be
satisfied by text that still leaks detail.  This audit asks five general questions of
any LaTeX manuscript and reports concrete locations:

  L  Detail leaks (25)        provenance/process talk, raw counts, verification
                              talk, forward symbols, defensive hedges, overlong asides
  N  Notation economy (20)    total newly coined symbols, reducible single-letter
                              aliases, symbol collisions, dead/one-off := shorthands,
                              and helper shorthands escaping local proof scope
  M  Communication mode (25)  figure+equation >>> figure ~ equation > inline math +
                              words >> words: word walls, inline-math soup, figures
                              paired with equations, long sections without figures
  S  Story (15)               required story elements from a JSON spec (--story),
                              each told in the reader's language where it belongs
  J  Jargon placement (15)    formal-framework vocabulary kept to the designated
                              chapter(s) (--math-files) and Background Cards

Usage:
  strict_audit.py main.tex [--story story.json] [--math-files ch08_foundations]
                           [--skip-files appA,appC] [--json out.json]

Story spec (JSON list): [{"id": "...", "claim": "...", "files": ["ch03_dr"],
  "all": ["regex", ...], "window": 40}]  -- every regex in "all" must match inside
  one window of "window" consecutive source lines of the listed files.
"""
from __future__ import annotations

import argparse
import json
import pathlib
import re
import sys
from dataclasses import dataclass, field

# --------------------------------------------------------------------------- parsing


@dataclass
class Line:
    file: str
    no: int
    text: str
    env: tuple = ()


def strip_comment(s: str) -> str:
    return re.sub(r"(?<!\\)%.*", "", s)


def expand(main: pathlib.Path) -> tuple[list[Line], str]:
    out: list[Line] = []
    preamble: list[str] = []
    base = main.parent
    seen: set[pathlib.Path] = set()

    def load(p: pathlib.Path, in_doc: bool) -> bool:
        if p in seen or not p.exists():
            return in_doc
        seen.add(p)
        for i, raw in enumerate(p.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
            s = strip_comment(raw)
            if not in_doc:
                preamble.append(s)
                if r"\begin{document}" in s:
                    in_doc = True
                continue
            m = re.search(r"\\(?:input|include)\{([^}]+)\}", s)
            if m:
                q = base / m.group(1)
                if q.suffix != ".tex":
                    q = q.with_suffix(".tex")
                load(q, True)
                continue
            out.append(Line(p.stem, i, s))
        return in_doc

    load(main, False)
    # environment stack
    stack: list[str] = []
    for ln in out:
        before = tuple(stack)
        for m in re.finditer(r"\\(begin|end)\{([^}]+)\}|\\\[|\\\]", ln.text):
            tok = m.group(0)
            if tok == r"\[":
                stack.append("displaymath")
            elif tok == r"\]":
                if stack and stack[-1] == "displaymath":
                    stack.pop()
            elif m.group(1) == "begin":
                stack.append(m.group(2))
            else:
                if m.group(2) in stack:
                    while stack and stack.pop() != m.group(2):
                        pass
        after = tuple(stack)
        ln.env = before if len(before) >= len(after) else after
    return out, "\n".join(preamble)


DISPLAY = {"equation", "equation*", "align", "align*", "gather", "gather*", "multline", "multline*",
           "displaymath", "eqnarray", "flalign", "flalign*", "alignat", "alignat*"}
FIGURE = {"figure", "figure*", "table", "table*", "tikzpicture", "wrapfigure"}
TABULAR = {"tabular", "tabular*", "tabularx", "longtable", "array", "tabu"}
FORMAL = {"definition", "theorem", "proposition", "lemma", "corollary", "example", "remark", "proof",
          "conjecture", "assumption"}
SKIP_ENVS = {"thebibliography", "abstract"}


def kind(ln: Line) -> str:
    envs = set(ln.env)
    if re.match(r"\s*\\(?:end\{document\}|appendix|clearpage|newpage|bibliographystyle|bibliography\{)", ln.text):
        return "skip"
    if envs & FIGURE:
        return "figure"
    if envs & DISPLAY:
        return "display"
    if envs & TABULAR:
        return "table"
    if envs & SKIP_ENVS:
        return "skip"
    return "prose"


def plain_words(s: str) -> list[str]:
    s = re.sub(r"\$[^$]*\$|\\\([^)]*\\\)", " MATH ", s)
    s = re.sub(r"\\(?:ref|eqref|cite|label|autoref|cref)\{[^}]*\}", " REF ", s)
    s = re.sub(r"\\[a-zA-Z@]+\*?", " ", s)
    s = re.sub(r"[{}\[\]~]", " ", s)
    return [w for w in re.findall(r"[A-Za-z][A-Za-z'\-]*", s)]


def inline_math_count(s: str) -> int:
    return len(re.findall(r"\$[^$]+\$|\\\(.*?\\\)", s))


def strip_footnotes(s: str) -> str:
    out: list[str] = []
    i, n = 0, len(s)
    while i < n:
        m = re.search(r"\\footnote\s*\{", s[i:])
        if not m:
            out.append(s[i:])
            break
        out.append(s[i : i + m.start()])
        j = i + m.end()
        depth = 1
        while j < n and depth > 0:
            if s[j] == "\\" and j + 1 < n:
                j += 2
                continue
            if s[j] == "{":
                depth += 1
            elif s[j] == "}":
                depth -= 1
            j += 1
        i = j
    return "".join(out)


@dataclass
class Para:
    file: str
    start: int
    end: int
    kind: str
    text: str
    idx0: int
    idx1: int
    ptext: str = ""


def paragraphs(lines: list[Line]) -> list[Para]:
    paras: list[Para] = []
    cur: list[int] = []

    def flush():
        if not cur:
            return
        ks = [kind(lines[i]) for i in cur]
        k = ("figure" if "figure" in ks else "display" if "display" in ks else "table" if "table" in ks
             else "skip" if 2 * sum(x == "skip" for x in ks) >= len(ks) else "prose")
        txt = "\n".join(lines[i].text for i in cur)
        ptxt = "\n".join(lines[i].text for i in cur if kind(lines[i]) == "prose")
        paras.append(Para(lines[cur[0]].file, lines[cur[0]].no, lines[cur[-1]].no, k, txt, cur[0], cur[-1], ptxt))
        cur.clear()

    for i, ln in enumerate(lines):
        if not ln.text.strip() or re.match(r"\s*\\(sub)*section\*?\{", ln.text):
            flush()
            if ln.text.strip():
                cur.append(i)
                flush()
            continue
        if cur and lines[cur[-1]].file != ln.file:
            flush()
        k_prev = kind(lines[cur[-1]]) if cur else None
        k_now = kind(ln)
        if cur and k_prev != k_now and ("figure" in (k_prev, k_now) or "table" in (k_prev, k_now)):
            flush()
        cur.append(i)
    flush()
    return paras


# --------------------------------------------------------------------------- rules

PROVENANCE = [
    (r"\b(?:verified|checked|confirmed|tested)\s+(?:numerically|symbolically|by computer|with (?:computer|code|a script))", "verification talk"),
    (r"\b(?:to|at)\s+\d+\s+(?:significant\s+)?(?:digits|decimal places)\b", "numerical precision"),
    (r"\bmachine precision\b|\bexact rational arithmetic\b|\bcomputer algebra\b|\bfloating[- ]point\b", "implementation precision"),
    (r"\bour (?:code|script|program|implementation|pipeline|engine)\b|\bthe (?:script|pipeline|harness|test suite|engine)\b", "tooling"),
    (r"\b(?:stage|lane|sprint|batch)_?\d+\b|\.py\b|\.json\b|\.nb\b|\.m\b(?=[\s,.)])", "repository names"),
    (r"\b(?:previous|earlier|old|first) (?:version|draft|attempt)\b|\bas corrected\b|\bwe (?:first )?tried\b|\bbug\b|\btypo\b", "process history"),
    (r"\b(?:audit|certificate|certified|sanity check|cross-check(?:ed)? against our)\b", "audit vocabulary"),
    (r"\bagent\b|\bprompt\b|\brubric\b|\bscor(?:e|ing) (?:axis|rubric)\b", "meta vocabulary"),
    (r"\bunmarked\b|\buntwisted\b", "internal negative-contrast jargon ('unmarked' / 'untwisted')"),
    (r"\bordered\s+(?:BPS|letter\s+pairs?|pairs?\s+of)|Ordered\s+(?:Pair|External\s+Slots)|\bslot\s+order\b", "combinatorial/slot indexing detail ('ordered pair' / 'slot order')"),
    (r"\blargest\s+free\s+index\b|\bnormal[- ]form\s+(?:identit|colour|network)|\bnetwork\s+by\s+network\b|cut-triangle\s+counts?", "algorithmic canonicalization / graph-count detail"),
    (r"\\mathrm\{LIM\}|\bcompanions?\s+scripts?\b", "internal operator/script shorthand ('LIM' / 'companion scripts')"),
    (r"\bdefined\s+as\s+(?:they\s+are|it\s+is)\b|\bwhy\s+define\b[^?.]{0,45}\bthis\s+way\b", "premature presupposition before definition ('defined as they are' / 'why define ... this way')"),
    (r"\b(?:constant\s+)?algebraic\s+(?:retraction|backward\s+contraction|contact\s+propagator)\b", "unexplained 'algebraic' qualifier; write 'algebraic (local, non-propagating)'"),
    (r"\bWeinberg(?:--|–|-)\s*Srednicki\b|\bWeinberg\s+connection\s+matrix\b", "coined author-named notation label ('Weinberg-Srednicki' / 'Weinberg connection matrix'); cite Appendix conventions directly (C107)"),
    (r"(?-i:\\Sigma)\s*(?:\^|_)\s*\{?(?-i:\\mu\\nu|MN|\\rho\\tau|\\rho\\sigma)\b", "forbidden '\\Sigma^{\\mu\\nu}' spin generator; always use S^{\\mu\\nu} := -(i/4)[\\gamma^\\mu, \\gamma^\\nu]_- (C108)"),
    (r"\bwithout\s+(?:invoking|resorting\s+to)\s+(?:a\s+)?1PI\b|opaque\s+point[- ]like\s+blob|(?:``|\"|')tree\s+minus\s+tree(?:''|\"|')", "negative prompt-constraint echo ('without invoking a 1PI...' / 'opaque point-like blob' / 'tree minus tree'); state affirmatively what is used (C113)"),
    (r"(?-i:\b1PI\b|1\\mathrm\{PI\}|\\mathrm\{1PI\}|\\Gamma\^\{\([12n]\)\}|\\cdot\s*\\Gamma\b)|(?<!\\substack)\{(?-i:\s*\\Gamma\s*,\s*(?:\\Gamma|\[))|\bone[- ]particle[- ]irreducible\b", "1PI / effective-action '\\Gamma' leak ('1PI', '\\cdot\\Gamma', '\\Gamma^{(1)}', '{\\Gamma, ...}'); use separated-point BV correlators and bridgeless ('\\mathrm{irr}') graphs (C129)"),
    (r"\b(?:quantum\s+)?action[- ]principle\b", "misapplied 'action principle' label for BV Ward identities; use sourced BV master equation / Ward identity language directly (C129)"),
    (r"\bat\s+zero\s+external\s+antifields\b", "premature 'at zero external antifields' truncation; keep external antifields nonzero until final physical Q_n readout (C129)"),
    (r"\\(?:emph|textbf|textit)\{(?:Reader's\s+note|Comment\b[^}]*):", "inline 'Comment:' / 'Reader's note:' label in body text; use LaTeX page footnotes \\footnote{...} (^1 at page bottom) (C132)"),
    (r"\bwe\s+(?:multiply|rescale|divide)\b[^.!?]{0,95}?\bof\s+(?:Section|Chapter|Appendix)\b|\b(?:field|potential|ghost|action|superpotential|variable)s?\s+of\s+(?:Section|Chapter|Appendix)[^.!?]{0,35}?\bevaluated\s+at\b|\bIn\s+(?:Section|Chapter|Appendix)\b[^.!?]{0,35}?,\s*rescaling\b|\bpreserves\s+the\s+normalization\s+of\b[^.!?]{0,95}?\bunder\s+(?:the\s+|this\s+)?(?:rescaling|change\s+of\s+(?:fields|variables))\b", "cross-section convention-patch / rescaling bridge leak; adopt one field/coupling/symbol convention natively across the entire manuscript (C138)"),
    (r"\bAntigravity\s+notation\b|\bComponent\s+dictionary,\s*chapter\s+\d+|\bchapter\s+\d+,\s*line\s+\d+", "internal workspace/note cross-reference leak ('Antigravity notation / chapter X, line Y') (C140)"),
    (r"\badmissible\s+terminal\s+state\b|\boutgoing\s+weight\b|\bsuccessor\s+bound\b|\bdiscard\s+a\s+prefix\b|\btransport\s+prefixes\b|\bstarting\s+with\s+zero\s+at\s+an\s+admissible\b", "algorithmic DP/BFS search-script blood-trail leaked into physics prose; state the mathematical power-counting/grading theorem directly (C140)"),
]
FWD_CALC_DEPS = [
    (r"\bderived\s+in\s+(?:Section|Appendix)\s+[\dA-Z\\]", "forward calculation dependency ('derived in Section/Appendix ...'); derive needed coefficients before plugging them into a calculation (C140)"),
    (r"\bChoose\s+the\s+[^.;]{1,50}\s+in\s+the\s+appendix\b", "forward dependency dumping core definition to appendix ('Choose the ... in the appendix'); define the core construction in the main body where used (C140)"),
    (r"\bIn\s+the\s+gauge\s+interpolation\s+below\b|\bin\s+the\s+construction\s+below\b", "forward calculation dependency ('... below'); introduce the interpolation/construction before computing with its formulas (C140)"),
]
HEDGES = [r"\bwe (?:stress|emphasize|emphasise|remark|caution|warn)\b", r"\bit (?:is|should be) (?:important|worth) (?:to )?(?:note|stress|emphasi[sz]e)",
          r"\bnote that\b", r"\bof course\b", r"\bclearly\b", r"\bobviously\b", r"\btrivially\b", r"\bit should be noted\b",
          r"\bcareful(?:ly)?\b", r"\bsubtle(?:ty)?\b", r"\bindeed\b", r"\bin fact\b", r"\bactually\b", r"\bnaturally\b"]
COUNT_NOUNS = r"(?:components?|pairs?|classes|diagrams?|graphs?|terms?|monomials?|checks?|cases?|integrals?|coefficients?|entries|tests?|configurations?|patterns?|structures?|identities|equations|operators|channels|words|letters|vertices|coordinates?|species|families|generators?|ghosts?|constraints?|antifields?|networks?)"
SPELLED = r"(?:seven|eight|nine|ten|eleven|twelve|thirteen|fourteen|fifteen|sixteen|seventeen|eighteen|nineteen|twenty|thirty|forty|fifty|hundred|thousand)"

DEFAULT_JARGON = [r"\bpAQFT\b", r"\bKan complex", r"\bsimplicial\b", r"\\infty-groupoid|∞-groupoid|infinity-groupoid",
                  r"\bhomotopy transfer\b", r"\bstrong deformation retract", r"\bhomological perturbation", r"\beffective famil",
                  r"\bBogoliubov map", r"\bSt(?:ü|\\\"u|\\\"\{u\})ckelberg", r"\bprescription change", r"\bdg[- ](?:algebra|module|Lie|pair)",
                  r"L_\\infty|L_\{\\infty\}|\bL-infinity\b", r"\boperad", r"\bfactorization algebra", r"\bquasi-isomorphi",
                  r"\bmorphism of", r"\bfunctor", r"\bcolimit|\blimit of the system", r"\bsheaf|\bsheaves", r"\bcochain complex"]

STD_MACRO_BODY = re.compile(
    r"^\s*\\(?:mathbb\{[RCZQNPHF]\}|mathrm\{(?:i|e|d|T|SU|SO|Sp|Spin|U|O|GL|SL|PSU|PGL|Ad|ad|id|tr|Tr|BPS|Obs)\}|operatorname\*?\{[^{}]+\}|varepsilon|bar\{\\partial\})\s*$"
)


def preamble_macros(pre: str) -> dict[str, str]:
    macros: dict[str, str] = {}
    for m in re.finditer(r"\\(?:re)?(?:newcommand|providecommand|DeclareMathOperator)\*?\{?\\([A-Za-z]+)\}?(\[\d\])?\{(.*)", pre):
        if m.group(2):
            continue
        name, body = m.group(1), m.group(3)
        depth, j = 1, 0
        while j < len(body) and depth:
            depth += {"{": 1, "}": -1}.get(body[j], 0)
            j += 1
        macros[name] = body[: j - 1]
    return macros


DEF_CUE = re.compile(r":=|\\coloneqq|\\equiv|\\eqqcolon|=:|\b(?:denote[sd]?|define[sd]?|we write|we call|is called|let\s|set\s|be the|stands for|introduce)\b", re.I)


# --------------------------------------------------------------------------- audit


@dataclass
class Item:
    cat: str
    pts: float
    where: str
    msg: str
    sub: str = ""


@dataclass
class Report:
    items: list[Item] = field(default_factory=list)

    def add(self, cat, pts, where, msg, sub=""):
        self.items.append(Item(cat, pts, where, msg, sub))


def audit(main: pathlib.Path, story: list[dict] | None, math_files: list[str], skip_files: list[str],
          jargon: list[str], fwd_ignore: set[str]) -> tuple[dict, Report]:
    lines, pre = expand(main)
    rep = Report()
    paras = paragraphs(lines)
    body = [p for p in paras if not any(p.file.startswith(s) for s in skip_files)]
    prose = [p for p in body if p.kind == "prose"]
    prose_like = [p for p in body if p.kind in ("prose", "display") and p.ptext.strip()]

    # ---------------- L: detail leaks
    for p in prose_like:
        txt = p.ptext
        where = f"{p.file}:{p.start}"
        for pat, lab in PROVENANCE:
            for m in re.finditer(pat, txt, re.I):
                rep.add("L", 1.5, where, f"{lab}: '{m.group(0)}'", "prov")
        for pat, lab in FWD_CALC_DEPS:
            for m in re.finditer(pat, txt, re.I):
                rep.add("L", 2.0, where, f"{lab}: '{m.group(0)}'", "fwd")
        plain = re.sub(r"\$(\d+)\$", r"\1", txt)
        plain = re.sub(r"\$[^$]*\$", " ", plain)
        plain = re.sub(r"\\(?:ref|eqref|cite)\{[^}]*\}", " ", plain)
        for m in re.finditer(r"(?<![\w\\{(=^_.\-/])(\d{2,})\s+(?:[a-z\-]+\s+)?" + COUNT_NOUNS + r"\b", plain):
            rep.add("L", 1.0, where, f"raw count in prose: '{m.group(0)}' (say what the set is, not how many)", "count")
        for m in re.finditer(r"\b" + SPELLED + r"(?:[- ][A-Za-z]+){0,2}[- ]" + COUNT_NOUNS + r"\b", plain, re.I):
            rep.add("L", 0.5, where, f"enumeration-size detail: '{m.group(0)}'", "count")
        nh = sum(len(re.findall(h, plain, re.I)) for h in HEDGES)
        if nh >= 2:
            rep.add("L", 0.5 * (nh - 1), where, f"{nh} hedges/defensive cues in one paragraph", "hedge")
        for m in re.finditer(r"\(([^()]{0,800})\)", plain):
            w = len(plain_words(m.group(1)))
            if w > 22:
                rep.add("L", 0.75, where, f"parenthetical aside of {w} words; make it a sentence or drop it", "aside")

    # counts hidden in captions and formal-block titles
    for p in body:
        for m in re.finditer(r"\\caption\{|\\begin\{(?:theorem|proposition|lemma|corollary|definition|example|remark)\}\[", p.text):
            seg = p.text[m.end(): m.end() + 400]
            seg = re.sub(r"\$[^$]*\$", " ", seg)
            for mm in re.finditer(r"\b" + SPELLED + r"(?:[- ][A-Za-z]+){0,2}[- ]" + COUNT_NOUNS + r"\b", seg, re.I):
                rep.add("L", 0.5, f"{p.file}:{p.start}", f"enumeration-size detail in caption/title: '{mm.group(0)}'", "count")

    macros = preamble_macros(pre)
    cand = {n for n, b in macros.items()
            if not STD_MACRO_BODY.match(b) and n not in fwd_ignore and len(n) > 1
            and not re.match(r"^(?:text|math|bf|it|rm|sf|tt|em|ref|cite|label|eq|fig|sec|tab|app)", n)
            and n not in {"section", "subsection", "subsubsection", "paragraph", "subparagraph", "chapter", "part",
                          "maketitle", "thanks", "footnote", "caption", "item", "emph", "url", "href"}}
    first_body_file = next((ln.file for ln in lines if "abstract" not in ln.env and ln.text.strip()), "")
    first_use: dict[str, int] = {}
    first_def: dict[str, int] = {}
    for i, ln in enumerate(lines):
        if any(ln.file.startswith(s) for s in skip_files):
            continue
        for n in cand:
            tok_pat = r"\\" + n + r"(?![A-Za-z])"
            if re.search(tok_pat, ln.text):
                first_use.setdefault(n, i)
                if n not in first_def:
                    local_def = (
                        bool(re.search(tok_pat + r"[^$=;]{0,35}(?::=|\\coloneqq|\\equiv)", ln.text))
                        or bool(re.search(r"(?::=|\\coloneqq|=:)[^$=;]{0,35}" + tok_pat, ln.text))
                        or bool(
                            re.search(
                                r"\b(?:groups?|algebras?|spaces?|bundles?|sheaves|sheaf|complex(?:es)?|representations?|modules?|fields?|"
                                r"potentials?|superpotentials?|actions?|functionals?|lagrangians?|fermions?|ghosts?|antighosts?|operators?|"
                                r"differentials?|supercharges?|variations?|projections?|inclusions?|retractions?|propagators?|homotopies|homotopy|"
                                r"maps?|morphisms?|couplings?|charges?|gradings?|matrices|matrix|brackets?|anomalies|anomaly|sections?|lifts?|"
                                r"families|family|sets?|manifolds?|cones?|simplices|simplex|chambers?|denote[sd]?|define[sd]?|"
                                r"write|call(?:ed)?|let|set|introduce[sd]?|where)\b[^.;]{0,75}" + tok_pat,
                                ln.text,
                                re.I,
                            )
                        )
                        or bool(set(ln.env) & {"definition"})
                    )
                    if local_def:
                        first_def[n] = i
    for n, i in sorted(first_use.items(), key=lambda kv: kv[1]):
        d = first_def.get(n)
        ln = lines[i]
        in_front = ("abstract" in ln.env) or (ln.file == first_body_file)
        if d is None:
            if in_front:
                rep.add("L", 1.5, f"{ln.file}:{ln.no}", f"\\{n} used in front matter without an explicit defining clause (C102)", "fwd")
            continue
        if (in_front and d > i) or (d - i > 15):
            lnd = lines[d]
            rep.add("L", 1.0, f"{ln.file}:{ln.no}", f"\\{n} used before its defining line {lnd.file}:{lnd.no}", "fwd")

    # Forward \eqref check in body prose (> 25 lines ahead of \label, excluding figure panels/captions and skipped conventions files)
    lbl_pos: dict[str, int] = {}
    for i, ln in enumerate(lines):
        for m in re.finditer(r"\\label\{([^}]+)\}", ln.text):
            lbl_pos.setdefault(m.group(1), i)
    for i, ln in enumerate(lines):
        if any(ln.file.startswith(s) for s in skip_files) or (set(ln.env) & FIGURE) or "\\captionof{figure}" in ln.text:
            continue
        for m in re.finditer(r"\\eqref\{([^}]+)\}", ln.text):
            k = m.group(1)
            lp = lbl_pos.get(k)
            if lp is not None and not any(lines[lp].file.startswith(s) for s in skip_files):
                if lp - i > 25 and not re.search(r"§\\ref\{|(?:Section|Subsection|Appendix|Theorem|Proposition|Lemma)~\\ref\{", ln.text):
                    rep.add("L", 1.0, f"{ln.file}:{ln.no}", f"forward \\eqref{{{k}}} appears {lp - i} lines before its \\label at {lines[lp].file}:{lines[lp].no}", "fwd")

    # ---------------- N: notation economy & irreducibility (C98-C100)
    sym_lhs_re = re.compile(
        r"(?:^|[$,;{\s(&]|\\qquad|\\quad)(?<![=+\-\times])"
        r"((?:\\(?:mathcal|mathscr|mathfrak|widetilde|widehat|bar|hat|check)\{[A-Za-z]+\}|\\[A-Za-z]+|[A-Za-z])"
        r"(?:_\{[^{}]{1,28}\}|_[A-Za-z0-9\\+-]|\^\{[^{}]{1,24}\}|\^[A-Za-z0-9\\'+-]|\([A-Za-z0-9,\\'\s+-]{1,18}\)){0,4})"
        r"\s*(?::=|\\coloneqq)\s*([^,;\\\n$]{1,95})"
    )
    rdef_re = re.compile(r"([^,;\\\n$]{1,80}?)\s*(?:=:|\\eqqcolon)\s*([\\A-Za-z0-9_{}^']{1,35})")
    std_phys_heads = {
        "W", "\\Wb", "\\overline{W}", "\\Omega", "\\chi", "\\Delta", "Q", "s", "\\hat{s}", "d", "R",
        "S", "K", "P", "C", "D", "F", "G", "B", "E", "V", "Z", "O", "J", "Y", "\\Psi", "\\Phi", "\\Xi", "\\Sigma",
        "\\beta", "\\gamma", "\\kappa", "\\lambda", "\\bar{\\lambda}", "\\psi", "\\hat{\\psi}", "\\phi", "\\bar{\\phi}",
        "\\ghc", "\\ghb", "\\iota", "\\pi", "\\rho", "\\tau", "\\mu", "\\nu", "a", "b", "p", "x", "y", "z", "h",
        "\\mathcal{L}", "\\mathcal{A}", "\\mathcal{D}", "\\mathcal{O}", "\\mathcal{W}", "\\mathcal{T}",
        "\\mathcal{M}", "\\mathcal{G}", "\\mathcal{K}", "\\mathcal{S}", "\\mathcal{V}", "\\mathcal{N}",
        "\\widehat{\\mathcal{N}}", "\\mathcal{F}", "\\Pi", "\\BPS", "\\ff", "\\Wmarg", "\\widetilde{K}",
        "\\QBV", "\\QGF", "\\QLF", "\\Qstd", "\\Qmid", "\\Qsplit", "\\Qholb", "\\Qinb", "\\Qoutb", "\\Qacb",
        "\\Pac", "\\PacZ", "\\Phol", "\\Khol", "\\Dhol", "\\Ehol", "\\Eac", "\\Ihol", "\\Ttwist", "\\Oloc",
        "\\SfreeBV", "\\SsusyBV", "\\dsusy", "\\fpp", "\\fhat", "\\shol", "\\dbar", "\\delta", "\\dP",
    }
    defs_seen: list[tuple[int, Line, str, str, str]] = []
    for idx, ln in enumerate(lines):
        if any(ln.file.startswith(s) for s in skip_files) or (set(ln.env) & SKIP_ENVS):
            continue
        for m in sym_lhs_re.finditer(ln.text):
            tok, rhs_raw = m.group(1).strip(), m.group(2).strip()
            if re.match(r"^[A-Za-z]\^[234]$", tok):  # e.g. p^2 := ...
                continue
            defs_seen.append((idx, ln, tok, rhs_raw, "fwd"))
        for m in rdef_re.finditer(ln.text):
            defs_seen.append((idx, ln, m.group(2).strip(), m.group(1).strip(), "rev"))

    # Natural-language symbol introductions & multi-meaning collision detector (C140):
    # Catches authors who evade ':=' / macro budgets by typing 'Write T for ...', 'Set r = ...',
    # 'Let p be ...', 'Denote ... by s_0', 'Use z_i as ...', 'Put q = ...' and reusing bare letters.
    nl_bind_pats = [
        re.compile(r"\b(?:Write|Use)\s+\$([A-Za-z](?:_\{?[A-Za-z0-9\\]+\}?)?)\$\s+(?:for|as|to\s+denote)\s+([^.;\n]{4,70})", re.I),
        re.compile(r"\b(?:Let)\s+\$([A-Za-z](?:_\{?[A-Za-z0-9\\]+\}?)?)\$\s+(?:be|denote)\s+([^.;\n]{4,70})", re.I),
        re.compile(r"\b(?:Set|Put)\s+\$([A-Za-z](?:_\{?[A-Za-z0-9\\]+\}?)?)\s*=\s*([^$\n]{2,50})\$", re.I),
        re.compile(r"\bDenote\s+([^.;\n]{4,60}?)\s+by\s+\$([A-Za-z](?:_\{?[A-Za-z0-9\\]+\}?)?)\$", re.I),
    ]
    nl_bindings: dict[str, list[tuple[str, str]]] = {}
    nl_total_distinct: set[str] = set()
    for ln in lines:
        if any(ln.file.startswith(s) for s in skip_files) or (set(ln.env) & SKIP_ENVS) or (set(ln.env) & FIGURE):
            continue
        for pi, pat in enumerate(nl_bind_pats):
            for m in pat.finditer(ln.text):
                sym, desc = (m.group(2).strip(), m.group(1).strip()) if pi == 3 else (m.group(1).strip(), m.group(2).strip())
                base = sym.split("_")[0]
                nl_total_distinct.add(sym)
                # Normalize description to detect genuinely distinct roles on the same bare letter
                norm_desc = " ".join(re.findall(r"[a-z]{3,}", desc.lower())[:5])
                if norm_desc:
                    nl_bindings.setdefault(base, []).append((f"{ln.file}:{ln.no}", f"{sym} -> {desc[:45]}"))

    def _roles_distinct(entries: list[tuple[str, str]]) -> list[tuple[str, str]]:
        # Keep entries whose core content words have < 0.5 Jaccard overlap with previously kept roles
        kept: list[tuple[str, str, set[str]]] = []
        stop = {"the", "for", "and", "with", "that", "this", "from", "into", "over", "each", "two", "one"}
        for loc, desc in entries:
            rhs = desc.split("->", 1)[-1]
            ws = {w for w in re.findall(r"[a-z]{3,}", rhs.lower()) if w not in stop}
            if not ws:
                continue
            if all(len(ws & kws) / max(1, len(ws | kws)) < 0.35 for _, _, kws in kept):
                kept.append((loc, desc, ws))
        return [(loc, desc) for loc, desc, _ in kept]

    for base, entries in sorted(nl_bindings.items()):
        if len(base) != 1 or base in {"i", "j", "k", "n", "a", "b", "c"}:
            continue
        distinct_roles = _roles_distinct(entries)
        if len(distinct_roles) >= 2:
            sample = "; ".join(f"{loc} ({d})" for loc, d in distinct_roles[:3])
            rep.add(
                "N",
                min(4.0, 1.5 * (len(distinct_roles) - 1)),
                distinct_roles[0][0],
                f"symbol collision: bare letter '{base}' assigned {len(distinct_roles)} distinct meanings across the paper: {sample} (C140)",
                "coll",
            )

    distinct_defs = {re.split(r"\(", tok)[0] for _, _, tok, _, _ in defs_seen} | nl_total_distinct
    n_custom_defs = len(distinct_defs) + len(cand)
    if n_custom_defs > 145:
        rep.add("N", round(min(4.0, 0.12 * (n_custom_defs - 145)), 2), "global",
                f"high total custom-notation count ({len(distinct_defs)} distinct introduced symbols + {len(cand)} custom macros = {n_custom_defs}; target <= 145)", "budget")

    for idx, ln, tok, rhs, mode in defs_seen:
        where = f"{ln.file}:{ln.no}"
        hm = re.match(r"^(\\(?:mathcal|mathscr|mathfrak|widetilde|widehat|bar|hat|check)\{[A-Za-z]+\}|\\[A-Za-z]+|[A-Za-z])", tok)
        if not hm:
            continue
        head = hm.group(1)
        # 1. Collisions with core global symbols
        if (re.match(r"^P$", tok) and not re.search(r"h\\otimes", rhs)) or re.match(r"^S$", tok) \
                or re.match(r"^s_[12]\s*\(t\)", tok) or re.match(r"^\\ff\s*\^", tok) \
                or re.match(r"^\\(?:cR|mathcal\{R\})_", tok):
            rep.add("N", 2.0, where, f"colliding symbol redefinition '{tok} := {rhs[:38]}' (collides with core global symbol)", "coll")
            continue
        # 2. Reducible single-letter / ad-hoc aliases (u, v, q_0, M_1, \zeta_n, \Pi := \iota\pi, \mathcal{Z}, etc.)
        if mode == "rev" or head not in std_phys_heads \
                or re.match(r"^(?:[uv]_\{?\\dot|\\varepsilon_\+|\\Pi$|\\zeta\b|\\zeta_(?:n|1|2|L)|q_[01]$|M_[123]$|\\rho_\{\\mathrm\{DR\}\}|H_0\(|H_3\^|K_3\^)", tok):
            rep.add("N", 1.5, where, f"reducible or ad-hoc alias '{tok} := {rhs[:38]}' (express directly in standard symbols)", "alias")
            continue
        # 3. Unused / single-use shorthand & scope check
        has_word_sub = bool(re.search(r"\\(?:mathrm|text|textrm)\{[A-Za-z]{2,}\}", tok))
        stem = re.split(r"\(", tok)[0]
        if len(stem) >= 2 and not has_word_sub and "Background Card" not in ln.text and "summaryblock" not in set(ln.env):
            pat = re.compile(re.escape(stem) + r"(?![A-Za-z])")
            use_idxs = [j for j in range(idx + 1, len(lines)) if pat.search(lines[j].text)]
            if len(use_idxs) == 0 and len(re.sub(r"\s+", "", rhs)) <= 50 and head not in {"Q", "s", "d", "\\beta", "\\gamma", "\\BPS", "a", "b"}:
                rep.add("N", 1.0, where, f"one-off definition '{tok} :=' never referenced afterward; inline directly", "dead")
            elif 1 <= len(use_idxs) <= 2 and (use_idxs[-1] - idx) > 70 and head not in {r"\\" + c for c in cand} and head not in {"S", "Q", "s", "d", "R", "C", "K", "x"}:
                rep.add("N", 1.0, where, f"low-use shorthand '{tok}' ({len(use_idxs)} uses across {use_idxs[-1]-idx} lines) escapes local scope", "scope")

    # 4. Minimal / closest-to-physics notation in Background Cards & preliminaries (C128) + loop-subscript & operator purity (C129)
    slavnov_hits: list[str] = []
    for ln in lines:
        if r"\bibitem" not in ln.text and re.search(r"\bSlavnov", ln.text, re.I):
            slavnov_hits.append(f"{ln.file}:{ln.no}")
        if any(ln.file.startswith(s) for s in skip_files) or (set(ln.env) & SKIP_ENVS):
            continue
        if re.search(r"\$\((?:C\s*,\s*D|V\s*,\s*\\delta_0|W\s*,\s*d_0)\)\$|\b(?:cochain\s+)?complex\s+\$\((?:C|V|W)\s*,", ln.text):
            rep.add("N", 1.5, f"{ln.file}:{ln.no}",
                    "abstract placeholder notation collides with physical fields (C/D/V/W); use minimal physics-aligned symbols such as (\\mathfrak{F}, s) or (\\mathcal{E}, \\delta_0)",
                    "phys_not")
        if re.search(r"\bs_4\b|\bS_4\b|\bs_d\b|\\mathcal\{O\}_d\b|\\mathcal\{O\}_\{[^}]*,d\}|\\fhat\{\}_\{?d|\bE_\{\\(?:mathcal\{O\}|fhat|bar|hat|ghc)", ln.text):
            rep.add("N", 1.5, f"{ln.file}:{ln.no}",
                    "loop-vs.-dimension subscript collision or redundant DR operator wrapper ('s_4/S_4/s_d', '\\mathcal{O}_d', 'E_{\\mathcal{O}}'); use loop-graded (S, s_0), {S_d, -}_d, and bare \\mathcal{O} directly (C129)",
                    "dr_not")
        if ("dr_oneloop" in ln.file or "ch03" in ln.file) and re.search(r"\\mathcal\{[XY]\}", ln.text):
            rep.add("N", 1.5, f"{ln.file}:{ln.no}",
                    "generic script placeholder '\\mathcal{X} / \\mathcal{Y}' in DR chapter; evaluate concretely on physical letters (\\ghc^A, \\fhat{}_B, \\bar{\\phi}_I, \\hat{\\psi}_+{}^I) (C130)",
                    "dr_xy")
    if len(slavnov_hits) > 1:
        rep.add("L", 2.0, ", ".join(slavnov_hits[:4]),
                f"'Slavnov--Taylor' repeated {len(slavnov_hits)} times (> 1 max); state equivalence with {{S_tot, S_tot}} once and use BV master-equation language thereafter (C129)",
                "slavnov")

    # ---------------- M: communication mode
    run_words, run_start = 0, None
    walls = 0
    prev_file = None
    for p in body:
        if p.file != prev_file:
            run_words, run_start = 0, None
            prev_file = p.file
        if p.file.startswith(("ch00", "ch01", "ch10")) or p.kind == "skip":
            run_words, run_start = 0, None
            continue
        if p.kind == "prose" and not re.match(r"\s*\\(sub)*section", p.text):
            w = len(plain_words(strip_footnotes(p.text)))
            if run_start is None:
                run_start = p
            run_words += w
            if run_words >= 380:
                walls += 1
                rep.add("M", 1.5, f"{run_start.file}:{run_start.start}-{p.end}",
                        f"word wall: {run_words} words of prose with no display equation or figure", "wall")
                run_words, run_start = 0, None
        elif p.kind in ("display", "figure", "table") or re.search(r"\\begin\{(?:definition|theorem|proposition|lemma|corollary|example)\}", p.text):
            run_words, run_start = 0, None
    for p in prose:
        main_txt = strip_footnotes(p.text)
        nm = inline_math_count(main_txt)
        sents = max(1, len(re.findall(r"[.!?](?:\s|$)", re.sub(r"\$[^$]*\$", "x", main_txt))))
        if nm >= 14 and nm / sents >= 2.5:
            rep.add("M", 0.75, f"{p.file}:{p.start}", f"inline-math soup ({nm} inline formulas, {nm / sents:.1f} per sentence); promote the key relation to a display", "soup")
    for idx_ln, ln in enumerate(lines):
        if any(ln.file.startswith(s) for s in skip_files) or (set(ln.env) & SKIP_ENVS):
            continue
        m_fm = re.match(r"\s*\\begin\{(lemma|proposition|theorem|corollary)\}", ln.text)
        if m_fm:
            j = idx_ln - 1
            while j >= 0 and lines[j].file == ln.file and not lines[j].text.strip():
                j -= 1
            prev_txt = lines[j].text.strip() if (j >= 0 and lines[j].file == ln.file) else ""
            if re.search(r"\\end\{(?:proof|lemma|proposition|theorem|corollary|definition|remark|summaryblock|itemize|enumerate)\}$", prev_txt):
                rep.add("M", 1.5, f"{ln.file}:{ln.no}",
                        f"unbridged \\begin{{{m_fm.group(1)}}} right after '{prev_txt[-28:]}'; add a motivating prose bridge explaining why this claim is needed",
                        "bridge")
    figs = [p for p in body if p.kind == "figure" and "\\caption" in p.text]
    disp_idx = [p.idx0 for p in body if p.kind == "display"]
    paired = 0
    for f in figs:
        near = any(abs(d - f.idx0) <= 18 or abs(d - f.idx1) <= 18 for d in disp_idx)
        cites_eq = "\\eqref" in f.text or re.search(r"\$[^$]*[=\\][^$]*\$", f.text)
        if near and cites_eq:
            paired += 1
    if figs:
        frac = paired / len(figs)
        if frac < 0.6:
            rep.add("M", round(6 * (0.6 - frac) / 0.6, 2), "global",
                    f"{paired}/{len(figs)} figures paired with an equation (target 60%): put the formula the figure explains next to it and in the caption", "pair")
    flen: dict[str, int] = {}
    ffig: dict[str, int] = {}
    for ln in lines:
        if any(ln.file.startswith(s) for s in skip_files):
            continue
        flen[ln.file] = flen.get(ln.file, 0) + 1
    for f in figs:
        ffig[f.file] = ffig.get(f.file, 0) + 1
    for fn, n in flen.items():
        if n >= 250 and ffig.get(fn, 0) == 0 and not fn.startswith(("ch00", "ch01", "ch10")):
            rep.add("M", 2.0, fn, f"{n} source lines without a single figure", "cover")
        elif n >= 600 and ffig.get(fn, 0) < n // 400:
            rep.add("M", 1.0, fn, f"{n} source lines with {ffig.get(fn, 0)} figures (target one per 400 lines)", "cover")

    # Telegraphic stub-heading fragmentation check & uncaptioned body tables (C140)
    mini_head_re = re.compile(
        r"^\s*(?:\\subsection\*|\\subsubsection\*|\\paragraph|\\subhead|\\topic|\\minisec|\\parhead|\\blockhead)\s*\{"
        r"|^\s*\\noindent\s*(?:\\textcolor\{[^}]+\}\s*\{\s*\\textbf|\\textbf\{\\textcolor|\{\\color\{)"
    )
    mini_by_file: dict[str, list[int]] = {}
    for ln in lines:
        if any(ln.file.startswith(s) for s in skip_files) or (set(ln.env) & SKIP_ENVS):
            continue
        if mini_head_re.search(ln.text):
            mini_by_file.setdefault(ln.file, []).append(ln.no)
    for fn, lnos in mini_by_file.items():
        if len(lnos) >= 6:
            gaps = sorted(b - a for a, b in zip(lnos, lnos[1:]))
            med_gap = gaps[len(gaps) // 2] if gaps else 999
            if med_gap <= 18:
                rep.add(
                    "M",
                    2.5,
                    fn,
                    f"telegraphic fragmentation: {len(lnos)} unnumbered/custom mini-headings (median gap {med_gap} lines); use standard arXiv numbered subsections with cohesive derivations (C140)",
                    "frag",
                )
    for p in body:
        if p.kind == "table" and "\\caption" not in p.text and not any(p.file.startswith(s) for s in ("app", "appendix")):
            rep.add("M", 0.75, f"{p.file}:{p.start}", "uncaptioned/unnumbered tabular block in main body; wrap in a numbered table with \\caption and \\label (C140)", "pair")

    # ---------------- S: story
    story_score = None
    if story:
        ok = 0
        for el in story:
            files = el.get("files") or [None]
            win = int(el.get("window", 40))
            pats = [re.compile(x, re.I | re.S) for x in el["all"]]
            found = False
            for fpref in files:
                sel = [ln for ln in lines if fpref is None or ln.file.startswith(fpref)]
                for s in range(0, max(1, len(sel) - 1), max(1, win // 4)):
                    chunk = "\n".join(x.text for x in sel[s:s + win])
                    if all(p.search(chunk) for p in pats):
                        found = True
                        break
                if found:
                    break
            if found:
                ok += 1
            else:
                rep.add("S", 15.0 / len(story), el.get("files", ["anywhere"])[0] or "anywhere",
                        f"story element missing: [{el['id']}] {el['claim']}")
        story_score = 15.0 * ok / len(story)

    # ---------------- J: jargon placement
    jpat = [re.compile(j, re.I) for j in jargon]
    for p in prose:
        if any(p.file.startswith(m) for m in math_files):
            continue
        if "Background Card" in p.text or "summaryblock" in set(lines[p.idx0].env):
            continue
        hits = [m.group(0) for jp in jpat for m in jp.finditer(p.text)]
        if len(hits) >= 2:
            rep.add("J", 1.0 if len(hits) < 4 else 2.0, f"{p.file}:{p.start}",
                    f"formal-framework vocabulary outside the foundations chapter: {', '.join(sorted(set(hits)))}")

    caps = {"L": 25.0, "N": 20.0, "M": 25.0, "S": 15.0, "J": 15.0}
    scores = {}
    for c, cap in caps.items():
        if c == "S" and story_score is not None:
            scores[c] = round(story_score, 2)
            continue
        if c == "S":
            scores[c] = None
            continue
        ded = 0.0
        subs = {it.sub for it in rep.items if it.cat == c}
        for sb in subs:
            dsub = sum(it.pts for it in rep.items if it.cat == c and it.sub == sb)
            ded += min(dsub, SUBCAPS.get((c, sb), cap))
        scores[c] = round(max(0.0, cap - ded), 2)
    have = {c: v for c, v in scores.items() if v is not None}
    total = sum(have.values()) * 100.0 / sum(caps[c] for c in have)
    return {"total": round(total, 1), "categories": scores, "n_items": len(rep.items)}, rep


SUBCAPS = {("L", "prov"): 25.0, ("L", "count"): 6.0, ("L", "hedge"): 5.0, ("L", "aside"): 4.0, ("L", "fwd"): 12.0,
           ("N", "coll"): 12.0, ("N", "alias"): 10.0, ("N", "dead"): 6.0, ("N", "scope"): 6.0, ("N", "budget"): 4.0,
           ("M", "wall"): 10.0, ("M", "soup"): 6.5, ("M", "pair"): 5.0, ("M", "cover"): 3.5, ("M", "frag"): 6.0, ("J", ""): 15.0}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("main_tex", type=pathlib.Path)
    ap.add_argument("--story", type=pathlib.Path)
    ap.add_argument("--math-files", default="", help="comma-separated file-stem prefixes where formal vocabulary belongs")
    ap.add_argument("--skip-files", default="", help="comma-separated file-stem prefixes to skip (e.g. conventions appendix)")
    ap.add_argument("--jargon", type=pathlib.Path, help="JSON list of regexes replacing the default jargon list")
    ap.add_argument("--fwd-ignore", default="", help="comma-separated macro names exempt from the forward-use check")
    ap.add_argument("--json", type=pathlib.Path)
    ap.add_argument("--max-items", type=int, default=400)
    a = ap.parse_args()
    story = json.loads(a.story.read_text()) if a.story else None
    jargon = json.loads(a.jargon.read_text()) if a.jargon else DEFAULT_JARGON
    split = lambda s: [x.strip() for x in s.split(",") if x.strip()]
    res, rep = audit(a.main_tex, story, split(a.math_files), split(a.skip_files), jargon, set(split(a.fwd_ignore)))
    names = {"L": "Detail leaks", "N": "Notation economy", "M": "Communication mode", "S": "Story", "J": "Jargon placement"}
    caps = {"L": 25, "N": 20, "M": 25, "S": 15, "J": 15}
    print("=" * 78)
    print(f"STRICT READER AUDIT: {res['total']:.1f} / 100   ({res['n_items']} findings)")
    print("=" * 78)
    for c, v in res["categories"].items():
        print(f"  [{c}] {names[c]:<20} " + ("not scored (no --story)" if v is None else f"{v:5.1f} / {caps[c]}"))
    print("-" * 78)
    for it in sorted(rep.items, key=lambda x: (x.cat, -x.pts))[: a.max_items]:
        print(f"  [{it.cat} -{it.pts:.2f}] {it.where}: {it.msg}")
    if a.json:
        a.json.write_text(json.dumps({**res, "items": [it.__dict__ for it in rep.items]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
