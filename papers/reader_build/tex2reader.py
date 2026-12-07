#!/usr/bin/env python3
"""Convert one companion paper (a LaTeX folder) into Academic Narrated Reader document JSON.

    tex2reader.py PAPER_DIR --out OUT_DIR [--companion-readers MAP.json] [--no-figures]

Writes, inside OUT_DIR only (never inside PAPER_DIR):
  document.json          reader document {id, title, sourceUrl, pagination, blocks}
  figures/*.png          rasterized TikZ figures, \\includegraphics figures and table pictograms
  coverage.json          printed objects in main.pdf/main.aux versus blocks in document.json
  katex-check.json       strict KaTeX render of every formula (throwOnError, strict 'ignore')
  conversion-report.json warnings, special handling, label map, companion pointers
  source-snapshot.tex    the expanded, comment-stripped source the blocks were built from

Block order, wording, notation and hierarchy follow the LaTeX source. Printed numbers are
recomputed from the source (section, equation, theorem, figure, table, footnote counters with
\\numberwithin{...}{section}) and checked against main.aux and the PDF's named destinations.
Block ids are deterministic: <prefix>-<label> where a \\label exists, otherwise a hash of the
block's own LaTeX, so a rebuild after edits elsewhere keeps the ids.
"""
from __future__ import annotations

import argparse
import hashlib
import html
import json
import os
import re
import shutil
import subprocess
import sys
from array import array
from pathlib import Path

REPO = 'https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams'
BLOB = REPO + '/blob/main/'
PAPERS = {'I': ('I_circuits', 'p1', 'htfd-paper-i-circuits'),
          'II': ('II_supercharges', 'p2', 'htfd-paper-ii-supercharges'),
          'III': ('III_holography', 'p3', 'htfd-paper-iii-holography')}
HCHG = '#a3271f'            # red marks of gauge-path parameters (author convention C136)
TEXTSIZE_PT = 8.0           # \scriptsize at 11pt: table pictograms are drawn at this size
SPLITTER_ABBREV = {'e.g', 'i.e', 'cf', 'c.f', 'w.r.t', 'r.h.s', 'l.h.s', 'vs', 'viz', 'resp', 'fig', 'figs', 'eq', 'eqs',
                   'ex', 'exs', 'app', 'apps', 'sec', 'secs', 'sect', 'sects', 'ch', 'chap', 'chaps', 'vol', 'no', 'nos',
                   'dr', 'mr', 'mrs', 'ms', 'prof', 'st', 'approx', 'ref', 'refs', 'pp', 'p', 'v'}
WORD_JOINER = '\u2060'
LINE_STYLE_WORDS = {'fglu': 'gluon line', 'ffer': 'fermion line', 'fbos': 'boson line', 'fhol': 'holomorphic line',
                    'fcon': 'contact line', 'faux': 'auxiliary line', 'fgho': 'ghost line', 'fghoa': 'ghost line',
                    'fcut': 'cut line', 'fins': 'operator insertion', 'fvtx': 'vertex', 'fxileg': 'xi leg'}

CW = re.compile(r'\\([A-Za-z@]+)')
CAPTION = re.compile(r'\\caption(?:of\s*\{(?:table|figure)\})?(?![A-Za-z@])')


class ConversionError(Exception):
    pass


SCRIPT_CAPS = {'B': 'ℬ', 'E': 'ℰ', 'F': 'ℱ', 'H': 'ℋ', 'I': 'ℐ', 'L': 'ℒ', 'M': 'ℳ', 'R': 'ℛ'}
DOUBLE_STRUCK = {'C': 'ℂ', 'H': 'ℍ', 'N': 'ℕ', 'P': 'ℙ', 'Q': 'ℚ', 'R': 'ℝ', 'Z': 'ℤ'}
GREEK = dict(zip('alpha beta gamma delta epsilon zeta eta theta iota kappa lambda mu nu xi pi rho sigma tau phi chi psi omega'.split(),
                 'αβγδεζηθικλμνξπρστφχψω'))


def unicode_math_title(title_html):
    """Replace each $...$ of a title by Unicode when it only uses letters, digits, =, +, -, \\mathcal, \\mathbb and
    Greek letters; return None when some formula cannot be represented."""
    failed = []

    def conv(m):
        t = m.group(1)
        t = re.sub(r'\\mathcal\s*\{([A-Z])\}', lambda k: SCRIPT_CAPS.get(k.group(1), chr(0x1D49C + ord(k.group(1)) - 65)), t)
        t = re.sub(r'\\mathbb\s*\{([A-Z])\}', lambda k: DOUBLE_STRUCK.get(k.group(1), chr(0x1D538 + ord(k.group(1)) - 65)), t)
        t = re.sub(r'\\([a-z]+)', lambda k: GREEK.get(k.group(1), k.group(0)), t)
        t = t.replace('{', '').replace('}', '').replace(' ', '')
        if '\\' in t or '^' in t or '_' in t:
            failed.append(m.group(0))
        return t
    out = re.sub(r'\$([^$]+)\$', conv, title_html)
    out = norm_ws(html.unescape(re.sub(r'<[^>]+>', '', out)))
    return None if failed else out


# --------------------------------------------------------------------------------------------
# Source loading: comment stripping with a per-character source map, \input expansion
# --------------------------------------------------------------------------------------------

def strip_comments(text):
    """TeX comment semantics: '%' eats the rest of the line, its newline and the next line's indentation.
    Returns (stripped_text, line_numbers) with one 1-based source line per output character."""
    out, lines = [], array('i')
    ended_newline = True
    skip_indent = False
    for ln, line in enumerate(text.split('\n'), 1):
        cut = None
        i = 0
        while i < len(line):
            if line[i] == '\\':
                if line.startswith('\\verb', i) and i + 5 < len(line) and not line[i + 5].isalpha():
                    delim = line[i + 5]
                    end = line.find(delim, i + 6)
                    i = end + 1 if end > 0 else len(line)
                    continue
                i += 2
                continue
            if line[i] == '%':
                cut = i
                break
            i += 1
        content = line if cut is None else line[:cut]
        if skip_indent:
            content = content.lstrip(' \t')
        if cut is not None and not content.strip():
            skip_indent = True               # comment-only line contributes nothing
            continue
        if cut is not None:
            piece = content
            skip_indent = True
            ended = False
        else:
            if not content.strip():
                piece = '\n' if ended_newline else '\n\n'
            else:
                piece = content + '\n'
            skip_indent = False
            ended = True
        out.append(piece)
        lines.extend([ln] * len(piece))
        ended_newline = ended
    return ''.join(out), lines


class Source:
    """The expanded document with a character-level map back to (file, line)."""

    def __init__(self, paper_dir: Path, main='main.tex'):
        self.dir = paper_dir
        self.files = []
        raw = (paper_dir / main).read_text(encoding='utf-8')
        stripped, lines = strip_comments(raw)
        at = stripped.find('\\begin{document}')
        end = stripped.find('\\end{document}')
        if at < 0 or end < 0:
            raise ConversionError('main.tex has no document environment')
        self.raw_preamble = raw[:raw.find('\\begin{document}')]
        self.bbl = paper_dir / (Path(main).stem + '.bbl')
        self.bbl_used = False
        fid = self._file(main)
        # the preamble with its \input files expanded (macros, theorem environments and counters may live there)
        self.preamble, _, _ = self._expand(stripped[:at], lines[:at], fid, 0, preamble=True)
        text, fids, lns = self._expand(stripped[at + len('\\begin{document}'):end],
                                       lines[at + len('\\begin{document}'):end], fid, 0)
        self.text, self.fids, self.lines = text, fids, lns

    def _file(self, name):
        if name not in self.files:
            self.files.append(name)
        return self.files.index(name)

    def _expand(self, text, lines, fid, depth, preamble=False):
        """Expand \\input/\\include; in the body, \\bibliography{...} becomes the bibtex output <main>.bbl
        (the thebibliography environment the PDF prints)."""
        if depth > 8:
            raise ConversionError('\\input nesting too deep')
        out, ofid, oln = [], array('i'), array('i')
        pos = 0
        for m in re.finditer(r'\\(input|include|bibliography)\s*\{([^}]+)\}', text):
            if m.group(1) == 'bibliography' and (preamble or not self.bbl.exists()):
                continue
            out.append(text[pos:m.start()])
            ofid.extend([fid] * (m.start() - pos))
            oln.extend(lines[pos:m.start()])
            name = m.group(2).strip()
            if m.group(1) == 'bibliography':
                path, rel = self.bbl, self.bbl.name
                self.bbl_used = True
            else:
                path = self.dir / (name if name.endswith('.tex') else name + '.tex')
                if not path.exists() and preamble:
                    out.append(text[m.start():m.end()])        # a package-style \input outside the paper folder
                    ofid.extend([fid] * (m.end() - m.start()))
                    oln.extend(lines[m.start():m.end()])
                    pos = m.end()
                    continue
                rel = str(path.relative_to(self.dir))
            sub, sublines = strip_comments(path.read_text(encoding='utf-8'))
            subfid = self._file(rel)
            t, f, l = self._expand(sub, sublines, subfid, depth + 1, preamble)
            out.append(t)
            ofid.extend(f)
            oln.extend(l)
            pos = m.end()
        out.append(text[pos:])
        ofid.extend([fid] * (len(text) - pos))
        oln.extend(lines[pos:])
        return ''.join(out), ofid, oln

    def where(self, offset):
        offset = max(0, min(offset, len(self.text) - 1))
        return self.files[self.fids[offset]], self.lines[offset]


# --------------------------------------------------------------------------------------------
# Low-level scanning helpers
# --------------------------------------------------------------------------------------------

def skip_ws(s, i):
    while i < len(s) and s[i] in ' \t\n\r':
        i += 1
    return i


def read_group(s, i):
    """s[i] == '{'. Return (content, index after the matching brace)."""
    depth, j = 0, i
    while j < len(s):
        c = s[j]
        if c == '\\':
            j += 2
            continue
        if c == '{':
            depth += 1
        elif c == '}':
            depth -= 1
            if depth == 0:
                return s[i + 1:j], j + 1
        j += 1
    raise ConversionError('Unbalanced brace near: ' + s[i:i + 80])


def read_optional(s, i, skip=True):
    j = skip_ws(s, i) if skip else i
    if j < len(s) and s[j] == '[':
        depth, k, nested = 0, j + 1, 0
        while k < len(s):
            c = s[k]
            if c == '\\':
                k += 2
                continue
            if c == '{':
                depth += 1
            elif c == '}':
                depth -= 1
            elif depth == 0 and c == '[':
                nested += 1
            elif depth == 0 and c == ']':
                if nested == 0:
                    return s[j + 1:k], k + 1
                nested -= 1
            k += 1
    return None, i


def read_arg(s, i):
    i = skip_ws(s, i)
    if i >= len(s):
        raise ConversionError('Missing argument')
    if s[i] == '{':
        return read_group(s, i)
    if s[i] == '\\':
        m = re.compile(r'\\([A-Za-z@]+|.)').match(s, i)
        return m.group(0), m.end()
    return s[i], i + 1


def find_env_end(s, i, name):
    """i is just after \\begin{name}...; return (content_end, after_end)."""
    pat = re.compile(r'\\(begin|end)\s*\{' + re.escape(name) + r'\}')
    depth = 1
    for m in pat.finditer(s, i):
        depth += 1 if m.group(1) == 'begin' else -1
        if depth == 0:
            return m.start(), m.end()
    raise ConversionError('Unclosed environment ' + name)


def find_math_end(s, i, closer):
    """Find closer ('$', '$$', '\\)', '\\]') starting at i, skipping escaped characters and braces."""
    j = i
    while j < len(s):
        if s.startswith(closer, j) and not (closer == '$' and s.startswith('$$', j) and False):
            return j
        if s[j] == '\\':
            if s.startswith(closer, j):
                return j
            j += 2
            continue
        j += 1
    raise ConversionError('Unclosed math near: ' + s[i:i + 80])


def split_top(s, sep):
    """Split at top-level row separators ('\\\\') or cell separators ('&'), outside braces,
    nested environments and inline math."""
    parts, depth, envdepth, start, i, inmath = [], 0, 0, 0, 0, False
    while i < len(s):
        c = s[i]
        if c == '\\':
            if s.startswith('\\begin', i):
                envdepth += 1
            elif s.startswith('\\end', i):
                envdepth -= 1
            if sep == '\\\\' and s.startswith('\\\\', i) and depth == 0 and envdepth == 0 and not inmath:
                parts.append(s[start:i])
                j = i + 2
                if j < len(s) and s[j] == '*':
                    j += 1
                k = skip_ws(s, j)
                if k < len(s) and s[k] == '[':
                    _, k2 = read_optional(s, k)
                    j = k2
                start = i = j
                continue
            i += 2
            continue
        if c == '{':
            depth += 1
        elif c == '}':
            depth -= 1
        elif c == '$':
            inmath = not inmath
        elif c == '&' and sep == '&' and depth == 0 and envdepth == 0 and not inmath:
            parts.append(s[start:i])
            start = i + 1
        i += 1
    parts.append(s[start:])
    return parts


def top_level_labels(s):
    """\\label{..} at brace depth 0 and outside nested environments/math."""
    out, depth, envdepth, i = [], 0, 0, 0
    while i < len(s):
        if s.startswith('\\begin', i):
            envdepth += 1
        elif s.startswith('\\end', i):
            envdepth -= 1
        if s.startswith('\\label', i) and depth == 0 and envdepth == 0:
            j = skip_ws(s, i + 6)
            if j < len(s) and s[j] == '{':
                name, _ = read_group(s, j)
                out.append(name.strip())
        c = s[i]
        if c == '\\':
            i += 2
            continue
        if c == '{':
            depth += 1
        elif c == '}':
            depth -= 1
        i += 1
    return out


def sha(text, n=10):
    return hashlib.sha256(text.encode('utf-8')).hexdigest()[:n]


def norm_ws(text):
    return re.sub(r'\s+', ' ', text).strip()


def roman(n, upper=False):
    vals = [(1000, 'm'), (900, 'cm'), (500, 'd'), (400, 'cd'), (100, 'c'), (90, 'xc'), (50, 'l'), (40, 'xl'),
            (10, 'x'), (9, 'ix'), (5, 'v'), (4, 'iv'), (1, 'i')]
    out = ''
    for v, r in vals:
        while n >= v:
            out += r
            n -= v
    return out.upper() if upper else out


def alph(n, upper=False):
    s = chr(ord('a') + n - 1) if 1 <= n <= 26 else str(n)
    return s.upper() if upper else s


# --------------------------------------------------------------------------------------------
# Preamble: macros, theorem environments, boxes, title
# --------------------------------------------------------------------------------------------

class Macro:
    def __init__(self, name, nargs, default, body):
        self.name, self.nargs, self.default, self.body = name, nargs, default, body


def parse_preamble(pre):
    macros, theorems, boxes, info = {}, {}, {}, {}
    i = 0
    defpat = re.compile(r'\\(newcommand|renewcommand|providecommand|DeclareRobustCommand|DeclareMathOperator|def)\b(\*?)')
    while True:
        m = defpat.search(pre, i)
        if not m:
            break
        kind, star = m.group(1), m.group(2)
        j = skip_ws(pre, m.end())
        try:
            if kind == 'def':
                n = CW.match(pre, j)
                if not n:
                    i = m.end()
                    continue
                name = n.group(1)
                k = n.end()
                params = re.match(r'(#\d)*', pre[k:]).group(0)
                k += len(params)
                body, k = read_group(pre, skip_ws(pre, k))
                macros.setdefault(name, Macro(name, len(params) // 2, None, body))
                i = k
                continue
            if pre[j] == '{':
                namegrp, k = read_group(pre, j)
                name = namegrp.strip().lstrip('\\')
            else:
                n = CW.match(pre, j)
                name, k = n.group(1), n.end()
            if kind == 'DeclareMathOperator':
                body, k = read_group(pre, skip_ws(pre, k))
                macros[name] = Macro(name, 0, None, ('\\operatorname*{%s}' if star else '\\operatorname{%s}') % body)
                i = k
                continue
            nargs, default = 0, None
            opt, k2 = read_optional(pre, k)
            if opt is not None:
                nargs, k = int(opt), k2
                opt2, k3 = read_optional(pre, k)
                if opt2 is not None:
                    default, k = opt2, k3
            body, k = read_group(pre, skip_ws(pre, k))
            if kind == 'providecommand' and name in macros:
                i = k
                continue
            macros[name] = Macro(name, nargs, default, body)
            i = k
        except (ConversionError, IndexError, ValueError):
            i = m.end()
    # Counter hierarchy (counter -> parent whose number prefixes it and whose step resets it): class defaults,
    # then \numberwithin / \counterwithin / \counterwithout and \newtheorem{env}{Name}[parent], in source order.
    m = re.search(r'\\documentclass\s*(?:\[[^\]]*\])?\s*\{([^}]+)\}', pre)
    info['documentclass'] = cls = m.group(1).strip() if m else 'article'
    chaptered = cls in ('book', 'report', 'memoir', 'scrbook', 'scrreprt')
    within = {'section': 'chapter' if chaptered else None, 'subsection': 'section', 'subsubsection': 'subsection'}
    for c in ('equation', 'figure', 'table'):
        within[c] = 'chapter' if chaptered else None
    counterpat = re.compile(r'\\(numberwithin|counterwithin\*?|counterwithout\*?)\s*(?:\[[^\]]*\])?\s*\{([^}]+)\}\s*\{([^}]+)\}'
                            r'|\\newtheorem(\*?)\{([^}]+)\}(?:\[([^\]]+)\])?\{([^}]+)\}(?:\[([^\]]+)\])?')
    for m in counterpat.finditer(pre):
        if m.group(1):
            child, parent = m.group(2).strip(), m.group(3).strip()
            within[child] = None if m.group(1).startswith('counterwithout') else parent
            continue
        star, env, shared, name, parent = m.group(4, 5, 6, 7, 8)
        theorems[env] = {'name': name, 'counter': None if star else (shared or env), 'numbered': not star}
        if not star and not shared:
            within[env] = parent.strip() if parent else None
    info['within'] = within
    for m in re.finditer(r'\\newtcolorbox\{([^}]+)\}(?:\[(\d)\])?', pre):
        boxes[m.group(1)] = int(m.group(2) or 0)
    for key in ('title', 'author', 'date'):
        m = re.search(r'\\' + key + r'\s*\{', pre)
        if m:
            info[key], _ = read_group(pre, m.end() - 1)
    m = re.search(r'pdftitle\s*=\s*\{', pre)
    if m:
        info['pdftitle'], _ = read_group(pre, m.end() - 1)
    info['externals'] = {pfx: path for pfx, path in re.findall(r'\\externaldocument\[([A-Za-z]+):\]\{([^}]+)\}', pre)}
    return macros, theorems, boxes, info


def parse_repo_links(paper_dir):
    out = {}
    path = paper_dir / 'repo_links.tex'
    if path.exists():
        text, _ = strip_comments(path.read_text(encoding='utf-8'))
        for key, val in re.findall(r'\\@namedef\{ghpath@([^}]+)\}\{([^}]+)\}', text):
            out[key] = val.strip()
    return out


# --------------------------------------------------------------------------------------------
# Aux and PDF inventory
# --------------------------------------------------------------------------------------------

def brace_args(s, i, n):
    args = []
    for _ in range(n):
        i = skip_ws(s, i)
        if i >= len(s) or s[i] != '{':
            break
        a, i = read_group(s, i)
        args.append(a)
    return args, i


def parse_aux(path):
    data = {'labels': {}, 'bibcite': {}, 'toc': [], 'lof': [], 'lot': [], 'complete': False}
    if not path or not Path(path).exists():
        return data
    text = Path(path).read_text(encoding='utf-8', errors='replace')
    data['complete'] = 'abspage@last' in text.strip().splitlines()[-1] if text.strip() else False
    for m in re.finditer(r'\\newlabel\{', text):
        try:
            name, j = read_group(text, m.end() - 1)
            (val,), _ = brace_args(text, j, 1)
            fields, _ = brace_args(val, 0, 5)
            data['labels'][name] = {'number': fields[0] if fields else '', 'page': fields[1] if len(fields) > 1 else '',
                                    'title': fields[2] if len(fields) > 2 else '', 'anchor': fields[3] if len(fields) > 3 else ''}
        except (ConversionError, ValueError):
            continue
    for m in re.finditer(r'\\bibcite\{([^}]+)\}', text):
        # plain \bibcite{key}{1}; natbib \bibcite{key}{{1}{2019}{{Short}}{{Long}}}: the label is the first group
        try:
            (val,), _ = brace_args(text, m.end(), 1)
        except (ConversionError, ValueError):
            continue
        if val.startswith('{'):
            val, _ = read_group(val, 0)
        data['bibcite'][m.group(1)] = val.strip()
    for m in re.finditer(r'\\@writefile\{(toc|lof|lot)\}\{\\contentsline \{(\w+)\}', text):
        try:
            args, _ = brace_args(text, m.end(), 3)
            entry, page, anchor = args[0], args[1], args[2]
        except (ConversionError, ValueError, IndexError):
            continue
        num = re.match(r'\s*\\numberline \{([^}]*)\}', entry)
        title = entry[num.end():] if num else entry
        data[m.group(1)].append({'level': m.group(2), 'number': num.group(1) if num else '', 'title': title.strip(),
                                 'page': page, 'anchor': anchor})
    return data


def pdf_dests(pdf):
    if not pdf.exists():
        return []
    try:
        out = subprocess.run(['pdfinfo', '-dests', str(pdf)], capture_output=True, text=True, timeout=60).stdout
    except (OSError, subprocess.TimeoutExpired):
        return []
    return re.findall(r'"([^"]+)"', out)


# --------------------------------------------------------------------------------------------
# The converter
# --------------------------------------------------------------------------------------------

DISPLAY_ENVS = {'equation', 'equation*', 'align', 'align*', 'gather', 'gather*', 'multline', 'multline*',
                'flalign', 'flalign*', 'alignat', 'alignat*', 'displaymath', 'eqnarray', 'eqnarray*'}
LIST_ENVS = {'enumerate', 'itemize', 'description'}
TABULAR_ENVS = {'tabular', 'tabular*', 'tabularx', 'longtable', 'tabulary'}
TRANSPARENT_ENVS = {'center', 'flushleft', 'flushright', 'minipage', 'small', 'footnotesize', 'scriptsize',
                    'raggedright', 'samepage', 'adjustbox'}
FONT_SWITCH = {'bfseries': 'strong', 'bf': 'strong', 'itshape': 'em', 'it': 'em', 'em': 'em', 'slshape': 'em',
               'ttfamily': 'code', 'tt': 'code', 'scshape': 'sc'}
SKIP_NOARG = {'noindent', 'indent', 'centering', 'raggedright', 'raggedleft', 'small', 'footnotesize', 'scriptsize',
              'normalsize', 'large', 'Large', 'LARGE', 'huge', 'Huge', 'tiny', 'selectfont', 'protect', 'leavevmode',
              'newpage', 'clearpage', 'cleardoublepage', 'FloatBarrier', 'medskip', 'bigskip', 'smallskip', 'hfill',
              'vfill', 'null', 'relax', 'nobreak', 'allowbreak', 'ignorespaces', 'unskip', 'break', 'pagebreak',
              'nopagebreak', 'linebreak', 'normalfont', 'rmfamily', 'upshape', 'mdseries', 'sffamily', 'phantomsection',
              'makeatletter', 'makeatother', 'sloppy', 'fussy', 'strut', 'displaybreak', 'qedhere', 'frenchspacing',
              'nonfrenchspacing', 'maketitle', 'allowdisplaybreaks', 'tableofcontents', 'listoffigures', 'listoftables', 'par', 'item',
              'begingroup', 'endgroup', 'newblock'}
SKIP_ARGS = {'vspace': 1, 'hspace': 1, 'enlargethispage': 1, 'setlength': 2, 'addtolength': 2, 'setcounter': 2,
             'addtocounter': 2, 'pagestyle': 1, 'thispagestyle': 1, 'fontsize': 2, 'addvspace': 1, 'linespread': 1,
             'captionsetup': 1, 'pdfbookmark': 2, 'addcontentsline': 3, 'vskip': 0, 'rule': 2, 'color': 1,
             'definecolor': 3, 'tikzset': 1, 'usetikzlibrary': 1, 'hypersetup': 1, 'arraystretch': 0, 'nocite': 1,
             'bibliographystyle': 1, 'urlstyle': 1}
TEXT_SYMBOLS = {'S': '§', 'P': '¶', 'ldots': '…', 'dots': '…', 'textellipsis': '…', 'dag': '†', 'ddag': '‡',
                'copyright': '©', 'textendash': '–', 'textemdash': '—', 'textquoteleft': '‘', 'textquoteright': '’',
                'textquotedblleft': '“', 'textquotedblright': '”', 'LaTeX': 'LaTeX', 'TeX': 'TeX', 'today': '',
                'ss': 'ß', 'o': 'ø', 'O': 'Ø', 'ae': 'æ', 'AE': 'Æ', 'oe': 'œ', 'OE': 'Œ', 'aa': 'å', 'AA': 'Å',
                'l': 'ł', 'L': 'Ł', 'i': 'ı', 'j': 'ȷ', 'textbackslash': '\\', 'textasciitilde': '~', 'textbar': '|',
                'textless': '&lt;', 'textgreater': '&gt;', 'textbullet': '•', 'textdegree': '°', 'quad': '\u2003',
                'qquad': '\u2003\u2003', 'enspace': '\u2002', 'thinspace': '\u2009', 'textregistered': '®',
                'texttrademark': '™', 'textasciicircum': '^', 'textunderscore': '_', 'newline': '<br>', 'dj': 'đ', 'DJ': 'Đ'}
ACCENTS = {"'": '\u0301', '`': '\u0300', '"': '\u0308', '^': '\u0302', '~': '\u0303', '=': '\u0304', '.': '\u0307',
           'c': '\u0327', 'v': '\u030c', 'u': '\u0306', 'H': '\u030b', 'r': '\u030a', 'k': '\u0328', 'd': '\u0323',
           'b': '\u0331'}
COLOR_NAMES = {'BrickRed': '#b6321c', 'red': '#c00000', 'blue': '#1f4e9c', 'RoyalBlue': '#0071bc',
               'MidnightBlue': '#006795', 'PineGreen': '#008b72', 'Violet': '#58429b', 'black': '#000000',
               'gray': '#808080', 'ForestGreen': '#009b55', 'Orange': '#f58137', 'Purple': '#99479b'}


class Ctx:
    def __init__(self, parent=None, label_number='', list_depth=0):
        self.parent = parent
        self.label_number = label_number
        self.list_depth = list_depth
        self.prefix = None          # pending list-item label for the next paragraph
        self.anchor = None          # block that \label inside inline text attaches to

    def child(self, **kw):
        c = Ctx(self.parent, self.label_number, self.list_depth)
        for k, v in kw.items():
            setattr(c, k, v)
        return c


class Converter:
    def __init__(self, paper_dir: Path, paper_key: str, out_dir: Path, companion_readers=None):
        self.dir = paper_dir
        self.key = paper_key
        self.folder, self.prefix, self.doc_id = PAPERS[paper_key]
        self.out = out_dir
        self.src = Source(paper_dir)
        self.macros, self.theorems, self.boxes, self.info = parse_preamble(self.src.preamble)
        self.within = self.info['within']
        self.repo_links = parse_repo_links(paper_dir)
        self.pre_warnings = []
        self.aux = parse_aux(paper_dir / 'main.aux')
        self.companions = self._load_companions()
        self.companion_readers = companion_readers or {}
        self.compref_arity = self.macros['compref'].nargs if 'compref' in self.macros else 0
        self.warnings, self.special = [], {}
        self.registry = {}          # label -> {number, id, kind}
        self.prev_registry = {}     # pass-1 labels, for forward references
        self.final = False

    # ---------------- companions ----------------
    def _load_companions(self):
        """Companion prefixes as the paper declares them with \\externaldocument[PFX:]{path}: printed numbers come from
        that aux file (what the PDF prints); links go to the companion paper's main or supplement document."""
        out = {}
        folders = {v[0]: (k, v) for k, v in PAPERS.items()}
        for pfx, path in self.info.get('externals', {}).items():
            aux_path = (self.dir / (path + '.aux')).resolve()
            base = aux_path.stem
            if aux_path.parent.name in folders:
                folder = aux_path.parent.name
            elif aux_path.parent == (self.dir / 'xr').resolve() and base in PAPERS:
                folder, base = PAPERS[base][0], 'main'
            elif aux_path.parent == (self.dir / 'xr').resolve() and base.endswith('S') and base[:-1] in PAPERS:
                folder, base = PAPERS[base[:-1]][0], 'supplement'   # xr/IIIS.aux: copy of Paper III's supplement.aux
            elif aux_path.parent == self.dir.resolve():
                folder = self.folder
            else:
                self.pre_warnings.append({'kind': 'unknown-external-document', 'detail': pfx + ':' + path})
                continue
            doc = 'supplement' if base == 'supplement' else 'main'
            key, (_f, _p, doc_id) = folders[folder]
            out[pfx] = {'folder': folder, 'aux': parse_aux(aux_path), 'auxPath': str(aux_path),
                        'pdf': BLOB + 'papers/%s/%s.pdf' % (folder, doc),
                        'docId': doc_id + ('-supplement' if doc == 'supplement' else '')}
        for pfx, (folder, _p, doc_id) in PAPERS.items():
            if pfx != self.key and pfx not in out:
                out[pfx] = {'folder': folder, 'aux': parse_aux(self.dir.parent / folder / 'main.aux'),
                            'auxPath': str(self.dir.parent / folder / 'main.aux'),
                            'pdf': BLOB + 'papers/%s/main.pdf' % folder, 'docId': doc_id}
        return out

    # ---------------- bookkeeping ----------------
    def warn(self, kind, detail):
        self.warnings.append({'kind': kind, 'detail': detail[:300]})

    def note(self, kind, detail):
        self.special.setdefault(kind, []).append(detail[:240])

    def new_id(self, base):
        bid = re.sub(r'[^A-Za-z0-9_-]+', '-', base).strip('-')[:96] or self.prefix
        cand, n = bid, 2
        while cand in self.used_ids:
            cand = '%s-%d' % (bid, n)
            n += 1
        self.used_ids.add(cand)
        return cand

    def label_id(self, label):
        return self.new_id(self.prefix + '-' + label)

    def hash_id(self, kind, raw):
        return self.new_id('%s-%s-%s' % (self.prefix, kind, sha(norm_ws(raw))))

    def register(self, label, bid, number, kind):
        if label in self.registry and self.registry[label]['id'] != bid:
            self.warn('duplicate-label', label)
        self.registry.setdefault(label, {'id': bid, 'number': number, 'kind': kind})

    def url(self, offset):
        name, line = self.src.where(offset)
        return '%spapers/%s/%s#L%d' % (BLOB, self.folder, name, line)

    def emit(self, block, ctx, offset):
        if ctx.parent:
            block['parentId'] = ctx.parent
        block['sourceBlockUrl'] = self.url(offset)
        self.blocks.append(block)
        return block

    # ---------------- numbering ----------------
    def secnum(self):
        return self.sec_label

    def counter_text(self, counter):
        """The printed value of a sectioning counter (\\thesection, \\thesubsection, ...)."""
        if counter in ('section', 'chapter'):
            return self.sec_label or '0'
        if counter == 'subsection':
            return '%s.%d' % (self.sec_label or '0', self.counters.get('subsection', 0))
        if counter == 'subsubsection':
            return '%s.%d.%d' % (self.sec_label or '0', self.counters.get('subsection', 0),
                                 self.counters.get('subsubsection', 0))
        return self.step_text(counter)

    def step_text(self, counter):
        parent = self.within.get(counter)
        n = str(self.counters.get(counter, 0))
        return '%s.%s' % (self.counter_text(parent), n) if parent else n

    def step(self, counter):
        self.counters[counter] = self.counters.get(counter, 0) + 1
        for c in self.descendants(counter):
            self.counters[c] = 0
        return self.step_text(counter)

    def descendants(self, counter):
        """Counters reset by stepping COUNTER (\\numberwithin, \\newtheorem[...], class defaults), transitively."""
        out, todo = [], [counter]
        while todo:
            c = todo.pop()
            for child, parent in self.within.items():
                if parent == c and child not in out:
                    out.append(child)
                    todo.append(child)
        return out

    # ---------------- run ----------------
    def run(self):
        # pass 1 collects labels/numbers, pass 2 resolves references against them
        self.convert_pass(final=False)
        first = {k: dict(v) for k, v in self.registry.items()}
        self.prev_registry = first
        self.registry = {}
        self.convert_pass(final=True)
        for k, v in first.items():
            if k in self.registry and self.registry[k]['id'] != v['id']:
                self.warn('unstable-label-id', k)
        return self.document()

    def convert_pass(self, final):
        self.final = final
        self.blocks, self.used_ids, self.figure_jobs = [], set(), []
        self.warnings, self.special = [], {}
        if not final:
            self.registry, self.prev_registry = {}, {}
        self.counters, self.sec_label, self.appendix = {}, '', False
        self.footnote_no = 0
        self.headings = []
        self.cites_used = []
        self.companion_log = []
        self.warnings = list(self.pre_warnings)
        self.links = []
        self.pending_notes = []
        self.group_start = 0
        self.title_emitted = False
        text = self.src.text
        self.parse_blocks(text, 0, Ctx())
        self.close_group(Ctx())

    # ---------------- block-level parser ----------------
    def parse_blocks(self, s, base, ctx):
        buf, buf_start = [], None
        transparent = 0
        i, n = 0, len(s)

        def flush():
            nonlocal buf, buf_start
            raw = ''.join(buf)
            if raw.strip():
                self.paragraph(raw, base + (buf_start or 0), ctx)
            elif ctx.prefix is not None and False:
                pass
            buf, buf_start = [], None

        def add(piece, at):
            nonlocal buf_start
            if buf_start is None and piece.strip():
                buf_start = at
            buf.append(piece)

        while i < n:
            c = s[i]
            if c == '\n':
                m = re.compile(r'\n[ \t]*\n\s*').match(s, i)
                if m:
                    flush()
                    self.close_group(ctx)
                    i = m.end()
                    continue
                add(c, i)
                i += 1
                continue
            if c == '$':
                if s.startswith('$$', i):
                    j = s.find('$$', i + 2)
                    flush()
                    self.display('displaymath', s[i + 2:j], base + i, ctx)
                    i = j + 2
                    continue
                j = find_math_end(s, i + 1, '$')
                add(s[i:j + 1], i)
                i = j + 1
                continue
            if c == '{':
                try:
                    grp, j = read_group(s, i)
                except ConversionError:
                    add(c, i)
                    i += 1
                    continue
                if re.search(r'\\begin\{(%s)\}|\\(sub)*section\b|\n[ \t]*\n' % '|'.join(
                        re.escape(e) for e in self.block_env_names() | DISPLAY_ENVS), grp):
                    transparent += 1
                    i += 1
                    continue
                add(s[i:j], i)
                i = j
                continue
            if c == '}':
                if transparent:
                    transparent -= 1
                    i += 1
                    continue
                add(c, i)
                i += 1
                continue
            if c != '\\':
                add(c, i)
                i += 1
                continue
            # backslash
            if s.startswith('\\[', i):
                j = find_math_end(s, i + 2, '\\]')
                flush()
                self.display('displaymath', s[i + 2:j], base + i, ctx)
                i = j + 2
                continue
            if s.startswith('\\(', i):
                j = find_math_end(s, i + 2, '\\)')
                add(s[i:j + 2], i)
                i = j + 2
                continue
            m = CW.match(s, i)
            if not m:
                add(s[i:i + 2], i)
                i += 2
                continue
            name = m.group(1)
            j = m.end()
            if name == 'begin':
                env, k = read_group(s, skip_ws(s, j))
                env = env.strip()
                if env in DISPLAY_ENVS:
                    cend, after = find_env_end(s, k, env)
                    flush()
                    self.display(env, s[k:cend], base + i, ctx)
                    i = after
                    continue
                if env in self.block_env_names():
                    cend, after = find_env_end(s, k, env)
                    flush()
                    self.close_group(ctx)
                    self.environment(env, s, k, cend, base, base + i, ctx)
                    self.close_group(ctx)
                    i = after
                    continue
                if env in TRANSPARENT_ENVS:
                    cend, after = find_env_end(s, k, env)
                    k2 = k
                    if env == 'minipage':
                        _, k2 = read_optional(s, k2)
                        _, k2 = read_arg(s, k2)
                    flush()
                    self.close_group(ctx)
                    kind = re.search(r'\\captionof\s*\{(table|figure)\}', s[k2:cend])
                    if kind:
                        # a non-floating table or figure: \captionof{table}{...} inside center/minipage
                        self.note('captionof', kind.group(1))
                        (self.table if kind.group(1) == 'table' else self.figure)(s[k2:cend], base + k2, base + i, ctx)
                        self.close_group(ctx)
                        i = after
                        continue
                    self.parse_blocks(s[k2:cend], base + k2, ctx)
                    self.close_group(ctx)
                    i = after
                    continue
                cend, after = find_env_end(s, k, env)
                add(s[i:after], i)
                i = after
                continue
            if name in ('section', 'subsection', 'subsubsection', 'paragraph', 'chapter'):
                k = j
                star = False
                if k < n and s[k] == '*':
                    star, k = True, k + 1
                short, k = read_optional(s, k)
                title, k = read_arg(s, k)
                labels = []
                while True:
                    k2 = skip_ws(s, k)
                    if s.startswith('\\label', k2):
                        lab, k = read_arg(s, k2 + 6)
                        labels.append(lab.strip())
                    else:
                        break
                flush()
                self.close_group(ctx)
                self.heading(name, star, title, labels, base + i, ctx)
                i = k
                continue
            if name == 'appendix':
                flush()
                self.appendix = True
                self.counters['section'] = 0
                i = j
                continue
            if name == 'maketitle':
                flush()
                self.close_group(ctx)
                self.title_blocks(base + i, ctx)
                i = j
                continue
            if name == 'par':
                flush()
                self.close_group(ctx)
                i = j
                continue
            add(s[i:j], i)
            i = j
        flush()

    def block_env_names(self):
        return (set(self.theorems) | set(self.boxes) | LIST_ENVS | TABULAR_ENVS |
                {'figure', 'figure*', 'table', 'table*', 'proof', 'abstract', 'thebibliography', 'tikzpicture',
                 'quote', 'quotation', 'verbatim'})

    # ---------------- groups and footnotes ----------------
    def close_group(self, ctx):
        """Insert queued footnotes after their passage; after the whole unit when the passage introduces
        a display, table or figure inside the same LaTeX paragraph."""
        start = self.group_start
        if self.pending_notes:
            inserts = []
            for order, (marker_id, note) in enumerate(self.pending_notes):
                idx = next((k for k in range(start, len(self.blocks)) if self.blocks[k]['id'] == marker_id), None)
                if idx is None:
                    idx = len(self.blocks) - 1
                later_objects = any(b['type'] in ('equation', 'table', 'image') for b in self.blocks[idx + 1:])
                at = len(self.blocks) if later_objects else idx + 1
                inserts.append((at, order, idx, note))
            for at, _order, idx, note in sorted(inserts, key=lambda t: (-t[0], -t[1])):
                marker = self.blocks[idx]
                note_block = dict(note)
                if marker.get('parentId'):
                    note_block['type'] = 'paragraph'
                    note_block['parentId'] = marker['parentId']
                else:
                    note_block['type'] = 'callout'
                note_block['sourceBlockUrl'] = marker.get('sourceBlockUrl')
                self.blocks.insert(at, note_block)
            # keep insertion order stable for equal positions
            self.pending_notes = []
        self.group_start = len(self.blocks)

    # ---------------- paragraphs ----------------
    def paragraph(self, raw, offset, ctx):
        labels = top_level_labels(raw)
        bid = self.label_id(labels[0]) if labels else self.hash_id(self.file_stem(offset), raw)
        sub = ctx.child(anchor=bid)
        body = self.inline(raw, sub).strip()
        body = re.sub(r'^(?:\s|\u00a0|<br>)+|(?:\s|<br>)+$', '', body)
        if ctx.prefix is not None:
            body = (ctx.prefix + ' ' + body).strip()
            ctx.prefix = None
        if not body:
            self.used_ids.discard(bid)
            for lab in labels:
                if self.blocks:
                    self.registry[lab] = {'id': self.blocks[-1]['id'], 'number': ctx.label_number, 'kind': 'text'}
            return None
        body = self.footnote_marker_order(body)
        self.emit({'id': bid, 'type': 'paragraph', 'source': '<p>%s</p>' % body}, ctx, offset)
        return bid

    def file_stem(self, offset):
        name, _ = self.src.where(offset)
        return re.sub(r'\.(tex|bbl)$', '', Path(name).name)

    def pending_prefix_block(self, ctx, offset):
        if ctx.prefix is not None:
            bid = self.hash_id('item', ctx.prefix + str(offset))
            self.emit({'id': bid, 'type': 'paragraph', 'source': '<p>%s</p>' % ctx.prefix}, ctx, offset)
            ctx.prefix = None

    @staticmethod
    def footnote_marker_order(body):
        # "scale.[1] Next" cannot be split into sentences; LaTeX's superscript after the stop becomes "scale[1]."
        return re.sub(r'([.!?])(<a class="footnote-ref"[^>]*>\[\d+\]</a>)(?=\s+\S)', r'\2\1', body)

    # ---------------- headings ----------------
    def heading(self, name, star, title, labels, offset, ctx):
        level = {'chapter': 1, 'section': 1, 'subsection': 2, 'subsubsection': 3, 'paragraph': 4}[name]
        number = ''
        if not star and name != 'paragraph':
            if name in ('section', 'chapter'):
                self.counters['section'] = self.counters.get('section', 0) + 1
                k = self.counters['section']
                number = alph(k, True) if self.appendix else str(k)
                self.sec_label = number
                for c in {'subsection', 'subsubsection'} | set(self.descendants('section')) | set(self.descendants('chapter')):
                    self.counters[c] = 0
            elif name == 'subsection':
                self.step('subsection')
                self.counters['subsubsection'] = 0
                number = '%s.%d' % (self.sec_label, self.counters['subsection'])
            else:
                self.step('subsubsection')
                number = '%s.%d.%d' % (self.sec_label, self.counters.get('subsection', 0), self.counters['subsubsection'])
        elif name == 'section':
            self.sec_label_star = True
        bid = self.label_id(labels[0]) if labels else self.new_id('%s-%s' % (self.prefix, re.sub(
            r'[^A-Za-z0-9]+', '-', norm_ws(re.sub(r'\\[A-Za-z]+|[{}$\\^_]', ' ', title)).lower())[:60]))
        sub = ctx.child(anchor=bid, label_number=number)
        title_html = self.inline(title, sub).strip()
        source = (number + ' ' + title_html) if number else title_html
        if level == 1 and name in ('section', 'chapter'):
            ctx.label_number = number
        for lab in labels:
            self.register(lab, bid, number, 'section')
        if number:
            ctx.label_number = number
        block = {'id': bid, 'type': 'heading', 'level': level, 'source': source}
        self.emit(block, ctx, offset)
        self.headings.append({'id': bid, 'level': level, 'number': number, 'title': title_html,
                              'star': star, 'name': name})

    def title_blocks(self, offset, ctx):
        if self.title_emitted:
            return
        self.title_emitted = True
        title = self.info.get('title', '')
        title = re.sub(r'\\vspace\*?\{[^}]*\}', '', title)
        title = re.sub(r'\\\\(\[[^\]]*\])?', ' ', title)
        title_html = norm_ws(self.inline(title, ctx.child(anchor=None)))
        m = re.fullmatch(r'<strong>(.*)</strong>', title_html)
        if m and '<strong>' not in m.group(1):
            title_html = m.group(1)
        # The reader hides its own title header only when the first heading equals doc.title exactly, and
        # doc.title is plain text (top bar, Library catalog); simple title math becomes Unicode in both.
        plain = unicode_math_title(title_html)
        if plain is None:
            plain = norm_ws(self.info.get('pdftitle', '')) or re.sub(r'<[^>]+>|\$', '', title_html)
            self.warn('title-math', 'title math not representable in Unicode; plain pdftitle used: ' + title_html)
        else:
            self.note('title-unicode', title_html + ' -> ' + plain)
        self.plain_title = plain
        self.emit({'id': self.new_id(self.prefix + '-title'), 'type': 'heading', 'level': 1, 'sourceLabel': 'title',
                   'source': plain}, ctx, offset)
        author = norm_ws(self.inline(self.info.get('author', ''), ctx.child(anchor=None)))
        if author:
            self.emit({'id': self.new_id(self.prefix + '-author'), 'type': 'paragraph', 'source': '<p>%s</p>' % author},
                      ctx, offset)
        date = norm_ws(self.inline(self.info.get('date', ''), ctx.child(anchor=None)))
        if date:
            self.emit({'id': self.new_id(self.prefix + '-date'), 'type': 'paragraph', 'source': '<p>%s</p>' % date},
                      ctx, offset)

    # ---------------- environments ----------------
    def environment(self, env, s, k, cend, base, offset, ctx):
        content_start = k
        if env in self.theorems:
            title, k2 = read_optional(s, k)
            self.theorem(env, title, s[k2:cend], base + k2, offset, ctx)
        elif env in self.boxes:
            args = []
            k2 = k
            for _ in range(self.boxes[env]):
                a, k2 = read_arg(s, k2)
                args.append(a)
            self.box(env, args, s[k2:cend], base + k2, offset, ctx)
        elif env == 'proof':
            title, k2 = read_optional(s, k)
            self.proof(title, s[k2:cend], base + k2, offset, ctx)
        elif env in LIST_ENVS:
            opts, k2 = read_optional(s, k)
            self.listenv(env, opts, s[k2:cend], base + k2, ctx)
        elif env in ('figure', 'figure*'):
            _, k2 = read_optional(s, k)
            self.figure(s[k2:cend], base + k2, offset, ctx)
        elif env in ('table', 'table*'):
            _, k2 = read_optional(s, k)
            self.table(s[k2:cend], base + k2, offset, ctx)
        elif env in TABULAR_ENVS:
            self.pending_prefix_block(ctx, offset)
            start = s.rfind('\\begin', 0, k)
            end = cend + len('\\end{%s}' % env)
            self.table_block(s[start:end], None, offset, ctx)
        elif env == 'tikzpicture':
            self.pending_prefix_block(ctx, offset)
            start = s.rfind('\\begin', 0, k)
            end = cend + len('\\end{tikzpicture}')
            self.image_block(s[start:end], None, None, offset, ctx)
        elif env == 'abstract':
            self.emit({'id': self.new_id(self.prefix + '-abstract'), 'type': 'heading', 'level': 2, 'source': 'Abstract'},
                      ctx, offset)
            self.parse_blocks(s[k:cend], base + k, ctx)
            self.close_group(ctx)
        elif env == 'thebibliography':
            _, k2 = read_arg(s, k)
            self.bibliography(s[k2:cend], base + k2, offset, ctx)
        elif env in ('quote', 'quotation'):
            bid = self.hash_id('quote', s[k:cend])
            self.emit({'id': bid, 'type': 'paragraph', 'blockStyle': 'quote', 'source': ''}, ctx, offset)
            self.container_children(s[k:cend], base + k, ctx, bid)
        elif env == 'verbatim':
            bid = self.hash_id('verbatim', s[k:cend])
            self.emit({'id': bid, 'type': 'paragraph',
                       'source': '<pre><code>%s</code></pre>' % html.escape(s[k:cend].strip('\n'))}, ctx, offset)
        else:
            self.warn('unhandled-environment', env)
            self.parse_blocks(s[k:cend], base + k, ctx)

    def container_children(self, body, base, ctx, bid, label_number=None):
        if ctx.parent:
            self.warn('nested-container', bid + ' inside ' + ctx.parent + ' (flattened into the outer container)')
            sub = ctx.child(label_number=label_number if label_number is not None else ctx.label_number)
        else:
            sub = Ctx(parent=bid, label_number=label_number if label_number is not None else ctx.label_number,
                      list_depth=ctx.list_depth)
        self.close_group(ctx)
        self.parse_blocks(body, base, sub)
        self.close_group(sub)

    def leading_labels(self, body):
        labels = []
        k = 0
        while True:
            k2 = skip_ws(body, k)
            if body.startswith('\\label', k2):
                lab, k = read_arg(body, k2 + 6)
                labels.append(lab.strip())
            elif body.startswith('\\leavevmode', k2):
                k = k2 + len('\\leavevmode')
            else:
                break
        return labels, body[k:]

    def theorem(self, env, title, body, base, offset, ctx):
        t = self.theorems[env]
        number = self.step(t['counter']) if t['numbered'] else ''
        labels, rest = self.leading_labels(body)
        consumed = len(body) - len(rest)
        bid = self.label_id(labels[0]) if labels else self.hash_id(env, body)
        for lab in labels:
            self.register(lab, bid, number, env)
        head = '<strong>%s%s</strong>' % (t['name'], (' ' + number) if number else '')
        if title:
            head += ' (%s)' % self.inline(title, ctx.child(anchor=bid)).strip()
        self.pending_prefix_block(ctx, offset)
        self.emit({'id': bid, 'type': 'callout', 'source': '<p>%s.</p>' % head}, ctx, offset)
        self.container_children(rest, base + consumed, ctx, bid, label_number=number)

    def box(self, env, args, body, base, offset, ctx):
        title = args[0] if args else ''
        labels, rest = self.leading_labels(body)
        bid = self.label_id(labels[0]) if labels else self.hash_id(env, title + body)
        head = self.inline(title, ctx.child(anchor=bid)).strip()
        for lab in labels:
            self.register(lab, bid, ctx.label_number, env)
        self.pending_prefix_block(ctx, offset)
        self.emit({'id': bid, 'type': 'callout', 'source': '<p><strong>%s</strong></p>' % head if head else ''}, ctx, offset)
        self.container_children(rest, base + len(body) - len(rest), ctx, bid)

    def proof(self, title, body, base, offset, ctx):
        bid = self.hash_id('proof', body)
        head = self.inline(title, ctx.child(anchor=bid)).strip() if title else 'Proof'
        self.pending_prefix_block(ctx, offset)
        self.emit({'id': bid, 'type': 'paragraph', 'blockStyle': 'quote', 'source': '<p><em>%s.</em></p>' % head},
                  ctx, offset)
        self.container_children(body, base, ctx, bid)

    # ---------------- lists ----------------
    def item_label(self, env, opts, depth, k):
        if env == 'itemize':
            return '•'
        fmt = None
        if opts:
            m = re.search(r'label\s*=\s*(\{[^}]*\}|[^,\]]+)', opts)
            if m:
                fmt = m.group(1).strip()
                if fmt.startswith('{') and fmt.endswith('}'):
                    fmt = fmt[1:-1]
        if fmt is None:
            fmt = ['\\arabic*.', '(\\alph*)', '\\roman*.', '\\Alph*.'][min(depth, 3)]
        for pat, fn in (('\\arabic*', str), ('\\roman*', roman), ('\\Roman*', lambda n: roman(n, True)),
                        ('\\alph*', alph), ('\\Alph*', lambda n: alph(n, True))):
            fmt = fmt.replace(pat, fn(k))
        return fmt

    def listenv(self, env, opts, body, base, ctx):
        start = 1
        if opts:
            m = re.search(r'start\s*=\s*(\d+)', opts)
            if m:
                start = int(m.group(1))
        # top-level \item positions
        positions, depth, envdepth, i = [], 0, 0, 0
        while i < len(body):
            if body.startswith('\\begin', i):
                envdepth += 1
            elif body.startswith('\\end', i):
                envdepth -= 1
            elif body.startswith('\\item', i) and depth == 0 and envdepth == 0 and not body[i + 5:i + 6].isalpha():
                positions.append(i)
            c = body[i]
            if c == '\\':
                i += 2
                continue
            if c == '{':
                depth += 1
            elif c == '}':
                depth -= 1
            i += 1
        if positions and body[:positions[0]].strip():
            self.parse_blocks(body[:positions[0]], base, ctx)
        for n, p in enumerate(positions):
            end = positions[n + 1] if n + 1 < len(positions) else len(body)
            k = p + 5
            custom, k = read_optional(body, k, skip=False) if body[k:k + 1] == '[' else (None, k)
            if custom is not None:
                label = self.inline(custom, ctx.child(anchor=None)).strip()
                if env == 'description':
                    label = '<strong>%s</strong>' % label
            else:
                label = html.escape(self.item_label(env, opts, ctx.list_depth, start + n), quote=False)
            plain_label = re.sub(r'<[^>]+>', '', label)
            sub = ctx.child(list_depth=ctx.list_depth + 1, label_number=plain_label)
            sub.prefix = label
            self.close_group(ctx)
            self.parse_blocks(body[k:end], base + k, sub)
            if sub.prefix is not None:
                self.pending_prefix_block(sub, base + k)
            self.close_group(sub)

    # ---------------- display math ----------------
    def display(self, env, content, offset, ctx):
        self.pending_prefix_block(ctx, offset)
        env_base = env.rstrip('*')
        starred = env.endswith('*') or env == 'displaymath'
        labels_all = []
        if env_base in ('align', 'gather', 'flalign', 'alignat', 'eqnarray'):
            arg = ''
            body = content
            if env_base == 'alignat':
                a, k = read_group(body, skip_ws(body, 0))
                arg, body = '{%s}' % a, body[k:]
            rows = split_top(body, '\\\\')
            while rows and not rows[-1].strip():
                rows.pop()
            out_rows = []
            for row in rows:
                labels = top_level_labels(row)
                row_txt = re.sub(r'\\label\s*\{[^}]*\}', '', row)
                unnumbered = starred or bool(re.search(r'\\(nonumber|notag)\b', row_txt))
                row_txt = re.sub(r'\\(nonumber|notag)\b', '', row_txt)
                tagm = re.search(r'\\tag\*?\s*\{([^}]*)\}', row_txt)
                number = ''
                if tagm:
                    number = tagm.group(1)
                elif not unnumbered:
                    number = self.step('equation')
                    row_txt = row_txt.rstrip() + ' \\tag{%s}' % number
                labels_all += [(lab, number) for lab in labels]
                out_rows.append(row_txt.strip())
            katex_env = {'flalign': 'align', 'eqnarray': 'align'}.get(env_base, env_base)
            if env_base == 'eqnarray':
                self.warn('eqnarray', 'converted to align')
            tex = '\\begin{%s}%s\n%s\n\\end{%s}' % (katex_env, arg, ' \\\\\n'.join(out_rows), katex_env)
        else:
            labels = top_level_labels(content)
            body = re.sub(r'\\label\s*\{[^}]*\}', '', content)
            unnumbered = starred or bool(re.search(r'\\(nonumber|notag)\b', body))
            body = re.sub(r'\\(nonumber|notag)\b', '', body)
            if env_base == 'multline':
                rows = [r.strip() for r in split_top(body, '\\\\') if r.strip()]
                body = '\\begin{gathered}\n%s\n\\end{gathered}' % ' \\\\\n'.join(rows)
                self.note('multline', 'multline rendered as gathered (KaTeX has no multline)')
            tagm = re.search(r'\\tag\*?\s*\{([^}]*)\}', body)
            number = ''
            if tagm:
                number = tagm.group(1)
            elif not unnumbered:
                number = self.step('equation')
                body = body.rstrip() + ' \\tag{%s}' % number
            labels_all = [(lab, number) for lab in labels]
            tex = body.strip()
        bid = self.label_id(labels_all[0][0]) if labels_all else self.hash_id('eq', content)
        for lab, number in labels_all:
            self.register(lab, bid, number, 'equation')
        tex = self.math(tex, ctx.child(anchor=bid), display=True)
        self.emit({'id': bid, 'type': 'equation', 'source': tex}, ctx, offset)

    # ---------------- math ----------------
    def math(self, tex, ctx, display=False):
        for lab in re.findall(r'\\label\s*\{([^}]*)\}', tex):
            self.register(lab.strip(), ctx.anchor or (self.blocks[-1]['id'] if self.blocks else ''), ctx.label_number, 'math')
        tex = re.sub(r'\\label\s*\{[^}]*\}', '', tex)

        def ref_text(m):
            kind, label = m.group(1), m.group(2).strip()
            num = self.ref_number(label)
            self.note('reference-inside-math', '\\%s{%s} printed as text (no link inside a formula)' % (kind, label))
            return '\\text{(%s)}' % num if kind == 'eqref' else '\\text{%s}' % num
        tex = re.sub(r'\\(eqref|ref)\s*\{([^}]*)\}', ref_text, tex)

        def cite_text(m):
            keys = [k.strip() for k in m.group(2).split(',')]
            nums = ', '.join(self.aux['bibcite'].get(k, '?') for k in keys)
            self.note('citation-inside-math', m.group(0))
            return '\\text{[%s%s]}' % (nums, (', ' + m.group(1)) if m.group(1) else '')
        tex = re.sub(r'\\cite(?:\[([^\]]*)\])?\s*\{([^}]*)\}', cite_text, tex)
        tex = self.math_links(tex)
        tex = self.expand(tex)
        tex = self.katex_compat(tex)
        tex = self.fix_text_math(tex)
        if not display:
            tex = norm_ws(tex)
            if '$' in tex:
                self.warn('dollar-in-inline-math', tex)
        else:
            tex = re.sub(r'\n\s*\n', '\n', tex).strip()
        return tex

    def math_links(self, tex):
        """\\ghkey{key}{text} / \\ghlink{path}{text} inside a formula: KaTeX renders no links (trust is off), so the
        printed text stays and the link is dropped (recorded in the report)."""
        out, i = [], 0
        pat = re.compile(r'\\(ghkey|ghlink)(?![A-Za-z@])')
        while True:
            m = pat.search(tex, i)
            if not m:
                out.append(tex[i:])
                return ''.join(out)
            try:
                target, j = read_arg(tex, m.end())
                text, j = read_arg(tex, j)
            except ConversionError:
                out.append(tex[i:m.end()])
                i = m.end()
                continue
            self.note('link-inside-math', '\\%s{%s} printed as its text (no link inside a formula)' % (m.group(1), target.strip()))
            out.append(tex[i:m.start()] + text)
            i = j

    def expand(self, tex, depth=0):
        if depth > 30:
            raise ConversionError('Macro expansion too deep: ' + tex[:80])
        out, i, n = [], 0, len(tex)
        while i < n:
            c = tex[i]
            if c == '\\':
                m = CW.match(tex, i)
                if m:
                    name = m.group(1)
                    if name == 'hchg':
                        arg, j = read_arg(tex, m.end())
                        if out and re.search(r'\\[A-Za-z]+$', out[-1]):
                            out.append(' ')
                        out.append('\\textcolor{%s}{%s}' % (HCHG, self.expand(arg, depth + 1)))
                        i = j
                        continue
                    mac = self.macros.get(name)
                    if mac is not None and name not in ('compref', 'ghlink', 'ghkey', 'Iref', 'IIref', 'IIIref', 'Sref'):
                        args, j = [], m.end()
                        if mac.default is not None:
                            opt, j2 = read_optional(tex, j)
                            args.append(opt if opt is not None else mac.default)
                            j = j2 if opt is not None else j
                            for _ in range(mac.nargs - 1):
                                a, j = read_arg(tex, j)
                                args.append(a)
                        else:
                            for _ in range(mac.nargs):
                                a, j = read_arg(tex, j)
                                args.append(a)
                        body = mac.body
                        for k, a in enumerate(args, 1):
                            body = body.replace('#%d' % k, a)
                        exp = self.expand(body, depth + 1)
                        if re.search(r'\\[A-Za-z]+$', exp) and j < n and tex[j].isalpha():
                            exp += ' '
                        if out and re.search(r'\\[A-Za-z]+$', out[-1]) and exp[:1].isalpha():
                            exp = ' ' + exp
                        out.append(exp)
                        i = j
                        continue
                    out.append(m.group(0))
                    i = m.end()
                    continue
                out.append(tex[i:i + 2])
                i += 2
                continue
            out.append(c)
            i += 1
        return ''.join(out)

    def katex_compat(self, tex):
        rules = [
            (r'\\mspace\s*\{([^}]*)\}', r'\\mkern\1', 'mspace'),
            (r'\\slashed\s*\{', r'\\not{', 'slashed'),
            (r'\\slashed\s*(\\[A-Za-z]+|[A-Za-z])', r'\\not{\1}', 'slashed'),
            (r'\\mbox\s*\{', r'\\text{', 'mbox'),
            (r'\\textup\s*\{', r'\\text{', 'textup'),
            (r'\\ensuremath\s*\{', r'{', 'ensuremath'),
            (r'\\(nobreak|allowbreak|displaybreak(\[\d\])?|protect)\b\s*', '', 'spacing'),
            (r'\\vspace\*?\s*\{[^}]*\}', '', 'vspace'),
            (r'\\hspace\*\s*\{', r'\\hspace{', 'hspace*'),
            (r'\\mathbbm\s*\{', r'\\mathbb{', 'mathbbm'),
            (r'\\bm\s*\{', r'\\boldsymbol{', 'bm'),
            (r'\\renewcommand\s*\{\\arraystretch\}\s*\{([^}]*)\}', r'\\def\\arraystretch{\1}', 'arraystretch'),
            (r'\\(scriptsize|footnotesize|small|normalsize)\b\s*', '', 'font-size'),
        ]
        for pat, rep, label in rules:
            new = re.sub(pat, rep, tex)
            if new != tex:
                self.note('katex-rewrite', label)
                tex = new

        def color(m):
            name = m.group(1)
            base = name.split('!')[0]
            return '\\color{%s}' % COLOR_NAMES.get(base, '#000000')
        tex = re.sub(r'\\color\s*\{([^}]*)\}', color, tex)
        tex = re.sub(r'\\textcolor\s*\{([A-Za-z][^}]*)\}', lambda m: '\\textcolor{%s}' % COLOR_NAMES.get(
            m.group(1).split('!')[0], '#000000'), tex)
        if '\\intertext' in tex:
            self.warn('intertext', tex[:120])
        return tex

    def fix_text_math(self, tex):
        """KaTeX and the reader's inline '$' delimiters: \\text{a $x$ b} becomes \\text{a }x\\text{ b}."""
        out, i = [], 0
        pat = re.compile(r'\\(text|textrm|textnormal|textit|textbf|textsf|texttt|emph)\s*\{')
        while True:
            m = pat.search(tex, i)
            if not m:
                out.append(tex[i:])
                break
            out.append(tex[i:m.start()])
            body, j = read_group(tex, m.end() - 1)
            cmd = 'textit' if m.group(1) == 'emph' else m.group(1)
            if '$' in body or '\\(' in body:
                pieces = re.split(r'(\$[^$]*\$|\\\(.*?\\\))', body)
                rebuilt = []
                for p in pieces:
                    if not p:
                        continue
                    if p.startswith('$') or p.startswith('\\('):
                        inner = p[1:-1] if p.startswith('$') else p[2:-2]
                        rebuilt.append('{' + self.fix_text_math(inner) + '}')
                    else:
                        rebuilt.append('\\%s{%s}' % (cmd, p))
                out.append(''.join(rebuilt))
                self.note('text-math-split', '\\%s{...$...$...} split for KaTeX' % cmd)
            else:
                out.append('\\%s{%s}' % (cmd, body))
            i = j
        return ''.join(out)

    # ---------------- references ----------------
    def ref_number(self, label):
        if label in self.aux['labels'] and self.aux['labels'][label]['number']:
            return self.aux['labels'][label]['number']
        if label in self.registry:
            return self.registry[label]['number']
        if label in self.prev_registry:
            return self.prev_registry[label]['number']
        if self.final:
            self.warn('undefined-reference', label)
        return '??'

    def ref_link(self, label, text):
        target = self.registry.get(label) or self.prev_registry.get(label)
        if target is None:
            if self.final:
                self.warn('unresolved-link-target', label)
            return text
        self.links.append(target['id'])
        return '<a href="#%s">%s</a>' % (target['id'], text)

    def companion(self, prefix, label, kind, fallback_html, ctx):
        comp = self.companions.get(prefix)
        entry = {'prefix': prefix, 'label': label, 'kind': kind}
        number = None
        if comp and label in comp['aux']['labels']:
            number = comp['aux']['labels'][label]['number']
        if number:
            text = ('%s\u00a0%s' % (kind, number)) if kind else number
        else:
            text = fallback_html
        reader = self.companion_readers.get(prefix, {})
        if reader.get('ids', {}).get(label):
            href = reader['base'] + '#' + reader['ids'][label]
            entry['link'] = 'reader'
        else:
            href = comp['pdf'] if comp else BLOB + 'papers/'
            entry['link'] = 'pdf'
        entry.update(resolved=bool(number), number=number, href=href)
        if self.final:
            self.companion_log.append(entry)
        return '<a href="%s">%s</a>' % (href, text)

    # ---------------- inline text ----------------
    def inline(self, s, ctx):
        out = []
        i, n = 0, len(s)
        while i < n:
            c = s[i]
            if c == '\\':
                if s.startswith('\\(', i):
                    j = find_math_end(s, i + 2, '\\)')
                    out.append(self.inline_math(s[i + 2:j], ctx))
                    i = j + 2
                    continue
                if s.startswith('\\[', i):
                    j = find_math_end(s, i + 2, '\\]')
                    out.append('$$' + self.math(s[i + 2:j], ctx, display=True).replace('\n', ' ') + '$$')
                    i = j + 2
                    continue
                m = CW.match(s, i)
                if m:
                    i = self.command(m.group(1), s, m.end(), out, ctx)
                    continue
                sym = s[i + 1:i + 2]
                i = self.symbol(sym, s, i + 2, out, ctx)
                continue
            if c == '$':
                if s.startswith('$$', i):
                    j = s.find('$$', i + 2)
                    out.append('$$' + self.math(s[i + 2:j], ctx, display=True).replace('\n', ' ') + '$$')
                    i = j + 2
                    continue
                j = find_math_end(s, i + 1, '$')
                out.append(self.inline_math(s[i + 1:j], ctx))
                i = j + 1
                continue
            if c == '{':
                grp, j = read_group(s, i)
                out.append(self.group(grp, ctx))
                i = j
                continue
            if c == '}':
                i += 1
                continue
            if c == '~':
                self.protect_stop(out, '~')
                out.append('\u00a0')
                i += 1
                continue
            if c == '-':
                if s.startswith('---', i):
                    out.append('—')
                    i += 3
                elif s.startswith('--', i):
                    out.append('–')
                    i += 2
                else:
                    out.append('-')
                    i += 1
                continue
            if c == '`':
                if s.startswith('``', i):
                    out.append('“')
                    i += 2
                else:
                    out.append('‘')
                    i += 1
                continue
            if c == "'":
                if s.startswith("''", i):
                    out.append('”')
                    i += 2
                else:
                    out.append('’')
                    i += 1
                continue
            if c in ' \t\n\r':
                j = i
                while j < n and s[j] in ' \t\n\r':
                    j += 1
                out.append(' ')
                i = j
                continue
            if c == '&':
                out.append('&amp;')
            elif c == '<':
                out.append('&lt;')
            elif c == '>':
                out.append('&gt;')
            else:
                out.append(c)
            i += 1
        text = ''.join(out)
        text = re.sub(r' {2,}', ' ', text)
        return self.zk_badges(text)

    def protect_stop(self, out, how):
        """'word.~' or 'word.\\ ' marks a non-final stop in LaTeX; the reader's splitter would cut there unless
        the word is in its abbreviation list, so a word joiner (U+2060) follows the stop."""
        prev = ''.join(out[-24:])
        m = re.search(r'([^\W\d_](?:[^\W\d_]|\.)*)\.$', prev)
        if m and m.group(1).lower() not in SPLITTER_ABBREV and not (len(m.group(1)) == 1 and m.group(1).isupper()):
            out.append(WORD_JOINER)
            self.note('abbreviation-protected', m.group(0) + how)

    @staticmethod
    def zk_badges(text):
        return re.sub(r'(?<!<code>)\[ZK:([A-Za-z0-9_.:-]+)\]', r'<code>[ZK:\1]</code>', text)

    def inline_math(self, tex, ctx):
        tex = self.math(tex, ctx)
        if not tex.strip():
            return ''
        return '$' + tex + '$'

    def group(self, grp, ctx):
        m = re.match(r'\s*\\([A-Za-z]+)\b', grp)
        if m and m.group(1) in FONT_SWITCH:
            inner = self.inline(grp[m.end():], ctx).strip()
            tag = FONT_SWITCH[m.group(1)]
            if tag == 'sc':
                return '<span style="font-variant:small-caps">%s</span>' % inner
            return '<%s>%s</%s>' % (tag, inner, tag)
        if m and m.group(1) == 'color':
            col, j = read_arg(grp, m.end())
            return '<span style="color:%s">%s</span>' % (COLOR_NAMES.get(col.split('!')[0], '#000000'),
                                                         self.inline(grp[j:], ctx).strip())
        return self.inline(grp, ctx)

    def skip_star(self, s, i):
        return i + 1 if i < len(s) and s[i] == '*' else i

    def command(self, name, s, i, out, ctx):
        n = len(s)
        wrap = {'emph': 'em', 'textit': 'em', 'textsl': 'em', 'textbf': 'strong', 'texttt': 'code',
                'underline': 'u', 'textsuperscript': 'sup', 'textsubscript': 'sub'}
        if name in wrap:
            arg, j = read_arg(s, i)
            out.append('<%s>%s</%s>' % (wrap[name], self.inline(arg, ctx), wrap[name]))
            return j
        if name in ('textrm', 'textup', 'textnormal', 'textsf', 'mbox', 'hbox', 'text', 'textmd', 'makebox', 'fbox'):
            _, i = read_optional(s, i)
            arg, j = read_arg(s, i)
            out.append(self.inline(arg, ctx))
            return j
        if name == 'textsc':
            arg, j = read_arg(s, i)
            out.append('<span style="font-variant:small-caps">%s</span>' % self.inline(arg, ctx))
            return j
        if name == 'ensuremath':
            arg, j = read_arg(s, i)
            out.append(self.inline_math(arg, ctx))
            return j
        if name in ('cite', 'citep', 'citet', 'Cite'):
            note, j = read_optional(s, i)
            keys, j = read_arg(s, j)
            parts = []
            for key in [k.strip() for k in keys.split(',') if k.strip()]:
                num = self.aux['bibcite'].get(key)
                if num is None:
                    if self.final:
                        self.warn('undefined-citation', key)
                    parts.append('?')
                    continue
                self.cites_used.append(key)
                parts.append('<a href="#%s">%s</a>' % (self.bib_id(key), num))
            txt = ', '.join(parts)
            if note:
                txt += ', ' + self.inline(note, ctx).strip()
            out.append('[%s]' % txt)
            return j
        if name in ('ref', 'pageref', 'autoref', 'cref', 'Cref', 'nameref', 'eqref'):
            j = self.skip_star(s, i)
            label, j = read_arg(s, j)
            label = label.strip()
            if name == 'pageref':
                page = self.aux['labels'].get(label, {}).get('page', '??')
                out.append(page)
                return j
            num = self.ref_number(label)
            if name == 'eqref':
                out.append('(%s)' % self.ref_link(label, num))
            elif name == 'nameref':
                out.append(self.ref_link(label, html.escape(self.aux['labels'].get(label, {}).get('title', num))))
            else:
                out.append(self.ref_link(label, num))
            return j
        if name == 'label':
            label, j = read_arg(s, i)
            label = label.strip()
            anchor = ctx.anchor or (self.blocks[-1]['id'] if self.blocks else self.prefix + '-title')
            self.register(label, anchor, ctx.label_number, 'text')
            return j
        if name == 'footnote':
            _, j = read_optional(s, i)
            text, j = read_arg(s, j)
            self.footnote_no += 1
            num = self.footnote_no
            nid = self.new_id('%s-fn-%s' % (self.prefix, sha(norm_ws(text))))
            note_ctx = ctx.child(anchor=nid, label_number=str(num))
            body = self.inline(text, note_ctx).strip()
            body = re.sub(r'^\s+|\s+$', '', body)
            self.pending_notes.append((ctx.anchor, {'id': nid, 'source': '<p>[%d] %s</p>' % (num, body),
                                                    'footnote': num}))
            out.append('<a class="footnote-ref" href="#%s">[%d]</a>' % (nid, num))
            return j
        if name in ('href',):
            url, j = read_arg(s, i)
            text, j = read_arg(s, j)
            out.append('<a href="%s">%s</a>' % (html.escape(url.strip()), self.inline(text, ctx)))
            return j
        if name == 'nolinkurl':
            url, j = read_arg(s, i)
            out.append(html.escape(url.strip()))
            return j
        if name == 'path':                      # url.sty: a typewriter path, not a link
            url, j = read_arg(s, i)
            out.append('<code>%s</code>' % html.escape(url.strip()))
            return j
        if name == 'doi':                       # bibtex .bbl: \doi{10.x/y} prints "doi: 10.x/y"
            doi, j = read_arg(s, i)
            doi = doi.strip()
            out.append('doi: <a href="https://doi.org/%s">%s</a>' % (html.escape(doi), html.escape(doi)))
            return j
        if name == 'natexlab':                  # natbib year suffix (2019a)
            arg, j = read_arg(s, i)
            out.append(self.inline(arg, ctx))
            return j
        if name == 'penalty':                   # \penalty0 in .bbl line breaking: no text
            m = re.compile(r'\s*-?\d+').match(s, i)
            return m.end() if m else i
        if name == 'url':
            url, j = read_arg(s, i)
            out.append('<a href="%s">%s</a>' % (html.escape(url.strip()), html.escape(url.strip())))
            return j
        if name == 'ghlink':
            path, j = read_arg(s, i)
            text, j = read_arg(s, j)
            out.append('<a href="%s%s">%s</a>' % (BLOB, html.escape(path.strip()), self.inline(text, ctx)))
            return j
        if name == 'ghkey':
            key, j = read_arg(s, i)
            text, j = read_arg(s, j)
            path = self.repo_links.get(key.strip())
            if path:
                out.append('<a href="%s%s">%s</a>' % (BLOB, html.escape(path), self.inline(text, ctx)))
            else:
                if self.final:
                    self.warn('undefined-ghkey', key)
                out.append(self.inline(text, ctx))
            return j
        if name == 'compref':
            if self.compref_arity == 4:
                prefix, j = read_arg(s, i)
                kind, j = read_arg(s, j)
                label, j = read_arg(s, j)
                fallback, j = read_arg(s, j)
                out.append(self.companion(prefix.strip(), label.strip(), self.inline(kind, ctx).strip(),
                                          self.inline(fallback, ctx).strip(), ctx))
            else:
                prefix, j = read_arg(s, i)
                label, j = read_arg(s, j)
                out.append(self.companion(prefix.strip(), label.strip(), '',
                                          html.escape('%s:%s' % (prefix.strip(), label.strip())), ctx))
            return j
        if name == 'hchg':
            arg, j = read_arg(s, i)
            out.append('<span style="color:%s">%s</span>' % (HCHG, self.inline(arg, ctx)))
            return j
        if name == 'textcolor':
            col, j = read_arg(s, i)
            arg, j = read_arg(s, j)
            out.append('<span style="color:%s">%s</span>' % (COLOR_NAMES.get(col.split('!')[0], '#000000'),
                                                             self.inline(arg, ctx)))
            return j
        if name == 'texorpdfstring':
            a, j = read_arg(s, i)
            _, j = read_arg(s, j)
            out.append(self.inline(a, ctx))
            return j
        if name == 'tikz':
            j = i
            opt, j = read_optional(s, j)
            j = skip_ws(s, j)
            if j < n and s[j] == '{':
                _, j2 = read_group(s, j)
            else:
                j2 = s.find(';', j) + 1
            code = s[i - len('\\tikz'):j2]
            out.append(self.pictogram(code, ctx))
            return j2
        if name == 'includegraphics':
            opt, j = read_optional(s, i)
            path, j = read_arg(s, j)
            out.append(self.pictogram(s[i - len('\\includegraphics'):j], ctx))
            return j
        if name == 'begin':
            env, j = read_group(s, skip_ws(s, i))
            env = env.strip()
            cend, after = find_env_end(s, j, env)
            if env == 'tikzpicture':
                out.append(self.pictogram(s[i - len('\\begin'):after], ctx))
            elif env in ('minipage', 'center', 'flushleft', 'flushright') or env in TRANSPARENT_ENVS:
                k = j
                if env == 'minipage':
                    _, k = read_optional(s, k)
                    _, k = read_arg(s, k)
                out.append(self.inline(s[k:cend], ctx))
            elif env in DISPLAY_ENVS:
                out.append('$$' + self.math(s[j:cend], ctx, display=True).replace('\n', ' ') + '$$')
                self.warn('display-inside-inline', env)
            else:
                self.warn('inline-environment', env)
                out.append(self.inline(s[j:cend], ctx))
            return after
        if name == 'end':
            _, j = read_arg(s, i)
            return j
        if name in ('newcommand', 'renewcommand', 'providecommand'):
            j = skip_ws(s, i)
            _, j = read_arg(s, j)
            _, j = read_optional(s, j)
            _, j = read_optional(s, j)
            _, j = read_arg(s, j)
            return j
        if name == 'parbox':
            _, j = read_optional(s, i)
            _, j = read_arg(s, j)
            arg, j = read_arg(s, j)
            out.append(self.inline(arg, ctx))
            return j
        if name in ('resizebox', 'scalebox'):
            _, j = read_arg(s, i)
            if name == 'resizebox':
                _, j = read_arg(s, j)
            arg, j = read_arg(s, j)
            out.append(self.inline(arg, ctx))
            return j
        if name in ('caption', 'bibitem', 'item', 'section', 'subsection'):
            self.warn('stray-command', name)
        if name in SKIP_NOARG:
            if name in ('pagebreak', 'nopagebreak', 'linebreak', 'nolinebreak'):
                _, i = read_optional(s, self.skip_star(s, i))  # \pagebreak[3]: the priority is not text
            return skip_ws(s, self.skip_star(s, i)) if name not in ('par',) else i
        if name in SKIP_ARGS:
            j = self.skip_star(s, i)
            _, j = read_optional(s, j)
            for _ in range(SKIP_ARGS[name]):
                _, j = read_arg(s, j)
            if name == 'hspace':
                out.append(' ')
            return j
        if name in TEXT_SYMBOLS:
            out.append(TEXT_SYMBOLS[name])
            j = i
            if i < n and s[i] == '{' and s.startswith('{}', i):
                j = i + 2
            elif name not in ('quad', 'qquad', 'enspace', 'thinspace', 'newline'):
                j = skip_ws(s, i) if (i < n and s[i] in ' \t\n') else i
            return j
        if name in ACCENTS:
            arg, j = read_arg(s, i)
            out.append(self.accent(name, arg))
            return j
        if name in self.macros:
            mac = self.macros[name]
            args, j = [], i
            if mac.default is not None:
                opt, j2 = read_optional(s, j)
                args.append(opt if opt is not None else mac.default)
                j = j2 if opt is not None else j
                rest = mac.nargs - 1
            else:
                rest = mac.nargs
            for _ in range(rest):
                a, j = read_arg(s, j)
                args.append(a)
            body = mac.body
            for k, a in enumerate(args, 1):
                body = body.replace('#%d' % k, a)
            if mac.nargs == 0 and j < n and s[j] in ' \t\n':
                pass
            if re.search(r'\\(mathbb|mathrm|mathcal|operatorname|mathfrak|mathscr|[A-Za-z]+_)', body) and not \
                    re.search(r'\\(compref|href|ghlink)', body):
                out.append(self.inline_math(body, ctx))
                self.note('math-macro-in-text', '\\' + name)
            else:
                out.append(self.inline(body, ctx))
            return j
        # unknown command: keep argument text
        if self.final:
            self.warn('unknown-command', '\\' + name)
        j = i
        while j < n and s[j] == '{':
            arg, j = read_group(s, j)
            out.append(self.inline(arg, ctx))
        return j

    def symbol(self, sym, s, i, out, ctx):
        table = {'%': '%', '&': '&amp;', '$': '&#36;', '#': '#', '_': '_', '{': '{', '}': '}', ' ': ' ', ',': '\u2009',
                 ';': ' ', ':': ' ', '!': '', '/': '', '-': '', '@': '', '>': ' ', '\n': ' ', '\t': ' ', '|': '‖'}
        if sym == '\\':
            j = i
            if j < len(s) and s[j] == '*':
                j += 1
            opt, j2 = read_optional(s, j)
            out.append('<br>')
            return j2 if opt is not None else j
        if sym in ACCENTS:
            arg, j = read_arg(s, i)
            out.append(self.accent(sym, arg))
            return j
        if sym == ' ':
            self.protect_stop(out, '\\ ')
        if sym in table:
            out.append(table[sym])
            return i
        self.warn('unknown-symbol', '\\' + sym)
        return i

    @staticmethod
    def accent(kind, arg):
        base = arg.strip('{}').replace('\\i', 'i').replace('\\j', 'j') or ' '
        import unicodedata
        return unicodedata.normalize('NFC', base[0] + ACCENTS[kind] + base[1:])

    # ---------------- figures and pictograms ----------------
    def pictogram(self, code, ctx):
        h = sha(code, 12)
        path = 'figures/%s-pict-%s.png' % (self.prefix, h)
        styles = []
        for st in re.findall(r'\b(f[a-z]+)\b', code):
            if st in LINE_STYLE_WORDS and LINE_STYLE_WORDS[st] not in styles:
                styles.append(LINE_STYLE_WORDS[st])
        ends = [norm_ws(self.expand(t)) for t in re.findall(r'\\node\b[^;{]*\{\$(.*?)\$\}\s*;', code)]
        alt = ' then '.join(styles) or 'pictogram'
        if ends:
            alt += ' between ' + ' and '.join(ends) if len(ends) == 2 else ', ' + ', '.join(ends)
        alt = 'Line pictogram: ' + alt
        self.figure_jobs.append({'kind': 'pict', 'path': path, 'code': code, 'hash': h})
        self.note('inline-pictogram', path)
        return '<img src="%s" alt="%s" data-pictogram="%s" style="display:inline-block;vertical-align:middle;margin:0 2px;max-height:none">' % (
            path, html.escape(alt), h)

    def explicit_width(self, body):
        m = re.search(r'\\includegraphics\s*\[[^\]]*width\s*=\s*([\d.]*)\s*\\(textwidth|linewidth|columnwidth)', body)
        if not m:
            m = re.search(r'\\resizebox\s*\{\s*([\d.]*)\s*\\(textwidth|linewidth|columnwidth)', body)
        if m:
            return float(m.group(1) or 1)
        return None

    def figure(self, content, base, offset, ctx):
        cap_m = CAPTION.search(content)
        caption, label, body = None, None, content
        if cap_m:
            k = cap_m.end()
            _, k = read_optional(content, k)
            caption, k = read_arg(content, k)
            body = content[:cap_m.start()] + content[k:]
        labels = top_level_labels(body)
        body = re.sub(r'\\label\s*\{[^}]*\}', '', body)
        if not labels and caption:
            labels = top_level_labels(caption)
        number = self.step('figure') if caption is not None else ''
        bid = self.label_id(labels[0]) if labels else self.hash_id('fig', content)
        for lab in labels:
            self.register(lab, bid, number, 'figure')
        self.pending_prefix_block(ctx, offset)
        self.image_block(body, caption, number, offset, ctx, bid=bid)

    def image_block(self, body, caption, number, offset, ctx, bid=None):
        bid = bid or self.hash_id('fig', body)
        path = 'figures/%s.png' % (bid if bid.startswith(self.prefix) else self.prefix + '-' + bid)
        width = self.explicit_width(body)
        sub = ctx.child(anchor=bid, label_number=number)
        cap_html = ''
        if caption is not None:
            cap_html = self.inline(re.sub(r'\\label\s*\{[^}]*\}', '', caption), sub).strip()
            cap_html = '<p><strong>Figure %s.</strong> %s</p>' % (number, cap_html) if number else '<p>%s</p>' % cap_html
        alt = ('Figure %s' % number) if number else 'Figure'
        block = {'id': bid, 'type': 'image', 'source': path, 'image': {'src': path, 'alt': alt}, 'caption': cap_html,
                 'alt': alt}
        if width:
            block['image']['displayWidth'] = round(min(1.0, width), 3)
        self.emit(block, ctx, offset)
        self.figure_jobs.append({'kind': 'figure', 'path': path, 'code': body, 'hash': sha(body, 12), 'blockId': bid,
                                 'explicitWidth': width})

    # ---------------- tables ----------------
    def table(self, content, base, offset, ctx):
        cap_m = CAPTION.search(content)
        caption, cap_pos = None, None
        if cap_m:
            k = cap_m.end()
            _, k = read_optional(content, k)
            caption, k = read_arg(content, k)
            cap_pos = cap_m.start()
        labels = top_level_labels(content)
        if caption is not None:
            labels += [lab for lab in top_level_labels(caption) if lab not in labels]
        tabulars = []
        for m in re.finditer(r'\\begin\{(%s)\}' % '|'.join(re.escape(e) for e in TABULAR_ENVS), content):
            if any(a <= m.start() < b for a, b, _ in tabulars):
                continue
            cend, after = find_env_end(content, m.end(), m.group(1))
            tabulars.append((m.start(), after, content[m.start():after]))
        number = self.step('table') if caption is not None else ''
        bid = self.label_id(labels[0]) if labels else self.hash_id('tab', content)
        for lab in labels:
            self.register(lab, bid, number, 'table')
        sub = ctx.child(anchor=bid, label_number=number)
        self.pending_prefix_block(ctx, offset)
        cap_block = None
        if caption is not None:
            cap_html = self.inline(re.sub(r'\\label\s*\{[^}]*\}', '', caption), sub).strip()
            cap_block = {'id': self.new_id(bid + '-caption'), 'type': 'paragraph',
                         'source': '<p><strong>Table %s.</strong> %s</p>' % (number, cap_html), 'tableCaptionOf': bid}
        if not tabulars:
            self.warn('table-without-tabular', bid)
        above = cap_pos is not None and tabulars and cap_pos < tabulars[0][0]
        if cap_block and (above or not tabulars):
            self.emit(cap_block, ctx, offset)
            if above:
                self.registry_retarget(labels, cap_block['id'])
        for n, (_a, _b, tab) in enumerate(tabulars):
            self.table_block(tab, bid if n == 0 else None, offset, ctx)
        if cap_block and tabulars and not above:
            self.emit(cap_block, ctx, offset)

    def registry_retarget(self, labels, bid):
        for lab in labels:
            if lab in self.registry:
                self.registry[lab]['id'] = bid

    def table_block(self, tab, bid, offset, ctx):
        m = re.match(r'\\begin\{([^}]+)\}', tab)
        env = m.group(1)
        k = m.end()
        if env in ('tabularx', 'tabular*', 'tabulary'):
            _, k = read_arg(tab, k)
        _, k = read_optional(tab, k)
        spec, k = read_arg(tab, k)
        cend, _ = find_env_end(tab, k, env)
        body = tab[k:cend]
        if env == 'longtable':
            body = self.longtable_body(body)
        aligns = self.colspec(spec)
        rows = split_top(body, '\\\\')
        html_rows, header_done, saw_rule_top = [], False, False
        n_header = None
        parsed = []
        for row in rows:
            r = row
            rules = re.findall(r'\\(toprule|midrule|bottomrule|hline|cline|cmidrule|addlinespace)\b', r)
            r = re.sub(r'\\(toprule|bottomrule|hline|addlinespace)(\[[^\]]*\])?', '', r)
            r = re.sub(r'\\cmidrule(\([^)]*\))?\{[^}]*\}', '', r)
            r = re.sub(r'\\cline\{[^}]*\}', '', r)
            has_mid = 'midrule' in rules
            r = re.sub(r'\\midrule(\[[^\]]*\])?', '', r)
            r = re.sub(r'^\s*\\(renewcommand\{\\arraystretch\}\{[^}]*\}|setlength\{[^}]*\}\{[^}]*\}|scriptsize|footnotesize|small)\s*', '', r)
            if has_mid and n_header is None:
                n_header = len(parsed)
            if not r.strip():
                continue
            parsed.append(r)
        if n_header is None:
            n_header = 0
        for ri, r in enumerate(parsed):
            cells = split_top(r, '&')
            tag = 'th' if ri < n_header else 'td'
            col = 0
            tds = []
            for cell in cells:
                span, align, content = 1, None, cell
                mm = re.match(r'\s*\\multicolumn\s*(?=\{)', cell)
                if mm:
                    (cnt, mspec, content), _ = brace_args(cell, mm.end(), 3)
                    span = int(cnt.strip())
                    al = self.colspec(mspec)
                    align = al[0] if al else None
                else:
                    align = aligns[col] if col < len(aligns) else None
                inner = self.inline(content, ctx.child(anchor=bid)).strip()
                attrs = ''
                if span > 1:
                    attrs += ' colspan="%d"' % span
                if align in ('center', 'right'):
                    attrs += ' style="text-align:%s"' % align
                tds.append('<%s%s>%s</%s>' % (tag, attrs, inner, tag))
                col += span
            html_rows.append('<tr>%s</tr>' % ''.join(tds))
        source = '<table>%s</table>' % ''.join(html_rows)
        tid = bid or self.hash_id('tab', tab)
        self.emit({'id': tid, 'type': 'table', 'source': source}, ctx, offset)
        return tid

    def longtable_body(self, body):
        """longtable: keep the first-page head (\\endfirsthead, else \\endhead), the rows and the last foot; drop the
        repeated continuation head and the page-break foot (\\endfoot), which the PDF prints only at page breaks."""
        parts = re.split(r'\\(endfirsthead|endhead|endfoot|endlastfoot)(?![A-Za-z])', body)
        if len(parts) == 1:
            return body
        seg = {}
        for k in range(1, len(parts), 2):
            seg[parts[k]] = parts[k - 1]
        rows = parts[-1]
        head = seg.get('endfirsthead', seg.get('endhead', ''))
        dropped = [x for x in ('endhead', 'endfoot') if x in seg and not (x == 'endhead' and 'endfirsthead' not in seg)]
        if dropped:
            self.note('longtable-repeated-parts-dropped', ', '.join('\\' + x for x in dropped))
        return head + rows + seg.get('endlastfoot', '')

    @staticmethod
    def colspec(spec):
        out, i = [], 0
        spec = re.sub(r'@\{[^}]*\}|!\{[^}]*\}|>\{[^}]*\}|<\{[^}]*\}|\|', '', spec)
        while i < len(spec):
            c = spec[i]
            if c == '*':
                m = re.match(r'\*\{(\d+)\}\{([^}]*)\}', spec[i:])
                if m:
                    out += Converter.colspec(m.group(2)) * int(m.group(1))
                    i += m.end()
                    continue
            if c in 'lLX':
                out.append('left')
            elif c in 'cC':
                out.append('center')
            elif c in 'rR':
                out.append('right')
            elif c in 'pmb':
                out.append('left')
                if i + 1 < len(spec) and spec[i + 1] == '{':
                    _, j = read_group(spec, i + 1)
                    i = j
                    continue
            i += 1
        return out

    # ---------------- bibliography ----------------
    def bib_id(self, key):
        return '%s-bib-%s' % (self.prefix, re.sub(r'[^A-Za-z0-9_-]+', '-', key))

    def bibliography(self, body, base, offset, ctx):
        self.emit({'id': self.new_id(self.prefix + '-references'), 'type': 'heading', 'level': 1,
                   'source': 'References'}, ctx, offset)
        self.headings.append({'id': self.blocks[-1]['id'], 'level': 1, 'number': '', 'title': 'References',
                              'star': True, 'name': 'section'})
        parts = re.split(r'(\\bibitem)', body)
        n = 0
        pos = len(parts[0])
        for k in range(1, len(parts), 2):
            chunk = parts[k + 1]
            opt, j = read_optional(chunk, 0)
            key, j = read_arg(chunk, j)
            key = key.strip()
            n += 1
            num = self.aux['bibcite'].get(key, str(n))
            text = self.inline(chunk[j:], ctx.child(anchor=None)).strip()
            bid = self.bib_id(key)
            self.used_ids.add(bid)
            self.emit({'id': bid, 'type': 'paragraph', 'bibKey': key,
                       'source': '<ul class="reader-bibliography" style="list-style:none;padding-left:0;margin:0">'
                                 '<li>[%s] %s</li></ul>' % (num, text)}, ctx, base + pos)
            pos += len(parts[k]) + len(chunk)

    # ---------------- contents ----------------
    def contents_blocks(self):
        toc_pages = {e['number']: e['page'] for e in self.aux['toc'] if e['number']}
        toc_pages_title = {norm_ws(e['title']): e['page'] for e in self.aux['toc']}
        out = [{'id': self.prefix + '-contents', 'type': 'heading', 'level': 2, 'source': 'Contents'}]
        for h in self.headings:
            if h['level'] > 2:
                continue
            label = (h['number'] + ' ' + h['title']) if h['number'] else h['title']
            page = toc_pages.get(h['number']) if h['number'] else toc_pages_title.get(norm_ws(h['title']))
            indent = '\u3000' if h['level'] == 2 else ''
            src = '<p>%s<a href="#%s">%s</a>%s</p>' % (indent, h['id'], label, ('\u3000(p.\u00a0%s)' % page) if page else '')
            out.append({'id': '%s-toc-%s' % (self.prefix, h['id'][len(self.prefix) + 1:])[:100], 'type': 'paragraph',
                        'source': src})
        return out

    # ---------------- assemble ----------------
    def document(self):
        blocks = [b for b in self.blocks]
        first_section = next((k for k, b in enumerate(blocks) if b['type'] == 'heading' and b.get('level') == 1
                              and b.get('sourceLabel') != 'title'), len(blocks))
        toc = self.contents_blocks()
        for b in toc:
            b['sourceBlockUrl'] = BLOB + 'papers/%s/main.tex' % self.folder
        blocks[first_section:first_section] = toc
        clean = []
        for b in blocks:
            b = {k: v for k, v in b.items() if k not in ('footnote', 'tableCaptionOf', 'bibKey')}
            clean.append(b)
        title = getattr(self, 'plain_title', None) or self.info.get('pdftitle') or re.sub(r'<[^>]+>|\$', '', self.blocks[0]['source'])
        return {'id': self.doc_id, 'title': norm_ws(title), 'sourceUrl': BLOB + 'papers/%s/main.tex' % self.folder,
                'pagination': {'chapterLevel': 1, 'frontMatterLabel': 'Title, abstract and contents'},
                'blocks': clean}


# --------------------------------------------------------------------------------------------
# Figures: one pdflatex run with the paper's own preamble, pdfcrop, pdftoppm -r 200
# --------------------------------------------------------------------------------------------

def run_measured(cmd, cwd, log, env=None, timeout=900):
    """Run one heavy process with /usr/bin/time -l; return (returncode, max_rss_bytes)."""
    full = ['/usr/bin/time', '-l'] + cmd
    with open(log, 'w') as fh:
        proc = subprocess.run(full, cwd=cwd, stdout=fh, stderr=subprocess.PIPE, text=True, env=env, timeout=timeout)
    rss = re.search(r'(\d+)\s+maximum resident set size', proc.stderr)
    return proc.returncode, int(rss.group(1)) if rss else None, proc.stderr[-2000:]


def build_figures(conv: Converter, out_dir: Path, report):
    jobs, seen = [], set()
    for job in conv.figure_jobs:
        if job['path'] in seen:
            continue
        seen.add(job['path'])
        jobs.append(job)
    figdir = out_dir / 'figures'
    figdir.mkdir(parents=True, exist_ok=True)
    cache = out_dir / 'figcache'
    cache.mkdir(exist_ok=True)
    pre_hash = sha(conv.src.raw_preamble, 16)
    aux_text = (conv.dir / 'main.aux').read_text(errors='replace') if (conv.dir / 'main.aux').exists() else ''
    aux_hash = sha(aux_text, 16)
    todo = []
    for job in jobs:
        uses_refs = bool(re.search(r'\\(ref|eqref|cite|pageref)\b', job['code']))
        job['key'] = sha(pre_hash + job['kind'] + job['code'] + (aux_hash if uses_refs else ''), 20)
        if not (cache / (job['key'] + '.png')).exists() or not (cache / (job['key'] + '.json')).exists():
            todo.append(job)
    measurements = []
    if todo:
        build = out_dir / 'figbuild'
        if build.exists():
            shutil.rmtree(build)
        mirror = build / 'mirror' / conv.folder
        mirror.mkdir(parents=True)
        for f in conv.dir.iterdir():
            if f.is_file() and f.suffix in ('.tex', '.aux', '.pdf', '.png', '.jpg', '.sty', '.cls') and f.name != 'main.pdf':
                shutil.copy2(f, mirror / f.name)
            elif f.is_dir() and f.name == 'xr':
                shutil.copytree(f, mirror / 'xr')
        for key, (folder, _p, _d) in PAPERS.items():
            other = conv.dir.parent / folder / 'main.aux'
            if folder != conv.folder and other.exists():
                (build / 'mirror' / folder).mkdir(exist_ok=True)
                shutil.copy2(other, build / 'mirror' / folder / 'main.aux')
        shutil.copy2(conv.dir / 'main.aux', mirror / 'readerfigs.aux') if (conv.dir / 'main.aux').exists() else None
        doc = [conv.src.raw_preamble.rstrip(), '\\usepackage[active,tightpage]{preview}',
               '\\setlength\\PreviewBorder{2pt}', '\\begin{document}', '\\typeout{READERTEXTWIDTH=\\the\\textwidth}']
        for job in todo:
            if job['kind'] == 'figure':
                doc.append('\\begin{preview}\\begin{minipage}{\\textwidth}\\centering\n%s\n\\end{minipage}\\end{preview}'
                           % job['code'].strip())
            else:
                doc.append('\\begin{preview}{\\scriptsize %s}\\end{preview}' % job['code'].strip())
        doc.append('\\end{document}')
        (mirror / 'readerfigs.tex').write_text('\n'.join(doc) + '\n')
        before = {p.name: p.stat().st_mtime for p in conv.dir.iterdir()}
        rc, rss, err = run_measured(['/Library/TeX/texbin/pdflatex', '-interaction=nonstopmode', '-halt-on-error',
                                     'readerfigs.tex'], mirror, build / 'pdflatex.out')
        measurements.append({'step': 'pdflatex', 'maxRSSBytes': rss, 'returncode': rc})
        if rc != 0 or not (mirror / 'readerfigs.pdf').exists():
            tail = (mirror / 'readerfigs.log').read_text(errors='replace')[-3000:] if (mirror / 'readerfigs.log').exists() else err
            raise ConversionError('Figure compile failed:\n' + tail)
        logtext = (mirror / 'readerfigs.log').read_text(errors='replace')
        tw = re.search(r'READERTEXTWIDTH=([\d.]+)pt', logtext)
        textwidth = float(tw.group(1)) if tw else 479.0
        rc, rss, err = run_measured(['/Library/TeX/texbin/pdfcrop', '--margins', '2', 'readerfigs.pdf', 'cropped.pdf'],
                                    mirror, build / 'pdfcrop.out')
        measurements.append({'step': 'pdfcrop', 'maxRSSBytes': rss, 'returncode': rc})
        if rc != 0:
            raise ConversionError('pdfcrop failed: ' + err)
        info = subprocess.run(['pdfinfo', '-f', '1', '-l', str(len(todo)), 'cropped.pdf'], cwd=mirror,
                              capture_output=True, text=True).stdout
        sizes = [(float(a), float(b)) for a, b in re.findall(r'Page\s+\d+\s+size:\s+([\d.]+) x ([\d.]+) pts', info)]
        if len(sizes) != len(todo):
            raise ConversionError('Expected %d figure pages, found %d' % (len(todo), len(sizes)))
        rc, rss, err = run_measured(['pdftoppm', '-r', '200', '-png', 'cropped.pdf', 'page'], mirror,
                                    build / 'pdftoppm.out')
        measurements.append({'step': 'pdftoppm', 'maxRSSBytes': rss, 'returncode': rc})
        pages = sorted(mirror.glob('page-*.png'), key=lambda p: int(re.search(r'(\d+)\.png$', p.name).group(1)))
        if len(pages) != len(todo):
            raise ConversionError('pdftoppm produced %d pages for %d figures' % (len(pages), len(todo)))
        for job, page, (w, h) in zip(todo, pages, sizes):
            shutil.copy2(page, cache / (job['key'] + '.png'))
            (cache / (job['key'] + '.json')).write_text(json.dumps({'widthPt': w, 'heightPt': h, 'textwidthPt': textwidth}))
        after = {p.name: p.stat().st_mtime for p in conv.dir.iterdir()}
        if before != after:
            raise ConversionError('Paper folder changed during the figure build (must not happen)')
        shutil.rmtree(build)
    widths = {}
    for job in jobs:
        meta = json.loads((cache / (job['key'] + '.json')).read_text())
        shutil.copy2(cache / (job['key'] + '.png'), out_dir / job['path'])
        widths[job['path']] = meta
    # attach sizes
    for b in conv.blocks:
        if b['type'] == 'image':
            meta = widths.get(b['image']['src'])
            if meta and 'displayWidth' not in b['image']:
                b['image']['displayWidth'] = round(max(0.05, min(1.0, meta['widthPt'] / meta['textwidthPt'])), 3)
        src = b.get('source', '')
        if 'data-pictogram' in src:
            def size(m):
                meta = widths.get(m.group(1))
                em = round((meta['widthPt'] - 4) / TEXTSIZE_PT, 2) if meta else 3
                return m.group(0).replace('style="', 'style="width:%sem;' % em, 1)
            b['source'] = re.sub(r'<img src="([^"]+)"[^>]*data-pictogram="[^"]+"[^>]*>', size, src)
    report['figureBuild'] = {'jobs': len(jobs), 'compiled': len(todo), 'cached': len(jobs) - len(todo),
                             'measurements': measurements}


# --------------------------------------------------------------------------------------------
# Checks: links, KaTeX, coverage
# --------------------------------------------------------------------------------------------

KATEX_SCRIPT = r'''
const katex=require('katex');const fs=require('fs');
const doc=JSON.parse(fs.readFileSync(process.argv[process.argv.length-1],'utf8'));
const opts=d=>({displayMode:d,throwOnError:true,strict:'ignore',trust:false});
let count={display:0,inline:0},errors=[];
function scan(id,s){
  const pats=[[/\$\$([\s\S]*?)\$\$/g,true],[/\\\[([\s\S]*?)\\\]/g,true],[/\$`([\s\S]*?)`\$/g,false],[/\\\(([\s\S]*?)\\\)/g,false],[/(?<!\\)\$([^$\n]+?)\$/g,false]];
  for(const [re,display] of pats){s=s.replace(re,(m,t)=>{count[display?'display':'inline']++;try{katex.renderToString(t,opts(display));katex.renderToString(t,opts(true));}catch(e){errors.push({blockId:id,tex:t,display,error:e.message});}return ' ';});}
}
for(const b of doc.blocks){
  if(b.type==='equation'){count.display++;try{katex.renderToString(b.source,opts(true));}catch(e){errors.push({blockId:b.id,tex:b.source,display:true,error:e.message});}continue;}
  scan(b.id,b.type==='image'?(b.caption||''):b.source);
}
process.stdout.write(JSON.stringify({passed:!errors.length,count,errors}));
'''


def katex_check(doc_path, runtime):
    env = os.environ.copy()
    paths = runtime.get('node_modules', [])
    env['NODE_PATH'] = os.pathsep.join(paths if isinstance(paths, list) else [paths])
    res = subprocess.run([runtime['node'], '-e', KATEX_SCRIPT, str(doc_path)], capture_output=True, text=True, env=env,
                         timeout=300)
    if res.returncode:
        raise ConversionError('KaTeX check failed to run: ' + res.stderr[-1500:])
    return json.loads(res.stdout)


def link_check(doc):
    ids = {b['id'] for b in doc['blocks']}
    missing, external = [], 0
    for b in doc['blocks']:
        for src in (b.get('source', ''), b.get('caption', '')):
            for href in re.findall(r'href="([^"]+)"', src):
                if href.startswith('#'):
                    if href[1:] not in ids:
                        missing.append({'blockId': b['id'], 'href': href})
                else:
                    external += 1
    return {'passed': not missing, 'missing': missing, 'externalLinks': external}


def coverage(conv: Converter, doc):
    blocks = doc['blocks']
    dests = pdf_dests(conv.dir / 'main.pdf')
    aux = conv.aux

    def dest_set(prefix):
        return sorted({d[len(prefix):] for d in dests if d.startswith(prefix)}, key=natkey)

    def natkey(x):
        return [int(t) if t.isdigit() else t for t in re.split(r'(\d+)', x)]

    tags = []
    for b in blocks:
        if b['type'] == 'equation':
            tags += re.findall(r'\\tag\{([^}]*)\}', b['source'])
    heads = {1: [], 2: [], 3: []}
    for b in blocks:
        if b['type'] == 'heading' and b.get('level') in heads:
            m = re.match(r'([A-Z]|\d+)((?:\.\d+)*)\s', b['source'])
            if m and b.get('sourceLabel') != 'title':
                heads[b['level']].append(m.group(0).strip())
    # theorem-like statements per counter (hyperref anchors <counter>.<number>; shared counters share anchors)
    thm = []
    counter_of = {t['name']: t['counter'] for t in conv.theorems.values() if t['counter']}
    names = '|'.join(re.escape(n) for n in sorted(counter_of, key=len, reverse=True))
    for b in blocks:
        if b['type'] == 'callout' and names:
            m = re.match(r'<p><strong>(%s) ([A-Z0-9.]+)</strong>' % names, b['source'])
            if m:
                thm.append(counter_of[m.group(1)] + '.' + m.group(2))
    figs = [re.match(r'<p><strong>Figure ([^<]+)\.</strong>', b.get('caption', '')).group(1)
            for b in blocks if b['type'] == 'image' and re.match(r'<p><strong>Figure ', b.get('caption', ''))]
    tabs = [re.match(r'<p><strong>Table ([^<]+)\.</strong>', b['source']).group(1)
            for b in blocks if b['type'] == 'paragraph' and b['source'].startswith('<p><strong>Table ')]
    notes = [b for b in blocks if re.match(r'<p>\[\d+\] ', b.get('source', '')) and b['id'].startswith(conv.prefix + '-fn-')]
    bib = [b for b in blocks if b['id'].startswith(conv.prefix + '-bib-')]
    proofs_src = len(re.findall(r'\\begin\{proof\}', conv.src.text))
    proofs = [b for b in blocks if b.get('blockStyle') == 'quote' and b['id'].startswith(conv.prefix + '-proof-')]
    tables_json = [b for b in blocks if b['type'] == 'table']
    images_json = [b for b in blocks if b['type'] == 'image']
    pdf = {
        'sections': [e['number'] for e in aux['toc'] if e['level'] == 'section' and e['number']],
        'subsections': [e['number'] for e in aux['toc'] if e['level'] == 'subsection' and e['number']],
        'subsubsectionsPdfDests': dest_set('subsubsection.'),
        'equations': dest_set('equation.'),
        'theorems': sorted((c + '.' + x for c in set(counter_of.values()) for x in dest_set(c + '.')), key=natkey),
        'figures': [e['number'] for e in aux['lof']],
        'tables': [e['number'] for e in aux['lot']],
        'footnotes': dest_set('Hfootnote.'),
        'bibliography': sorted(aux['bibcite']),
    }
    json_side = {
        'sections': heads[1], 'subsections': heads[2], 'subsubsections': heads[3],
        'equations': sorted(tags, key=natkey), 'theorems': sorted(thm, key=natkey), 'figures': figs, 'tables': tabs,
        'footnotes': [str(i) for i in range(1, len(notes) + 1)], 'bibliography': sorted(b['id'][len(conv.prefix) + 5:] for b in bib),
    }
    rows = []

    def compare(name, a, b, note=''):
        rows.append({'object': name, 'pdfOrAux': len(a), 'json': len(b), 'match': list(a) == list(b),
                     'onlyInPdf': [x for x in a if x not in b][:20], 'onlyInJson': [x for x in b if x not in a][:20],
                     'note': note})
    compare('sections (aux toc)', pdf['sections'], json_side['sections'])
    compare('subsections (aux toc)', pdf['subsections'], json_side['subsections'])
    compare('subsubsections (pdf dests)', [x for x in pdf['subsubsectionsPdfDests']], json_side['subsubsections'])
    compare('numbered equations (pdf dests)', pdf['equations'], json_side['equations'])
    compare('theorem-type statements (pdf dests)', pdf['theorems'], json_side['theorems'])
    compare('figures (aux lof)', pdf['figures'], json_side['figures'])
    compare('tables (aux lot)', pdf['tables'], json_side['tables'])
    compare('footnotes (pdf dests)', pdf['footnotes'], json_side['footnotes'])
    bib_keys = sorted(re.sub(r'[^A-Za-z0-9_-]+', '-', k) for k in pdf['bibliography'])
    compare('bibliography entries (aux bibcite)', bib_keys, json_side['bibliography'])
    rows.append({'object': 'proofs (source \\begin{proof})', 'pdfOrAux': proofs_src, 'json': len(proofs),
                 'match': proofs_src == len(proofs)})
    tabular_src = len(re.findall(r'\\begin\{(?:%s)\}' % '|'.join(re.escape(e) for e in TABULAR_ENVS), conv.src.text))
    rows.append({'object': 'tabular environments (expanded source)', 'pdfOrAux': tabular_src, 'json': len(tables_json),
                 'match': tabular_src == len(tables_json)})
    aux_text = (conv.dir / 'main.aux').read_text(errors='replace') if (conv.dir / 'main.aux').exists() else ''
    aux_cited = sorted({k.strip() for grp in re.findall(r'\\citation\{([^}]+)\}', aux_text) for k in grp.split(',')} - {'*'})
    used = sorted(set(conv.cites_used))
    rows.append({'object': 'cited keys used in text (aux \\citation, comma lists split)', 'pdfOrAux': len(aux_cited),
                 'json': len(used), 'match': aux_cited == used,
                 'onlyInPdf': [x for x in aux_cited if x not in used][:20], 'onlyInJson': [x for x in used if x not in aux_cited][:20]})
    own = [lab for lab in aux['labels'] if not lab.startswith(('I:', 'II:', 'III:', 'S:'))]
    agree = [lab for lab in own if lab in conv.registry and conv.registry[lab]['number'] == aux['labels'][lab]['number']]
    rows.append({'object': 'labels (aux \\newlabel) registered with the aux number', 'pdfOrAux': len(own), 'json': len(agree),
                 'match': len(agree) == len(own), 'onlyInPdf': [x for x in own if x not in agree][:20]})
    # labels: computed vs aux
    mism = []
    for lab, ent in conv.registry.items():
        a = aux['labels'].get(lab)
        if a and a['number'] and ent['number'] and a['number'] != ent['number']:
            mism.append({'label': lab, 'aux': a['number'], 'computed': ent['number'], 'kind': ent['kind']})
    missing_in_source = [lab for lab in aux['labels'] if lab not in conv.registry and ':' in lab and not lab.startswith(('I:', 'II:', 'III:', 'S:'))]
    counts = {
        'blocks': len(blocks), 'paragraphs': sum(b['type'] == 'paragraph' for b in blocks),
        'headings': sum(b['type'] == 'heading' for b in blocks), 'equations': sum(b['type'] == 'equation' for b in blocks),
        'callouts': sum(b['type'] == 'callout' for b in blocks), 'tables': len(tables_json), 'images': len(images_json),
        'quotes': sum(b.get('blockStyle') == 'quote' for b in blocks),
        'inlinePictograms': sum(b.get('source', '').count('data-pictogram') for b in blocks),
        'children': sum('parentId' in b for b in blocks),
    }
    return {'pdf': str(conv.dir / 'main.pdf'), 'pdfMtime': (conv.dir / 'main.pdf').stat().st_mtime if (conv.dir / 'main.pdf').exists() else None,
            'newestSourceMtime': max(p.stat().st_mtime for p in conv.dir.glob('*.tex')),
            'comparison': rows, 'labelNumberMismatches': mism, 'auxLabelsNotSeenInSource': missing_in_source,
            'blockCounts': counts, 'citationKeys': sorted(set(conv.cites_used))}


# --------------------------------------------------------------------------------------------

def default_runtime():
    cfg = Path.home() / 'Library/Application Support/AcademicAudio/ReaderLibrary/config.json'
    path = json.loads(cfg.read_text())['creation_runtime']
    return json.loads(Path(path).read_text()), path


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('paper_dir', type=Path)
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--paper', choices=sorted(PAPERS), help='I, II or III (default: from the folder name)')
    ap.add_argument('--companion-readers', type=Path, help='JSON {prefix: {base, ids:{label: blockId}}} (Phase B)')
    ap.add_argument('--runtime', type=Path, help='reader runtime.json (default: the Library creation_runtime)')
    ap.add_argument('--no-figures', action='store_true')
    args = ap.parse_args()
    paper_dir = args.paper_dir.resolve()
    key = args.paper or next(k for k, v in PAPERS.items() if v[0] == paper_dir.name)
    out = args.out.resolve()
    if out == paper_dir or paper_dir in out.parents:
        raise SystemExit('Refusing to write inside the paper folder')
    out.mkdir(parents=True, exist_ok=True)
    readers = json.loads(args.companion_readers.read_text()) if args.companion_readers else {}
    if args.runtime:
        runtime, runtime_path = json.loads(args.runtime.read_text()), str(args.runtime)
    else:
        runtime, runtime_path = default_runtime()
    conv = Converter(paper_dir, key, out, readers)
    doc = conv.run()
    report = {'paper': key, 'paperDir': str(paper_dir), 'runtime': runtime_path}
    if not args.no_figures:
        build_figures(conv, out, report)
        doc = conv.document()
    (out / 'source-snapshot.tex').write_text(conv.src.text)
    (out / 'document.json').write_text(json.dumps(doc, ensure_ascii=False, indent=1))
    links = link_check(doc)
    kx = katex_check(out / 'document.json', runtime)
    (out / 'katex-check.json').write_text(json.dumps(kx, ensure_ascii=False, indent=1))
    cov = coverage(conv, doc)
    (out / 'coverage.json').write_text(json.dumps(cov, ensure_ascii=False, indent=1))
    from collections import Counter
    report.update({'warnings': conv.warnings, 'warningCounts': dict(Counter(w['kind'] for w in conv.warnings)),
                   'special': {k: sorted(set(v)) for k, v in conv.special.items()},
                   'companionPointers': conv.companion_log,
                   'companionSources': {k: {'auxPath': v['auxPath'], 'pdf': v['pdf'], 'docId': v['docId']}
                                        for k, v in conv.companions.items()},
                   'specialCounts': {k: len(v) for k, v in conv.special.items()}, 'links': links,
                   'labels': conv.registry, 'katex': {'passed': kx['passed'], 'count': kx['count'],
                                                      'errors': len(kx['errors'])}})
    (out / 'conversion-report.json').write_text(json.dumps(report, ensure_ascii=False, indent=1))
    summary = {'document': str(out / 'document.json'), 'blocks': len(doc['blocks']), 'katex': report['katex'],
               'links': {'passed': links['passed'], 'missing': len(links['missing'])},
               'warnings': report['warningCounts'], 'coverage': [(r['object'], r['pdfOrAux'], r['json'], r['match'])
                                                                for r in cov['comparison']],
               'labelNumberMismatches': len(cov['labelNumberMismatches'])}
    print(json.dumps(summary, ensure_ascii=False, indent=1))


if __name__ == '__main__':
    try:
        main()
    except ConversionError as e:
        print('tex2reader: ' + str(e), file=sys.stderr)
        raise SystemExit(1)
