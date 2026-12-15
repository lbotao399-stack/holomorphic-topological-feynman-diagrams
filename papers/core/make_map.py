#!/usr/bin/env python3
"""Methods -> theories matrix for sections/s00_map.tex.

For each method section (Part B) and each theory section (Parts C, D) count the
\\ref/\\eqref of the theory section into labels defined in the method section.
Writes sections/s00_matrix.tex (table input by s00_map.tex)."""
import re, glob, os

HERE = os.path.dirname(os.path.abspath(__file__))
SEC = os.path.join(HERE, 'sections')

METHODS = [  # (files, row label, section label)
    (['s04_representation', 's04n_nonlaman'], 'representation', 'sec:representation'),
    (['s05_vanishing'], 'vanishing, locality', 'sec:vanishing'),
    (['s06_moves'], 'moves, reach', 'sec:moves'),
    (['s07_series'], 'circuits, series', 'sec:series'),
    (['s08_periods'], 'periods, ring', 'sec:periods'),
    (['s09_values', 's10_evaluator'], 'values, evaluator', 'sec:values'),
    (['s11_quantization'], 'quantization', 'sec:quantization'),
]
THEORIES = [  # (files, column head)
    (['s12_low'], '1--2d'),
    (['s13_three'], '3d'),
    (['s14_four'], '4d'),
    (['s15_five'], '5d'),
    (['s16_six'], '6d'),
    (['s17_higher', 's17n_nine'], '8--10d'),
    (['s18_eleven'], '11d'),
    (['s19_holography', 's20_branes', 's21_bulk', 's22_lines'], 'Part~D'),
]


def read(stem):
    p = os.path.join(SEC, stem + '.tex')
    return open(p).read() if os.path.exists(p) else ''


def labels(stems):
    out = set()
    for s in stems:
        out |= set(re.findall(r'\\label\{([^}]*)\}', read(s)))
    return out


def refs(stems):
    out = []
    for s in stems:
        for m in re.finditer(r'\\(?:eq)?ref\{([^}]*)\}', read(s)):
            out += [x.strip() for x in m.group(1).split(',')]
    return out


def main():
    lab = {r: labels(f) for f, r, _ in METHODS}
    cols = [(h, refs(f)) for f, h in THEORIES]
    lines = [r'\begin{center}\small\renewcommand{\arraystretch}{1.15}',
             r'\begin{tabular}{@{}l' + 'c' * len(cols) + r'@{}}',
             r'method&' + '&'.join(h for h, _ in cols) + r'\\\hline']
    cnt = {(r, h): sum(1 for x in rs if x in lab[r]) for f, r, _ in METHODS for h, rs in cols}
    cols = [(h, rs) for h, rs in cols if any(cnt[(r, h)] for _, r, _ in METHODS)]
    lines[1] = r'\begin{tabular}{@{}l' + 'c' * len(cols) + r'@{}}'
    lines[2] = r'method&' + '&'.join(h for h, _ in cols) + r'\\\hline'
    for f, r, sl in METHODS:
        if not any(cnt[(r, h)] for h, _ in cols):
            continue
        row = [(r'\S\ref{sec:values}--\ref{sec:evaluator} %s' % r) if sl == 'sec:values' else (r'\S\ref{%s} %s' % (sl, r))]
        for h, rs in cols:
            k = cnt[(r, h)]
            row.append(str(k) if k else '')
        lines.append('&'.join(row) + r'\\')
    lines += [r'\end{tabular}', r'\end{center}']
    open(os.path.join(SEC, 's00_matrix.tex'), 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


def storyline(stem):
    s = read(stem)
    i = s.find('\\storyline{')
    if i < 0:
        return None
    j = i + len('\\storyline')
    out = []
    for _ in range(2):
        depth = 0; k = j
        while True:
            c = s[k]
            if c == '{': depth += 1
            elif c == '}':
                depth -= 1
                if depth == 0: break
            k += 1
        out.append(s[j + 1:k]); j = k + 1
    return out


def reading():
    main = open(os.path.join(HERE, 'main.tex')).read()
    stems = [m for m in re.findall(r'\\input\{sections/(s\d\d[a-z]*_[a-z]+)\}', main) if not m.startswith('s00')]
    lines = [r'\begin{center}\footnotesize\renewcommand{\arraystretch}{1.12}\setlength{\tabcolsep}{4pt}',
             r'\begin{longtable}{@{}l>{\raggedright\arraybackslash}p{0.93\linewidth}@{}}',
             r'\S&question; $\to$ answer\\\hline\endhead']
    part = {'s01': 'A', 's04': 'B', 's12': 'C', 's19': 'D', 's23': 'E'}
    for st in stems:
        sl = storyline(st)
        if not sl:
            continue
        if st[:3] in part:
            lines.append(r'\multicolumn{2}{@{}l}{\textbf{Part~\ref{part:%s}}}\\' % part[st[:3]])
        lab = re.search(r'\\label\{(sec:[^}]*)\}', read(st)).group(1)
        lines.append(r'\ref{%s}&%s\\*' % (lab, sl[0]))
        lines.append(r'&$\to$ %s\\' % sl[1])
    lines += [r'\end{longtable}', r'\end{center}']
    open(os.path.join(SEC, 's00_reading.tex'), 'w').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
    reading()
