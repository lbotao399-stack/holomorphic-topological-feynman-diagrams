#!/usr/bin/env python3
"""Write sections/s23_results.tex and sections/s24_open.tex from results/*.tsv, ref/ev_results.tsv and open/*.tsv.
Rows are placed by the section that holds their label (main.aux of the previous build); duplicates by label are dropped
(the writer's row wins over the evaluation row)."""
import glob, re, os

aux = open('main.aux').read() if os.path.exists('main.aux') else ''
sec_of = {}   # label -> section number string
num_of = {}   # label -> block number
for m in re.finditer(r'\\newlabel\{([^}]*)\}\{\{([^}]*)\}\{(\d+)\}', aux):
    lab, num = m.group(1), m.group(2)
    if lab.endswith('@cref'):
        continue
    sec_of[lab] = num.split('.')[0]
    num_of[lab] = num
sec_title = {}
for m in re.finditer(r'\\newlabel\{(sec:[^}]*)\}\{\{([^}]*)\}\{\d+\}\{([^}]*)\}', aux):
    sec_title[m.group(2)] = (m.group(1), m.group(3))

def rows_of(path):
    out = []
    for line in open(path):
        line = line.rstrip('\n')
        if not line.strip() or line.startswith('#'):
            continue
        c = line.split('\t')
        c += [''] * (6 - len(c))
        out.append(c[:6])
    return out

rows = {}
for c in rows_of('ref/ev_results.tsv'):
    rows[c[0]] = c
for f in sorted(glob.glob('results/*.tsv')):
    for c in rows_of(f):
        rows[c[0]] = c

# core paper: keep rows whose block this paper defines; links for labels it dropped
rows = {k: v for k, v in rows.items() if k in sec_of}
def relink(cell):
    return re.sub(r'(?:(?:Lemma|Theorem|Proposition|Corollary|Calculation|Definition|Axiom|Figure|Table)~)?\\(?:eq)?ref\{([^}]*)\}', lambda m: m.group(0) if m.group(1) in sec_of else '\\Uref{%s}' % m.group(1), cell)
for k in rows:
    rows[k] = [rows[k][0]] + [relink(x) for x in rows[k][1:]]

app_parent = {}
for num, (lab, tit) in sec_title.items():
    if lab.startswith('sec:app-'):
        par = 'sec:' + lab[len('sec:app-'):]
        for n2, (l2, t2) in sec_title.items():
            if l2 == par:
                app_parent[num] = n2
for lab in list(sec_of):
    if sec_of[lab] in app_parent:
        sec_of[lab] = app_parent[sec_of[lab]]

def secnum(lab):
    s = sec_of.get(lab, '')
    return int(s) if s.isdigit() else 999

METHOD = range(1, 12)      # Parts A, B
DIM = range(12, 23)        # Parts C, D

def esc(s):
    return s.replace('PaperI}', 'PaperI}')

def table(caption, label, keep):
    def bkey(c):
        parts = re.findall(r'\d+', num_of.get(c[0], ''))
        return (secnum(c[0]), [int(x) for x in parts], c[0])
    sel = sorted([c for c in rows.values() if secnum(c[0]) in keep], key=bkey)
    out = ['{\\footnotesize\\renewcommand{\\arraystretch}{1.12}\\setlength{\\tabcolsep}{4pt}',
           '\\begin{longtable}{@{}>{\\raggedright\\arraybackslash}p{0.17\\linewidth}>{\\raggedright\\arraybackslash}p{0.34\\linewidth}>{\\raggedright\\arraybackslash}p{0.18\\linewidth}>{\\raggedright\\arraybackslash}p{0.15\\linewidth}l r@{}}',
           '\\caption{%s}\\label{%s}\\\\' % (caption, label),
           'result&statement&scope&origin&status&block\\\\\\hline\\endfirsthead',
           'result&statement&scope&origin&status&block\\\\\\hline\\endhead']
    cur = None
    for c in sel:
        s = sec_of.get(c[0], '')
        if s != cur:
            cur = s
            t = sec_title.get(s, ('', ''))[1]
            out.append('\\multicolumn{6}{@{}l}{\\textbf{\\S{}%s\\enspace %s}}\\\\*' % (s, t))
        st = c[5].strip() or 'P'
        f = c[2] if ('$' in c[2] or '\\eqref' in c[2] or '\\' not in c[2]) else '$' + c[2] + '$'
        out.append('%s&%s&%s&%s&\\status{%s}&\\ref{%s}\\\\' % (c[1], f, c[3], c[4], st, c[0]))
    out.append('\\end{longtable}}')
    return '\n'.join(out)

res = ['\\begin{landscape}',
       '\\section{Results}\\label{sec:results}',
       '\\storyline{Which statements does the paper establish, on which scope, from which origin and with which status?}{Tables~\\ref{tab:res-method} and~\\ref{tab:res-dim}}',
       'Origin: factor of \\eqref{eq:origin} or source object; status: Axiom~\\ref{ax:status}; block: proof, calculation or import.',
       'All 311 results of the complete version: \\Repo{catalogue/results.tsv}.',
       table('Results by method: Parts~\\ref{part:A} and~\\ref{part:B}.', 'tab:res-method', METHOD),
       table('Results by dimension: Parts~\\ref{part:C} and~\\ref{part:D}.', 'tab:res-dim', DIM),
       '\\end{landscape}',
       '']
open('sections/s23_results.tex', 'w').write('\n'.join(res))

op = []
for f in sorted(glob.glob('open/*.tsv')):
    for c in rows_of(f):
        op.append(c)
op = [c for c in op if c[3].strip() in sec_of]
op = [[relink(x) for x in c] for c in op]
op.sort(key=lambda c: (secnum(c[3].strip()), c[3]))
out = ['\\begin{landscape}',
       '\\section{Open problems}\\label{sec:open}',
       '\\storyline{Which statements of the sources remain open, and where do they sit?}{Table~\\ref{tab:open}}',
       'Open problems at the blocks of this paper; all open problems of the complete version: \\Repo{catalogue/open_problems.tsv}.',
       '{\\footnotesize\\renewcommand{\\arraystretch}{1.12}\\setlength{\\tabcolsep}{4pt}',
       '\\begin{longtable}{@{}>{\\raggedright\\arraybackslash}p{0.22\\linewidth}>{\\raggedright\\arraybackslash}p{0.62\\linewidth}l r@{}}',
       '\\caption{Open problems; status \\status{O} (Axiom~\\ref{ax:status}); block: where the problem arises.}\\label{tab:open}\\\\',
       'problem&statement&status&block\\\\\\hline\\endfirsthead',
       'problem&statement&status&block\\\\\\hline\\endhead']
cur = None
for c in op:
    lab = c[3].strip()
    s = sec_of.get(lab, '')
    if s != cur:
        cur = s
        t = sec_title.get(s, ('', ''))[1]
        out.append('\\multicolumn{4}{@{}l}{\\textbf{\\S{}%s\\enspace %s}}\\\\*' % (s, t))
    ref = '\\ref{%s}' % lab if lab else ''
    out.append('%s&%s&\\status{O}&%s\\\\' % (c[0], c[1], ref))
out += ['\\end{longtable}}', '\\end{landscape}', '']
open('sections/s24_open.tex', 'w').write('\n'.join(out))
print('results rows:', len(rows), ' open rows:', len(op))
