#!/usr/bin/env python3
"""Regenerate the catalogue tables from the repository.

    python3 catalogue/build_catalogue.py

Inputs (read only):
  papers/unified/results/*.tsv, papers/unified/ref/ev_results.tsv   results of the unified paper
  papers/unified/open/*.tsv                                          open problems of the unified paper
  papers/unified/main.aux                                            block numbers, pages, section titles
  git ls-files                                                       tracked folders and their reports
Outputs:
  catalogue/results.tsv, catalogue/open_problems.tsv, catalogue/folders.tsv
"""
import csv
import glob
import os
import re
import subprocess

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PAPER = os.path.join(ROOT, 'papers', 'unified')
OUT = os.path.join(ROOT, 'catalogue')

KIND = {'thm': 'Theorem', 'prop': 'Proposition', 'lem': 'Lemma', 'cor': 'Corollary', 'calc': 'Calculation',
        'def': 'Definition', 'ax': 'Axiom', 'sec': 'Section', 'eq': 'Equation', 'fig': 'Figure', 'tab': 'Table'}

PARTS = [(range(1, 4), 'A Framework'), (range(4, 12), 'B Methods'), (range(12, 19), 'C Theories by dimension'),
         (range(19, 23), 'D Holography, branes and line defects'), (range(23, 25), 'E Results and open problems')]

# section of the unified paper -> dimension column of the catalogue
SECTION_DIM = {12: '1d, 2d', 13: '3d', 14: '4d', 15: '5d', 16: '6d', 17: '8d, 9d, 10d', 18: '11d',
               19: '4d (holography)', 20: '4d (branes)', 21: '10d (bulk)', 22: '4d (line defects)'}

MACROS = {r'\Uhol': 'U_hol (Kirchhoff factor)', r'\Tzero': 'T^0_top (Pfaffian factor)',
          r'\Ttop': 'T^kappa_top (Pfaffian factor)', r'\Jl': 'J_lambda (current factor)',
          r'\Wm': 'W_m (word factor)', r'\fsl': r'\mathfrak{sl}', r'\fsu': r'\mathfrak{su}',
          r'\C': r'\mathbb C', r'\R': r'\mathbb R', r'\Q': r'\mathbb Q', r'\Z': r'\mathbb Z',
          r'\N': r'\mathbb N', r'\F': r'\mathbb F', r'\RP': r'\mathbb{RP}', r'\ii': 'i', r'\g': r'\mathfrak g',
          r'\fgl': r'\mathfrak{gl}', r'\fso': r'\mathfrak{so}', r'\fsp': r'\mathfrak{sp}', r'\Pf': r'\mathrm{Pf}',
          r'\tr': r'\mathrm{tr}', r'\Tr': r'\mathrm{Tr}', r'\ad': r'\mathrm{ad}', r'\Ber': r'\mathrm{Ber}',
          r'\sgn': r'\mathrm{sgn}', r'\Res': r'\mathrm{Res}', r'\Sym': r'\mathrm{Sym}', r'\rank': r'\mathrm{rank}',
          r'\Aut': r'\mathrm{Aut}', r'\dbar': r'\bar\partial', r'\dd': 'd'}

# folder prefix -> (collection, section of the unified paper); longest prefix wins
FOLDERS = [
    ('code', 'Evaluator engine', '10'),
    ('code/holography', 'Twisted holography', '19'),
    ('code/htk', 'Evaluator engine', '10'),
    ('code/tests', 'Evaluator engine', '10'),
    ('deepen', '5d Chern-Simons theory', '15'),
    ('deepen/lit', 'Literature', ''),
    ('deepen/moyal', '5d Chern-Simons theory', '15'),
    ('deepen/orientifold', '5d Chern-Simons theory', '15'),
    ('explore/anomaly-structure', 'Quantization and anomalies', '11'),
    ('explore/circuit-general', 'Sourced circuits', '7'),
    ('explore/circuit-general/atlas', 'Graph atlas', '3, 10'),
    ('explore/circuit-general/assembly', 'Evaluated kernels', '9'),
    ('explore/circuit-general/bulk-fourier', 'Vanishing and locality', '5'),
    ('explore/circuit-general/bulk-fourier-api', 'Evaluator engine', '10'),
    ('explore/circuit-general/bulk3-angular', 'Evaluated kernels', '9'),
    ('explore/circuit-general/bulk3-star', 'Evaluated kernels', '9'),
    ('explore/circuit-general/core-period-closure', 'Periods', '8'),
    ('explore/circuit-general/core-period-stabilization', 'Periods', '8'),
    ('explore/circuit-general/core-sector-reduction', 'Periods', '8'),
    ('explore/circuit-general/cores', 'Periods', '8'),
    ('explore/circuit-general/five-loop-completion', 'Evaluated kernels', '9'),
    ('explore/circuit-general/five-loop-forest-census', 'Evaluated kernels', '9'),
    ('explore/circuit-general/five-loop-prism-currents', 'Evaluated kernels', '9'),
    ('explore/circuit-general/five-loop-twistor-polynomial', 'Evaluated kernels', '9'),
    ('explore/circuit-general/five-loop-twistor-sp', 'Evaluated kernels', '9'),
    ('explore/circuit-general/fiveloop', 'Evaluated kernels', '9'),
    ('explore/circuit-general/graphical', 'Periods', '8'),
    ('explore/circuit-general/ht-d2', '3d theories', '13'),
    ('explore/circuit-general/half-integer-wheels', 'Periods', '8'),
    ('explore/circuit-general/holomorphic-cube-api', 'Evaluator engine', '10'),
    ('explore/circuit-general/integrated-topological-locality', 'Vanishing and locality', '5'),
    ('explore/circuit-general/k5', 'Periods', '8'),
    ('explore/circuit-general/k5-boundary', 'Periods', '8'),
    ('explore/circuit-general/k5-uniform', 'Periods', '8'),
    ('explore/circuit-general/locality', 'Vanishing and locality', '5'),
    ('explore/circuit-general/missing-core-scalar-20261209', 'Periods', '8'),
    ('explore/circuit-general/parallel-path-kernels', 'Periods', '8'),
    ('explore/circuit-general/period-dispatch', 'Periods', '8'),
    ('explore/circuit-general/period-theorem-audit', 'Periods', '8'),
    ('explore/circuit-general/period-tower', 'Periods', '8'),
    ('explore/circuit-general/rational-pole-closure', 'Periods', '8'),
    ('explore/circuit-general/six-loop-source-polynomials', 'Evaluated kernels', '9'),
    ('explore/circuit-general/six-loop-three-dimensions', 'Evaluated kernels', '9'),
    ('explore/circuit-general/sourced-locality', 'Vanishing and locality', '5'),
    ('explore/circuit-general/subdivided-bipartite', 'Evaluated kernels', '9'),
    ('explore/circuit-general/symmetry', 'Periods', '8'),
    ('explore/circuit-general/three-point-periods', 'Periods', '8'),
    ('explore/circuit-general/three-stars', 'Periods', '8'),
    ('explore/circuit-general/topological', 'Evaluated kernels', '9'),
    ('explore/circuit-general/topological-completion', 'Evaluated kernels', '9'),
    ('explore/circuit-general/twistor-completion', 'Evaluated kernels', '9'),
    ('explore/circuit-general/twistor-linear-height', 'Evaluated kernels', '9'),
    ('explore/circuit-general/twistor-wheel-periods', 'Periods', '8'),
    ('explore/circuit-general/wheel-sharp', 'Periods', '8'),
    ('explore/circuit-general/zigzag-angular', 'Evaluated kernels', '9'),
    ('explore/fans-ht', '3d theories', '13'),
    ('explore/five-d-cs-costello', '5d Chern-Simons theory', '15'),
    ('explore/five-d-cs-i4-check', '5d Chern-Simons theory', '15'),
    ('explore/ht-families', 'Periods', '8'),
    ('explore/iib-bcov', 'Bulk side and type IIB', '21'),
    ('explore/kodaira-spencer', '6d theories', '16'),
    ('explore/line-defects', 'Line defects', '22'),
    ('explore/msym-D8', '8d, 9d, 10d theories', '17'),
    ('explore/msym-odd', '8d, 9d, 10d theories', '17'),
    ('explore/nonSP', '4d theories', '14'),
    ('explore/physics', 'Quantization and anomalies', '11'),
    ('explore/physics/3d-induced-level', '3d theories', '13'),
    ('explore/physics/3dN2-supercharge', '3d theories', '13'),
    ('explore/physics/6d-nilpotency', '6d theories', '16'),
    ('explore/physics/anomalies', '6d theories', '16'),
    ('explore/physics/vogel-n4', '4d theories', '14'),
    ('explore/poisson-bf', '4d theories', '14'),
    ('explore/six-d-Q3', '6d theories', '16'),
    ('explore/sugra-11d-qme', '11d supergravity', '18'),
    ('explore/taxonomy', 'Twists of SYM (all dimensions)', '11-17'),
    ('explore/taxonomy/10d-order-four', '8d, 9d, 10d theories', '17'),
    ('explore/taxonomy/10d-order-three', '8d, 9d, 10d theories', '17'),
    ('explore/taxonomy/8d-order-four', '8d, 9d, 10d theories', '17'),
    ('explore/taxonomy/8d-order-three', '8d, 9d, 10d theories', '17'),
    ('explore/taxonomy/b3-round2', '3d theories', '13'),
    ('explore/taxonomy/b4-round2', '4d theories', '14'),
    ('explore/taxonomy/cs-class', '8d, 9d, 10d theories', '17'),
    ('explore/taxonomy/one-loop', 'Quantization and anomalies', '11'),
    ('explore/twisted-holography-N4', 'Twisted holography', '19'),
    ('explore/twisted-holography-N4/finiteN_k2', 'Brane complexes', '20'),
    ('explore/twistor-bulk', '4d theories', '14'),
    ('explore/twistor-type-i', '4d theories', '14'),
    ('explore/twoloop-universal', 'Quantization and anomalies', '11'),
    ('explore/type-i', '8d, 9d, 10d theories', '17'),
    ('notes', 'Manuscripts', ''),
    ('notes/3d-supercharge', '3d theories', '13'),
    ('notes/5d-cs-all-orders', '5d Chern-Simons theory', '15'),
    ('notes/5d-cs-lecture-monograph', '5d Chern-Simons theory', '15'),
    ('notes/flagship', '5d Chern-Simons theory', '15'),
    ('notes/interpretation', '5d Chern-Simons theory', '15'),
    ('notes/lecture-monograph', 'Manuscripts', ''),
    ('notes/methods-paper', 'Sourced circuits', '7'),
    ('notes/reviews', 'Verification', ''),
    ('notes/twisted-holography-paper', 'Twisted holography', '19'),
    ('notes/twisted-sugra-bulk-tests', 'Bulk side and type IIB', '21'),
    ('papers', 'Manuscripts', ''),
    ('papers/core', 'Manuscripts', ''),
    ('refs', 'Literature', ''),
    ('results', 'Graph atlas', '3'),
    ('sources', 'Literature', ''),
    ('subject', 'Foundations', '1-11'),
    ('subject/atlas', 'Graph atlas', '3, 10'),
    ('subject/evaluator', 'Evaluator engine', '10'),
    ('subject/fast', 'Evaluator engine', '10'),
    ('subject/foundations', 'Foundations', '1-11'),
    ('subject/foundations/anomaly2', 'Quantization and anomalies', '11'),
    ('subject/foundations/boundary', 'Schwinger representation', '4'),
    ('subject/foundations/bv', 'Quantization and anomalies', '11'),
    ('subject/foundations/dipole', 'Vanishing and locality', '5'),
    ('subject/foundations/unified', 'Schwinger representation', '4, 5'),
    ('subject/physics/boundary', 'Quantization and anomalies', '11'),
    ('subject/physics/boundary03', '3d theories', '13'),
    ('subject/physics/celestial', '6d theories', '16'),
    ('subject/physics/sign', 'Quantization and anomalies', '11'),
    ('subject/foundations/defects', 'Schwinger representation', '4'),
    ('subject/foundations/nonlaman', 'Schwinger representation', '4'),
    ('subject/foundations/periods', 'Periods', '8'),
    ('subject/foundations/reach', 'Reduction moves', '6'),
    ('subject/literature', 'Literature', ''),
    ('subject/physics', 'Physical benchmarks', '10'),
    ('subject/physics/bps', '4d theories', '14'),
    ('subject/physics/d8', '8d, 9d, 10d theories', '17'),
    ('subject/physics/ninedim', '8d, 9d, 10d theories', '17'),
    ('subject/verification', 'Verification', '10'),
    ('writing_score', 'Manuscripts', ''),
]
FOLDERS.sort(key=lambda r: -len(r[0]))

# curated titles where the folder's own report has no descriptive first line
TITLES = {
    'code': 'Kernel engine htk, solvers and tests',
    'code/htk': 'htk: exact kernel engine (graphs, reductions, periods, bulk evaluator)',
    'code/tests': 'Unit tests of htk',
    'code/holography': 'Census input and output for twisted holography',
    'deepen': '5d Chern-Simons theory on R x C^2: deformations, normalization, higher orders',
    'deepen/deform': 'Order-hbar deformations J_1 and the two-loop class [O_2], 5d Chern-Simons theory',
    'deepen/h1': 'Cochain model of local functionals (hypothesis H1), 5d Chern-Simons theory',
    'deepen/lit': 'Literature check for 5d Chern-Simons theory',
    'deepen/normalization': 'Normalization and Wick sign of the two-loop obstruction, 5d Chern-Simons theory',
    'deepen/o3': 'Order hbar^3 of the J_1-deformed 5d Chern-Simons theory',
    'deepen/simple-all': 'Two-loop obstruction for every simple Lie algebra (Vogel parameters), 5d Chern-Simons theory',
    'deepen/simple-g': 'Two-loop obstruction for simple Lie algebras, invariant spaces, 5d Chern-Simons theory',
    'explore': 'Research folders by topic',
    'explore/anomaly-structure': 'Structure of the two-loop obstruction: polynomiality, hCS on C^3, formal N',
    'explore/fans-ht': 'Fan graphs in holomorphic-topological theories: general kernels',
    'explore/msym-D8': 'Maximally supersymmetric Yang-Mills theory in 8d: holomorphic twist on C^4',
    'explore/msym-odd': 'Maximally supersymmetric Yang-Mills theory in odd dimensions: HT twists',
    'explore/physics': 'Physical calculations: 3d N=2, 6d nilpotency, hCS anomalies, Vogel detector',
    'explore/sugra-11d-qme': 'Twisted 11d supergravity: quantum master equation at two loops',
    'explore/sugra-11d-qme/cohomology': 'Exact cohomology of the strict 11d model',
    'explore/twoloop-universal': 'Universal two-loop theta kernels at T = 0, 1',
    'explore/twisted-holography-N4': 'Twisted holography of 4d N=4 super Yang-Mills theory',
    'explore/twisted-holography-N4/dictionary': 'Twisted-holography dictionary: bulk complex, source-operator pairing, index',
    'explore/twisted-holography-N4/finiteN': 'Finite-N test of the Budzik-Gaiotto giant-graviton conjecture',
    'explore/twisted-holography-N4/finiteN_k2': 'Budzik-Gaiotto meson complex at k = 2 for U(2); brane complexes',
    'explore/twisted-holography-N4/symmetry': 'Bulk symmetry algebra of twisted IIB on C^5 minus C^2 with flux',
    'explore/line-defects': 'Line defects: fixed defect vertices and Wilson lines',
    'notes': 'Manuscripts, monographs and dated reviews',
    'notes/flagship': '5d Chern-Simons manuscript and referee reports',
    'notes/flagship/referee': 'Referee report on the 5d Chern-Simons manuscript',
    'notes/reviews': 'Dated internal reviews of individual calculations',
    'notes/twisted-holography-paper': 'Twisted holography manuscript and certificate replays',
    'papers': 'Papers: the unified paper, Papers I-III, the evaluation paper',
    'papers/evaluation': 'Evaluation paper (merged into the unified paper)',
    'papers/reader_build': 'Converter from LaTeX to the narrated reader',
    'papers/core': 'Exact Feynman diagrams of twisted supersymmetric theories (core version, 102 pp)',
    'papers/unified': 'Exact Feynman diagrams of twisted supersymmetric theories (full version, 314 pp)',
    'refs': 'Reference list',
    'results': 'Graph counts',
    'sources': 'Source paper: Li-Liu-Chang, holomorphic Feynman diagrams in four dimensions',
    'subject': 'Foundations: problem list, score, foundations text, atlas, evaluator, benchmarks',
    'subject/foundations': 'Foundations text and its exact checks',
    'subject/fast': 'Fast exact routes for non-series-parallel graphs and their cost',
    'writing_score': 'Manuscript writing and scoring suite',
    'writing_score/references': 'References of the scoring suite',
}
SKIP = {'notes/_aux'}

DOC_ORDER = ['README.md', 'REPORT.md', 'RESULTS.md', 'VERIFY.md', 'REPORT.txt']


def read_aux():
    lab = {}
    path = os.path.join(PAPER, 'main.aux')
    for m in re.finditer(r'\\newlabel\{([^}]*)\}\{\{([^}]*)\}\{(\d+)\}\{((?:[^{}]|\{[^{}]*\})*)\}', open(path).read()):
        if m.group(1).endswith('@cref'):
            continue
        lab[m.group(1)] = (m.group(2), m.group(3), m.group(4))
    return lab


AUX = read_aux()


def blockname(label):
    if label not in AUX:
        return label
    kind = KIND.get(label.split(':')[0], '')
    return (kind + ' ' + AUX[label][0]).strip()


def clean(s):
    s = re.sub(r'\\eqref\{([^}]*)\}', lambda m: '(' + AUX.get(m.group(1), (m.group(1),))[0] + ')', s)
    s = re.sub(r'(Theorem|Proposition|Lemma|Corollary|Calculation|Definition|Axiom|Section|Table|Figure)~\\ref\{([^}]*)\}',
               lambda m: blockname(m.group(2)), s)
    s = re.sub(r'\\(?:ref|cref)\{([^}]*)\}', lambda m: blockname(m.group(1)), s)
    s = re.sub(r'\\cite\{([^}]*)\}', r'[\1]', s)
    for k in sorted(MACROS, key=len, reverse=True):
        s = re.sub(re.escape(k) + r'(?![A-Za-z])', lambda m, v=MACROS[k]: v, s)
    s = s.replace('~', ' ').replace('\t', ' ')
    return re.sub(r'\s+', ' ', s).strip()


def section_of(label):
    if label not in AUX:
        return 0
    head = AUX[label][0].split('.')[0]
    if head.isdigit():
        return int(head)
    # appendix blocks: map to the parent section through the appendix label sec:app-X -> sec:X
    for lab, (num, _, _) in AUX.items():
        if lab.startswith('sec:app-') and num == head:
            parent = 'sec:' + lab[len('sec:app-'):]
            if parent in AUX and AUX[parent][0].isdigit():
                return int(AUX[parent][0])
    return 0


SECTION_TITLE = {int(n): t.split('}')[0] for lab, (n, _, t) in AUX.items()
                 if lab.startswith('sec:') and n.isdigit()}
for lab, (n, _, t) in AUX.items():
    if lab.startswith('sec:') and n.isdigit():
        SECTION_TITLE.setdefault(int(n), t)


def part_of(sec):
    for rng, name in PARTS:
        if sec in rng:
            return name
    return ''


def rows(path, width):
    out = []
    for line in open(path):
        line = line.rstrip('\n')
        if not line.strip() or line.startswith('#'):
            continue
        c = line.split('\t')
        out.append((c + [''] * width)[:width])
    return out


def build_results():
    rec = {}
    for c in rows(os.path.join(PAPER, 'ref', 'ev_results.tsv'), 6):
        rec[c[0]] = c
    for f in sorted(glob.glob(os.path.join(PAPER, 'results', '*.tsv'))):
        for c in rows(f, 6):
            rec[c[0]] = c
    table = []
    for label, name, formula, scope, origin, status in rec.values():
        sec = section_of(label)
        num, page = (AUX[label][0], AUX[label][1]) if label in AUX else ('', '')
        f = formula.strip()
        if f and '$' not in f and not f.startswith('(') and '\\eqref' not in f:
            f = '$' + f + '$'
        table.append([label, blockname(label), clean(name), clean(f), clean(scope), clean(origin).replace('$', ''), status,
                      SECTION_DIM.get(sec, ''), str(sec) if sec else '', clean(SECTION_TITLE.get(sec, '')),
                      part_of(sec), page])
    def order(r):
        num = AUX.get(r[0], ('',))[0]
        return (int(r[8]) if r[8] else 99, 1 if num[:1].isalpha() else 0, num.split('.')[0],
                [int(x) if x.isdigit() else 0 for x in num.split('.')])
    table.sort(key=order)
    head = ['label', 'block', 'result', 'statement', 'scope', 'origin', 'status', 'dimension', 'section',
            'section title', 'part', 'page']
    write(os.path.join(OUT, 'results.tsv'), head, table)
    return table


def build_open():
    table = []
    for f in sorted(glob.glob(os.path.join(PAPER, 'open', '*.tsv'))):
        tag = os.path.basename(f)[:-4]
        sec = int(re.sub(r'\D', '', tag)) if re.sub(r'\D', '', tag) else 0
        for name, statement, source, pointer in rows(f, 4):
            ptr = ', '.join(blockname(p.strip()) for p in pointer.split(',') if p.strip())
            table.append([clean(name), clean(statement), str(sec), clean(SECTION_TITLE.get(sec, '')),
                          SECTION_DIM.get(sec, ''), ptr, source.strip()])
    table = [['OP-%03d' % (i + 1)] + r for i, r in enumerate(table)]
    head = ['id', 'problem', 'statement', 'section', 'section title', 'dimension', 'paper block', 'source']
    write(os.path.join(OUT, 'open_problems.tsv'), head, table)
    return table


def title_of(path):
    try:
        with open(path, errors='replace') as fh:
            for line in fh:
                s = line.strip()
                if not s or set(s) <= set('=-'):
                    continue
                s = s.lstrip('#').strip()
                return s[:160].replace('\t', ' ')
    except OSError:
        pass
    return ''


def collection_of(path):
    for prefix, coll, sec in FOLDERS:
        if path == prefix or path.startswith(prefix + '/'):
            return coll, sec
    return '', ''


def build_folders():
    files = subprocess.run(['git', 'ls-files'], cwd=ROOT, capture_output=True, text=True, check=True).stdout.split('\n')
    files = [f for f in files if f]
    count = {}
    docs = {}
    for f in files:
        parts = f.split('/')
        for k in range(1, min(len(parts), 4)):
            d = '/'.join(parts[:k])
            count[d] = count.get(d, 0) + 1
        d, base = '/'.join(parts[:-1]), parts[-1]
        if base in DOC_ORDER or (base.endswith('.md') and base.isupper() is False and base[:-3].isupper()):
            docs.setdefault(d, []).append(base)
    table = []
    for d in sorted(count):
        depth = d.count('/') + 1
        if depth > 3 or d.startswith('catalogue'):
            continue
        cands = docs.get(d, [])
        main = ''
        for name in DOC_ORDER:
            if name in cands:
                main = name
                break
        if not main and cands:
            main = sorted(cands)[0]
        if depth == 3 and not main:
            continue
        if d in SKIP:
            continue
        coll, sec = collection_of(d)
        title = TITLES.get(d) or (title_of(os.path.join(ROOT, d, main)) if main else '')
        table.append([d, title, (d + '/' + main) if main else '', str(count[d]), coll, sec])
    head = ['folder', 'title', 'main document', 'files', 'collection', 'paper section']
    write(os.path.join(OUT, 'folders.tsv'), head, table)
    return table


# browse pages: section -> (heading, (H,T) and theories)
DIM_PAGES = [
    (12, '1d and 2d', r'$(H,T)=(0,1)$ topological quantum mechanics and the Moyal product; $(1,0)$ holomorphic BF, $\beta\gamma$ and $bc$ systems; $(0,2)$ Poisson sigma model'),
    (13, '3d', r'$(0,3)$ Chern-Simons and Rozansky-Witten theories and their boundaries; $(1,1)$ 3d $\mathcal N=2$ gauge theories'),
    (14, '4d', r'$(2,0)$ holomorphic twists of 4d $\mathcal N=1,2,4$ and the $\mathcal N=4$ $\mathrm{SU}(2)$ threshold class; $(1,2)$ 4d Chern-Simons theory'),
    (15, '5d', r'$(2,1)$ Chern-Simons theory on $\mathbb R\times\mathbb C^2$: two-loop anomaly, counterterms, all-order quantization'),
    (16, '6d', r'$(3,0)$ cubic theory on $\mathbb C^{3\vert 2}$, holomorphic Chern-Simons theory on $\mathbb C^3$, 6d $(1,0)$; twistor space, celestial chiral algebra'),
    (17, '8d, 9d, 10d', r'$(4,0)$ odd cotangent theory on $\mathbb C^{4\vert 1}$; $(4,1)$ 9d super Yang-Mills and D8-branes; $(5,0)$ holomorphic Chern-Simons theory on $\mathbb C^5$'),
    (18, '11d', r'$(5,1)$ twisted eleven-dimensional supergravity'),
    (19, 'Twisted holography: boundary side', r'$(2,0)$ 4d $\mathcal N=4$ super Yang-Mills: fan supercharges, determinant sources, giant gravitons'),
    (20, 'Brane complexes', r'relative giant-graviton complex at every rank $N$ and flavour number $k$; quantum brane map'),
    (21, 'Bulk side and type IIB', 'flux brackets of the D3 background, type IIB scalar response, Ward identities, compact routing'),
    (22, 'Line defects', r'$(1,2)$ Wilson lines in 4d Chern-Simons theory: crossing, quantum line, three lines'),
]
METHOD_PAGES = [
    (1, 'Axioms and conventions', 'data of a holomorphic-topological diagram'),
    (2, 'Kernel, BV data and theories', 'the graph integral and its four factors'),
    (3, 'Admissible graphs', 'degree counting, scaling, admissibility'),
    (4, 'Schwinger representation', 'bulk, fixed and boundary vertices; loop currents; non-Laman graphs'),
    (5, 'Vanishing and locality', 'kernels that vanish identically; elimination of a subnetwork'),
    (6, 'Reduction moves and reach', 'series, parallel and star-triangle moves; reach at a source set'),
    (7, 'Sourced circuits and rational series', 'product forests, current moments, cube atlas, certificates'),
    (8, 'Periods and the period ring', 'Hepp sectors, convergence, finite span, wheels, three-constant cores'),
    (9, 'Evaluated kernels', 'closed forms, first zeta values, complete families'),
    (10, 'Evaluator, atlas and benchmarks', 'one entry point, graph atlas, fast routes, independent checks'),
    (11, 'Quantization', 'quantum supercharge, one-loop and two-loop anomalies, boundaries'),
]


def section_pages():
    starts = sorted((int(n), int(pg)) for lab, (n, pg, _) in AUX.items() if lab.startswith('sec:') and n.isdigit())
    starts = sorted(set(starts))
    rng = {}
    for i, (n, pg) in enumerate(starts):
        end = starts[i + 1][1] - 1 if i + 1 < len(starts) else pg
        rng[n] = (pg, max(pg, end))
    return rng


def md_cell(s):
    s = s.replace('|', r'\vert ')
    return s


def page_md(title, intro, entries, results, opens, folders, fname):
    rng = section_pages()
    out = ['# ' + title, '', intro, '']
    out += ['| section | pages | subject | results | open problems | folders |', '|---|---|---|---|---|---|']
    for sec, head, desc in entries:
        nres = sum(1 for r in results if r[8] == str(sec))
        nop = sum(1 for r in opens if r[3] == str(sec))
        nf = sum(1 for f in folders if str(sec) in re.split(r'[ ,]+', f[5]))
        a, b = rng.get(sec, ('', ''))
        anchor = re.sub(r'[^a-z0-9 -]', '', ('%d %s' % (sec, head)).lower()).replace(' ', '-')
        out.append('| %d | %s-%s | [%s](#%s): %s | %d | %d | %d |' % (sec, a, b, head, anchor, md_cell(desc), nres, nop, nf))
    out.append('')
    for sec, head, desc in entries:
        a, b = rng.get(sec, ('', ''))
        out += ['## %d %s' % (sec, head), '', '%s. Unified paper, Section %d, pages %s-%s.' % (desc, sec, a, b), '']
        rs = [r for r in results if r[8] == str(sec)]
        if rs:
            out += ['| block | result | scope | status | page |', '|---|---|---|---|---|']
            for r in rs:
                out.append('| %s | %s | %s | %s | %s |' % (r[1], md_cell(r[2]), md_cell(r[4]), r[6], r[11]))
            out.append('')
        os_ = [o for o in opens if o[3] == str(sec)]
        if os_:
            out += ['Open problems:', '']
            for o in os_:
                out.append('- %s %s (%s)' % (o[0], o[1], o[6] or 'Section %d' % sec))
            out.append('')
        fs = [f for f in folders if str(sec) in re.split(r'[ ,]+', f[5])]
        if fs:
            out += ['Folders:', '']
            for f in fs:
                link = f[2] if f[2] else f[0]
                out.append('- [`%s`](../%s) %s' % (f[0], link, f[1]))
            out.append('')
    with open(os.path.join(OUT, fname), 'w') as fh:
        fh.write('\n'.join(out))


CARD_TOPS = {
    'code': 'Kernel engine htk, solvers and tests',
    'deepen': '5d Chern-Simons computations',
    'explore': 'Research folders by topic',
    'notes': 'Monographs, earlier manuscripts and dated reviews',
    'subject': 'Foundations: text, atlas, evaluator, benchmarks, verification, literature',
}
CARD_MARK = '<!-- generated by catalogue/build_catalogue.py -->'


def build_cards(folders):
    for top, title in CARD_TOPS.items():
        path = os.path.join(ROOT, top, 'README.md')
        if os.path.exists(path) and CARD_MARK not in open(path).read():
            continue
        rows = [f for f in folders if f[0].startswith(top + '/')]
        out = [CARD_MARK, '# ' + title, '',
               'Folders of `%s/`; full index with file counts: [`catalogue/folders.tsv`](../catalogue/folders.tsv). '
               'Section numbers refer to the [unified paper](../papers/unified/main.pdf).' % top, '',
               '| folder | title | collection | paper section |', '|---|---|---|---|']
        for f in rows:
            rel = f[0][len(top) + 1:]
            link = (f[2][len(top) + 1:]) if f[2] else rel + '/'
            depth = rel.count('/')
            name = ('&nbsp;&nbsp;&nbsp;&nbsp;' * depth) + '[`%s`](%s)' % (rel.split('/')[-1] if depth else rel, link)
            out.append('| %s | %s | %s | %s |' % (name, md_cell(f[1]), f[4], f[5]))
        with open(path, 'w') as fh:
            fh.write('\n'.join(out) + '\n')


def write(path, head, table):
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', quoting=csv.QUOTE_MINIMAL, lineterminator='\n')
        w.writerow(head)
        for r in table:
            w.writerow([x.replace('\t', ' ').replace('\n', ' ') for x in r])


if __name__ == '__main__':
    r = build_results()
    o = build_open()
    f = build_folders()
    build_cards(f)
    page_md('Browse by dimension', r'Theories ordered by spacetime dimension; $(H,T)$ means spacetime $\mathbb C^H\times\mathbb R^T$. Status codes: [README](README.md#status-codes).',
            DIM_PAGES, r, o, f, 'by-dimension.md')
    page_md('Browse by method', 'Framework and methods, in the order of the unified paper. Status codes: [README](README.md#status-codes).',
            METHOD_PAGES, r, o, f, 'by-method.md')
    print('results.tsv: %d rows; open_problems.tsv: %d rows; folders.tsv: %d rows' % (len(r), len(o), len(f)))
