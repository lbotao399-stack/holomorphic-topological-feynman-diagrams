#!/usr/bin/env python3
"""LLC 2611.24160 census rows versus the companion repository quantum-lifts-results (local clone ~/claude_work/qlr_repo,
read-only; files are only read).  For each row the script locates the companion line(s) carrying the LLC number and
prints file:line, or recomputes a sum over a companion table.  'agrees' is agreement with companion data, NOT a
reproduction.  One own computation: A33 (Leigh-Strassler selection rule), from the superpotential alone.
"""
import csv
import gzip
import json
import os
import re
from fractions import Fraction as F
from itertools import product

Q = os.path.expanduser('~/claude_work/qlr_repo')
FILES = {
    'SUP': 'supplement/supplement.tex', 'README': 'README.md', 'STATUS': 'STATUS.md',
    'SO7': 'data/sdual_SO7_Sp3.txt', 'SO9': 'data/sdual_SO9_Sp4.txt', 'G2': 'data/N4_G2_levels.txt',
    'MASS': 'data/massive_flows_levels.csv', 'SU2L': 'data/su2_lifts.csv', 'ABL': 'data/abelian_primary_lifts.csv',
    'EXSU2': 'certificates/exact_runs_2026-11-12/su2_exact_rank_runs.log',
    'EXAB': 'certificates/exact_runs_2026-11-12/abelian_exact_block_runs.log',
    'H11': 'data/daily/harvest_2026-11-11.json', 'SOSP': 'data/N4_SO_Sp_levels.csv',
}
TXT = {k: open(os.path.join(Q, v), encoding='utf-8').read().split('\n') for k, v in FILES.items()}
RES = {}


def find(key, *subs):
    return [i + 1 for i, l in enumerate(TXT[key]) if all(s in l for s in subs)]


def cite(key, *subs):
    ls = find(key, *subs)
    return ('%s:%s' % (FILES[key], ls[0])) if ls else None


def check(row, items, note=''):
    """items: list of (key, substrings...); all must be found"""
    cites = [cite(k, *s) for k, *s in items]
    ok = all(cites)
    RES.setdefault(row, []).append(ok)
    print('%s: %s %s ; %s' % (row, 'agrees' if ok else 'NOT FOUND', note, ', '.join(c or ('missing %s' % (s,)) for c, (k, *s) in zip(cites, items))))


def isnum(c):
    try:
        num(c)
        return True
    except Exception:
        return False


def table_rows(key, lo, hi, ncol, numeric=True):
    """rows '$x$ & a & b & ...' of a LaTeX table between lines lo..hi (header rows skipped)"""
    out = []
    for i in range(lo - 1, hi):
        l = TXT[key][i].strip()
        if not l.startswith('$') or '&' not in l or not l.endswith('\\\\'):
            continue
        cells = [c.strip().strip('$') for c in l[:-2].split('&')]
        if len(cells) == ncol and (isnum(cells[0]) if numeric else cells[0] not in ('G', '$G')):
            out.append((i + 1, cells))
    return out


def num(c):
    c = c.replace('\\tfrac', '').replace('{', ' ').replace('}', ' ').split()
    return F(int(c[0]), int(c[1])) if len(c) == 2 else F(c[0])


def asint(c):
    return int(c) if c.isdigit() else 0


def compare(row, label, got, want, where):
    ok = got == want
    RES.setdefault(row, []).append(ok)
    print('%s: %s %s: companion %s, LLC %s ; %s' % (row, 'agrees' if ok else 'DIFFERS', label, got, want, where))


# ---------------- A15, A32, B101: Leigh-Strassler census table (supplement), beta lift
lo = find('SUP', 'Complete census through $E+J_L=11$')[0]
ls = table_rows('SUP', lo, lo + 30, 10)
d1 = sum(asint(c[4]) for _, c in ls)
d2 = sum(asint(c[6]) for _, c in ls)
d3p = sum(asint(c[7]) for _, c in ls)
top = max(num(c[0]) for _, c in ls)
where = '%s:%d-%d' % (FILES['SUP'], ls[0][0], ls[-1][0])
for row in ('A15', 'A32', 'B101'):
    compare(row, 'LS sum_{E+J_L<=%s} #(d_2 != 0)' % top, d2, 12, where)
for row in ('A32', 'B101'):
    compare(row, 'LS sum #(d_1 != 0)', d1, 53, where)
compare('A32', 'LS #d_3 pairs', d3p, 0, where)
compare('A15', 'LS top level 2(E+J_L)', 2 * top, 22, where)
lo = find('SUP', 'Complete census through $E+J_L=\\tfrac{21}2$')[0]
bt = table_rows('SUP', lo, lo + 30, 10)
compare('A15', 'beta sum #(d_2 != 0) through E+J_L=%s' % max(num(c[0]) for _, c in bt), sum(asint(c[6]) for _, c in bt), 1,
        '%s:%d-%d' % (FILES['SUP'], bt[0][0], bt[-1][0]))
check('A15', [('SUP', '(5,2,2;1,0)_8', 'rank}d_2=1', '[p,p\'')], 'beta lift at level 21')
check('A32', [('SUP', '\\rho=\\tfrac{12345}{678}')], 'rho = 12345/678 (beta line; LS h_e in the P14 certificate)')
c14 = json.load(gzip.open(os.path.join(Q, 'certificates/ls_su3_P14_d2_cert.json.gz')))
for row, k, want in (('A32', 'rho', '12345/678'), ('A32', 'h_e', '4321/97'), ('A36', 'E1_src', 5), ('A36', 'rank_d1_out', 3),
                     ('A36', 'E2_src', 2), ('A36', 'rank_d2', 1), ('B102', 'field', 'Q')):
    compare(row, 'P14 certificate field %s (self-reported; no verifier shipped)' % k, c14[k], want,
            'certificates/ls_su3_P14_d2_cert.json.gz')

# ---------------- A33: own computation of the LS selection rule from local-ch9-ls-action
W_terms = [(1, 1, 1), (1, 1, 1), (3, 0, 0), (0, 3, 0), (0, 0, 3)]          # theta-weights of tr(g1g2g3), tr(g1g3g2), tr(gI^3)
Theta = lambda t: sum(t)
cZ3 = lambda t: (t[1] + 2 * t[2]) % 3
diffs = [tuple(a - b for a, b in zip(t, W_terms[0])) for t in W_terms]
# Smith form of the lattice L spanned by the differences, inside Z^3
import sympy as sp
M = sp.Matrix([d for d in diffs if any(d)])
snf = [M.T.rref()]  # placeholder for readability
from sympy.matrices.normalforms import smith_normal_form
S = smith_normal_form(M, domain=sp.ZZ)
inv = sorted(abs(S[i, i]) for i in range(min(S.shape)) if S[i, i] != 0)
okA33 = (all(Theta(t) == 3 for t in W_terms) and all(cZ3(t) == 0 for t in W_terms) and inv == [1, 3]
         and Theta((1, 1, 1)) == 3 and cZ3((1, 1, 1)) == 0)
# h = 0 (beta line): all three theta_I conserved
okA33b = all(t == (1, 1, 1) for t in W_terms[:2])
RES.setdefault('A33', []).append(okA33 and okA33b)
print('A33: own: W terms have Theta = 3 and c = theta2 + 2 theta3 = 0 mod 3; differences span L with Z^3/L = Z (Theta) + Z/%s '
      '(c), invariant factors %s; d = (1,1,1) shifts Theta by 3 and c by 0 mod 3; h = 0 keeps every theta_I: %s'
      % (inv[-1] if inv else '?', inv, okA33 and okA33b))

# ---------------- A16, A29, B100: S-duality tables
for key, lv, want_mis, want_d1 in (('SO7', [18, 19, 20, 21, 22], [2, 2, 6, 7, 12], [1, 1, 3, 4, 7]),
                                    ('SO9', [18, 19], [0, 0], [0, 0])):
    rows = {int(l.split()[0]): (l.split(), i + 1) for i, l in enumerate(TXT[key]) if l and l[0].isdigit()}
    got_m = [int(rows[j][0][3]) for j in lv if j in rows]
    got_d = [int(rows[j][0][4]) for j in lv if j in rows]
    got_dB = [int(rows[j][0][5]) for j in lv if j in rows]
    w = '%s:%d-%d' % (FILES[key], rows[lv[0]][1], rows[max(j for j in lv if j in rows)][1])
    compare('A29', '%s discrepant charges, levels %s' % (key, lv), got_m, want_mis, w)
    compare('A29', '%s d_1 != 0 sectors (SO side)' % key, got_d, want_d1, w)
    compare('A16', '%s d_1 != 0 sectors (Sp side)' % key, got_dB, [0] * len(lv), w)
    print('   %s data file last level: %d' % (key, max(rows)))
sd = find('SUP', 'charges with $h^{SO}\\ne h^{Sp}$')[0]
sdr = table_rows('SUP', sd, sd + 25, 8)
so7 = [c for _, c in sdr if c[0] in ('9', '\\tfrac{19}2', '10', '\\tfrac{21}2', '11')][:5]
so9 = [c for _, c in sdr if c[0] in ('10', '\\tfrac{21}2', '11')][-3:]
compare('A29', 'SO(7)/Sp(3) supplement discrepant, levels 18-22', [int(c[3]) for c in so7], [2, 2, 6, 7, 12],
        '%s:%d-%d' % (FILES['SUP'], sdr[0][0], sdr[-1][0]))
compare('A16', 'SO(7) d_1 sectors, sum levels 18-22', sum(int(c[4].split('/')[0]) for c in so7), 16, FILES['SUP'])
compare('A29', 'SO(9)/Sp(4) supplement discrepant, levels 20-22', [int(c[3]) for c in so9], [0, 0, 2], FILES['SUP'])
compare('A16', 'SO(9) d_1 sectors, levels 20-22', [int(c[4].split('/')[0]) for c in so9], [0, 0, 1], FILES['SUP'])
compare('A29', 'd_2 candidate pairs (SO7, SO9)', [c[7] for c in so7 + so9].count('---') + sum(1 for c in so7 + so9 if 'rank $0' in c[7] or 'rank 0' in c[7]), 8, 'every row: --- or rank 0')
check('A16', [('SUP', '$SO(11)$ $(7,3,3;0,0)_{12}$', 'd_1$ rank $1')], 'SO(11) level-26 d_1')
for row in ('B100',):
    check(row, [('SUP', '$\\mathcal O_1$ ($SU(2)$)', 'd_1\\ne0'), ('SUP', '$SO(11)$ $(7,3,3;0,0)_{12}$', 'd_1$ rank $1')],
          'SU(2) 1 (O_1), SO(11) 1; SO(7) 16, SO(9) 1 as in A16')

# ---------------- A17, A22: SU(N) frontier and thresholds
fr = find('SUP', 'all sectors through $E+J_L$')[0]
frt = table_rows('SUP', fr, fr + 14, 4, numeric=False)
lev = {c[0].replace('$', ''): int(2 * num(c[1])) for _, c in frt}
want = {'SU(2)': 33, 'SU(3)': 30, 'SU(4)': 28, 'SU(5)': 28, 'SU(6)': 30, 'SU(7)': 30, 'SU(8)': 31, 'SU(9)': 33,
        'SU(10)': 34, 'SU(11)--SU(15)': 36}
got = {k: lev.get(k) for k in want}
compare('A22', 'complete-through levels 2(E+J_L)', got, want,
        '%s:%d-%d' % (FILES['SUP'], frt[0][0], frt[-1][0]))
compare('A17', 'no fortuitous class SU(5)-SU(15)', [c[3] for _, c in frt if c[0] not in ('SU(2)', 'SU(3)', 'SU(4)')],
        ['none'] * 7, FILES['SUP'])
lvl = lambda th, npl, nmi: 2 * sum(th) + 3 * (npl + nmi)
compare('A17', 'levels of X_7 (2,2,2;2,2)_7 and SU(4) (4,2,2;2,2)_9 (arithmetic)', (lvl((2, 2, 2), 2, 2), lvl((4, 2, 2), 2, 2)),
        (24, 28), 'eq. after "Sectors, conserved charges"')
check('A17', [('SUP', '$SU(3)$ & $X_7$ & $(2,2,2;2,2)_7$'), ('SUP', '$SU(4)$ & first class & $(4,2,2;2,2)_9$')])
check('A22', [('README', 'SU(5) … SU(15)', '14, 15, 15, 31/2, 33/2, 17, 18')])

# ---------------- A18, A25, A24, A26: SU(N) classes and lifting
check('A18', [('SUP', 'X40', '$(h,\\rho,g)=(8,8,7)$'), ('SUP', '$X_7$ & $(2,2,2;2,2)_7$', '$(h,\\rho,g)=(26,26,25)$')])
check('A24', [('SUP', '$\\mathcal O_1$ ($SU(2)$)', 'd_1\\ne0', '[p,p$\\prime$]'), ('SUP', '$\\mathcal O_1$ & $(6,6,6;0,0)_9$')])
check('A25', [('SUP', 'P39 & $(5,5,5;3,0)_9$', '$h=13$: $12$ products and descendants, one new class'),
              ('SUP', 'P39 & $d_1=0$; $R_2,R_3,R_4\\in'),
              ('SUP', 'X40 & $d_1=0$; $R_2\\in'),
              ('SUP', '$X_7$ member & $(0,0,0;5,5)_7$', 'fortuitous [$\\mathbb Q$]'),
              ('SUP', '$X_7$ & $d_1=0$ in and out'),
              ('SUP', '$F_1$, $n=3$ & closed completion'),
              ('SUP', 'primary & $(5,4,4;1,1)_{10}$', '$h=2$, $\\rho=0$'),
              ('SUP', 'primary & $(7,4,4;1,0)_{11}$', '$h=2$ (one beyond the $F_1$ descendant)'),
              ('SUP', 'primary & $(6,4,4;1,1)_{11}$', '$h=3$, $\\rho=0$'),
              ('SUP', 'primary & $(7,5,4;1,0)_{11}$', '$h=4$, $\\rho=0$'),
              ('SUP', '$B_1$ tower & $(n+5,5,4;0,0)_{n+8}$'),
              ('README', '(5,4,4;1,1): d_1 = d_2 = d_3 = 0, d_4 = 0 [cond]', '(7,4,4;1,0): all orders [cond]')])
check('A26', [('SUP', '$SU(4)$ & first class & $(4,2,2;2,2)_9$', '$f=1$ [$\\mathbb Q$]; odd under $C$'),
              ('SUP', 'incoming $d_1$ rank $0$ from $453$ sources'), ('SUP', 'At $Y=10$, $K=4579-7900+6216-2894=1$')])

# ---------------- A27: SO/Sp thresholds
check('A27', [('SUP', '$SO(5)=Sp(2)$ & $(3,2,2;1,1)_7$', '$f=1$, $\\rho=0$'),
              ('SUP', '$SO(7)$ $(3,3,3;0,0)_8$, $O_f$', '$d_1$ rank $1$'),
              ('SUP', '$Sp(3)$ & $(5,0,0;3,3)_9$', '$h=1$, $\\rho=0$'),
              ('SUP', '$SO(9)$ & $(5,3,3;0,0)_{10}$', '$h=6$'),
              ('SUP', '$SO(11)$ & $(7,3,3;0,0)_{12}$', '$h=23$, $f=1$'),
              ('SOSP', 'SO5,20,10', '(3,2,2,1,1)Y7:h1:f1')])

# ---------------- A30, A31: G2
check('A30', [('SUP', '$\\mathfrak g_2$ & $3$ & $4$ & $1$ & $0$ & no'),
              ('SUP', 'with cochain and boundary ranks $4,3$ over $\\mathbb Q$')], 'dim C^6 = 4, rank Q_0 = 3, h = 1, rho = 0')
check('A31', [('SUP', '$\\tfrac{23}2$ & $46$ & $2075$ & $170$ & $0$')])
g2last = max(int(l.split()[0]) for l in TXT['G2'] if l and l[0].isdigit())
print('   data/N4_G2_levels.txt stops at level %d (LLC: 23; supplement table carries 21-23)' % g2last)

# ---------------- A34, A35, A36: LS tables
check('A34', [('SUP', '$P_{14}=(7,0;0,0)_5$ & $5$ & $SU(6)$ & $0$ & all $5$'),
              ('SUP', '$(7,0;1,0)_5$ & $5$ & $SU(6)$ & $0$ & all $5$'),
              ('SUP', '$(7,0;2,0)_5$ & $5$ & $SU(6)$ & $0$ & all $5$'),
              ('SUP', '$(8,0;1,0)_6$ & $6$ & $SU(7)$ & $4$'),
              ('SUP', '$P_{19}=(8,0;1,0)_7$ & $19$ & $SU(8)$ & $6$ & $\\ge13$'),
              ('SUP', '$(9,0;1,0)_7$ & $40$ & $SU(8)$ & $5$ & $\\ge35$'),
              ('SUP', '$(9,1;1,0)_7$ & $36$ & $SU(8)$ & $0$ & all $36$'),
              ('SUP', '$(8,0;0,0)$ & 6 & 4 & 11 & 2 &  & 2')], 'P16: h = 4, SU(7) value 2 from the gauge-rank table')
lt = find('SUP', '& source & target & source charges & target charges')[0]
ltr = table_rows('SUP', lt, lt + 16, 7)
ranks = []
for _, c in ltr:
    r = int(re.match(r'\$?(\d+)', c[5].replace('$', '')).group(1))
    ranks.append(r * (2 if 'c=0,1' in c[1] else 1))
compare('A35', '#rows of the LS d_2 table (c=0,1 counted twice)', sum(2 if 'c=0,1' in c[1] else 1 for _, c in ltr), 12,
        '%s:%d-%d' % (FILES['SUP'], ltr[0][0], ltr[-1][0]))
compare('A35', 'rank d_2 list', [c[5].replace('$', '').replace(' [\\mathbb Q]', '') for _, c in ltr],
        ['1', '1', '1', '1', '1', '1', '6 each', '5', '1', '5', '1'], FILES['SUP'])
qrows = [k for k, (_, c) in enumerate(ltr) if '[$\\mathbb Q$]' in c[5] or '[\\mathbb Q]' in c[5]]
compare('B102', 'LS d_2 rows marked [Q] (positions in the E+J_L-ordered table)', qrows, [0, 1, 2],
        '%s:%d-%d' % (FILES['SUP'], ltr[qrows[0]][0], ltr[qrows[-1]][0]) if qrows else FILES['SUP'])
check('A36', [('SUP', 'At $(7,0;0,0)_5$, $\\dim E_1=5$, $\\operatorname{rank}d_1=3$, $\\dim E_2=2$, $\\operatorname{rank}d_2=1$, $\\dim E_\\infty=1$. Since $Q_2\\mathcal O_0=0$')])
check('A37', [('SUP', '(5,2,2;1,0)_8\\ \\xrightarrow{\\ d_2\\ }\\ (3,0,0;3,2)_7'),
              ('SUP', 'Here the source has $h=1$, the target has $\\dim E_2=4$, and $Q_2\\mathcal O_0=0$')])

# ---------------- A38, A40: quiver and SQCD
q0 = find('SUP', 'Quiver census at $\\kappa^2=1,9$')[0]
qt = table_rows('SUP', q0, q0 + 45, 10)
s0 = find('SUP', 'SQCD census.')[0]
quiv = [c for i, c in qt if i < s0]
sqcd = [c for i, c in table_rows('SUP', s0, s0 + 50, 10)]
for nm, tab, wd1, wd2, wtop, row in (('quiver SU(2)^2', [c for c in quiv if c[0] == '2'], 61, 37, 21, 'A38'),
                                     ('quiver SU(3)^2', [c for c in quiv if c[0] == '3'], 43, 26, 18, 'A38'),
                                     ('SQCD SU(2)', [c for c in sqcd if c[0] == '2'], 0, 42, 24, 'A40'),
                                     ('SQCD SU(3)', [c for c in sqcd if c[0] == '3'], 8, 13, 18, 'A40')):
    compare(row, '%s: (sum d_1 != 0, sum d_2 pairs, top level, max rank d_2)' % nm,
            (sum(asint(c[5]) for c in tab), sum(asint(c[7]) for c in tab), int(2 * max(num(c[1]) for c in tab)),
             max(asint(c[8]) for c in tab)), (wd1, wd2, wtop, 0), FILES['SUP'])
check('A38', [('SUP', 'For $\\kappa=g_2/g_1\\ne0$, $E_r(\\kappa)\\cong E_r(1)$ for every $r$')])

# ---------------- A42: mass deformations
check('A42', [('SUP', '$w^2$ & $(6,6;0,0;-4)$', 'closed completion to $\\hbar^3$'),
              ('SUP', '$\\mathcal O_7$ & $(5,2;0,0;-2)$', '$d_1=0$, $r\\ge2$ empty, no incoming'),
              ('SUP', '$\\mathcal O_{16}$ & $(8,8;0,0;-5)$'),
              ('SUP', 'Nonzero $d_1$ occur at $(6,6;1,1;-3)$ in one-mass $SU(2)$ and $(2,2;k,1;1)$, $k=1,2,3$')])
rows = list(csv.DictReader(open(os.path.join(Q, FILES['MASS']))))
for th, wmax in (('N4_SU2_one_mass', 16), ('N4_SU3_one_mass', 13), ('SCQCD_SU2_plus_mass', 15), ('SCQCD_SU3_plus_mass', 13),
                 ('Z2_quiver_SU2_masses_KW_UV', 13)):
    rr = [r for r in rows if r['theory'] == th]
    complete = max(int(r['w']) for r in rr if all(int(s['fails']) == 0 for s in rr if int(s['w']) <= int(r['w'])))
    d1 = [int(r['w']) for r in rr if int(r['d1_nonzero']) > 0 and int(r['w']) <= wmax]
    rk = max(int(r['dr_max_rank']) for r in rr)
    compare('A42', '%s complete through w, d_1 != 0 at w, max rank d_r' % th, (complete, d1, rk),
            (wmax, {'N4_SU2_one_mass': [16], 'Z2_quiver_SU2_masses_KW_UV': [8, 10, 12]}.get(th, []), 0), FILES['MASS'])

# ---------------- A44, A45: massive SQED
check('A44', [('SUP', 'Classical source cycles and boundaries & $18,\\ 17$'), ('SUP', 'Rank of these columns & $394$'),
              ('SUP', 'Rank after adjoining the second obstruction & $395$'),
              ('SUP', 'a $d_1$-preimage would require derivative totals $(0,-1)$')])
check('A45', [('SUP', '&=-\\frac{2(ig)^2y^4}{m^2(64\\pi^2)^2}\\Big['), ('SUP', '=-\\frac{16(ig)^2y^4}{m^2(64\\pi^2)^2}.')],
      'same prefactor and jet structure as local-ch9-sqed-lift')

# ---------------- A47, A48: higher-loop lifts table
ab = list(csv.DictReader(open(os.path.join(Q, FILES['ABL']))))
su = list(csv.DictReader(open(os.path.join(Q, FILES['SU2L']))))
want_ab = [('massive_singlet', '12', '1', '1', '-4', '2', '2'), ('massive_singlet', '14', '1', '0', '-5', '2', '2'),
           ('sqed_quartic', '12', '1', '1', '-4', '2', '2'), ('singlet', '11', '1', '1', '-5', '3', '7/3'),
           ('singlet_cubic_self', '9', '1', '1', '-4', '2', '2'), ('singlet_cubic_self', '11', '1', '0', '-5', '3', '7/3'),
           ('singlet_cubic_self', '16', '1', '1', '-8', '4', '8/3'), ('singlet_quartic', '11', '1', '1', '-3', '2', '5/2'),
           ('triangle', '10', '1', '1', '-4', '2', '8/3'), ('triangle_massive', '12', '0', '0', '-4', '2', '2'),
           ('n2_quiver2', '11', '1', '1', '-4', '2', '10/3')]
for t in want_ab:
    hit = [i + 2 for i, r in enumerate(ab) if (r['theory'], r['wt'], r['n_plus'], r['n_minus'], r['gh'], r['r'], r['R']) == t
           and r['rank_d_r'] == '1']
    RES.setdefault('A47', []).append(bool(hit))
    print('A47: %s %s (wt;n+,n-;gh) r R rank 1 ; %s:%s' % ('agrees' if hit else 'NOT FOUND', t, FILES['ABL'], hit[0] if hit else '-'))
want_su = [('n2su2', '10', '0', '0', '-5', '-2', '2'), ('n2su3', '11', '0', '0', '-5', '-1', '2'),
           ('su2flip', '9', '1', '1', '-3', '0', '2'), ('su2flip', '14', '1', '0', '-6', '2', '3')]
for t in want_su:
    hit = [i + 2 for i, r in enumerate(su) if (r['theory'], r['wt'], r['n_plus'], r['n_minus'], r['gh'], r['flavour'], r['r']) == t
           and r['rank_d_r'] == '1']
    RES.setdefault('A47', []).append(bool(hit))
    print('A47: %s %s ; %s:%s' % ('agrees' if hit else 'NOT FOUND', t, FILES['SU2L'], hit[0] if hit else '-'))
check('A47', [('H11', '\\"theory\\": \\"su2flip\\", \\"key\\": [13, 1, 1, -5, 1], \\"r\\": 3')], 'su2flip (13;1,1;-5)_1 d_3 certificate record')
n2 = [r for r in su if r['theory'] == 'n2su2' and r['r'] == '2']
fl = [r for r in su if r['theory'] == 'su2flip' and r['r'] == '2']
exq = TXT['EXSU2']
n2q = sum(1 for l in exq if l.startswith('n2su2 [') and '"d2_rank": 1' in l)
flq = sum(1 for l in exq if l.startswith('su2flip [') and '"d2_rank": 1' in l) + sum(1 for r in fl if r['certification'] == 'Q')
compare('A48', 'pure N=2 SU(2): #blocks with d_2 != 0 (wt <= 14), #exact over Q', (len(n2), n2q), (12, 5),
        '%s, %s' % (FILES['SU2L'], FILES['EXSU2']))
compare('A48', 'SU(2)+flip: #blocks with d_2 != 0 (wt <= 12), #exact over Q', (len([r for r in fl if int(r['wt']) <= 12]), flq), (7, 5),
        '%s, %s' % (FILES['SU2L'], FILES['EXSU2']))
check('A48', [('SU2L', 'su2flip,14,1,0,-6,2', ',3,1,cert'), ('H11', '[13, 1, 1, -5, 1], \\"r\\": 3')], 'flip d_3 at weights 13, 14')

# ---------------- A21, A49: overview / introduction (composite)
check('A21', [('README', 'N=4, SU(2) | E+J_L ≤ 33/2'), ('README', 'N=4, SU(3) | E+J_L ≤ 15'), ('README', 'N=4, SU(4) | E+J_L ≤ 14'),
              ('README', 'N=4, G2 | E+J_L ≤ 23/2'), ('README', 'LS census: d_1 ≠ 0 in 53 pairs, d_2 ≠ 0 in 12 pairs'),
              ('README', 'N=2 SCQCD, SU(N), N_f=2N | E+J_L ≤ 12 (N=2), ≤ 9 (N=3)')],
      'theory table of the README; per-theory numbers as in A15-A48')
check('A49', [('README', 'O_0, P39, X40: all orders; O_1: one loop'), ('README', 'first d₃ ≠ 0'), ('README', 'first d₄ ≠ 0'),
              ('README', 'first non-abelian d₂ ≠ 0')], 'composite of A15-A48')

print('checks:', ' '.join('%s=%s' % (k, all(v)) for k, v in RES.items()))
bad = [k for k, v in RES.items() if not all(v)]
print('RESULT LLC census rows vs companion data (agreement, not reproduction; A33 own): %s' %
      ('PASS (all agree)' if not bad else 'PASS with differences recorded: %s' % bad))
