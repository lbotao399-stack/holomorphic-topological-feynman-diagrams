"""Assemble table.json and tower_table.tex from spans.json, minors.json, wheels_q3.log.
usage: python3 write_tex.py"""
import json
import os
import re
import sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import spans as S  # noqa: E402

TEX = {'1': '1', 'z3': r'\zeta_3', 'z5': r'\zeta_5', 'z7': r'\zeta_7', 'z9': r'\zeta_9',
       'z3*z3': r'\zeta_3^2', 'z3*z5': r'\zeta_3\zeta_5', 'z3*z3*z3': r'\zeta_3^3'}
NAME = {'K4': 'K_4=W_3', 'W4': 'W_4', 'W5': 'W_5', 'W6': 'W_6', 'prism': r'\mathrm{prism}', 'K33': 'K_{3,3}',
        'K5': 'K_5', 'K5-e': r'K_5\!-\!e', 'Z5': 'Z_5', 'K33+e': r'K_{3,3}\!+\!e', 'K4+K4': r'K_4\oplus_2K_4',
        'V7_0': r'V_7^{(0)}', 'V7_1': r'V_7^{(1)}', 'V7_2': r'V_7^{(2)}', 'V7_3': r'V_7^{(3)}',
        'V8_0': r'V_8^{(0)}', 'V8_1': r'V_8^{(1)}', 'V8_2': r'V_8^{(2)}', 'V8_3': r'V_8^{(3)}\,(\text{cube})',
        'V8_4': r'V_8^{(4)}\,(\text{Wagner})'}
ORDER = ['K4', 'W4', 'prism', 'K33', 'W5', 'K5-e', 'Z5', 'K33+e', 'K4+K4', 'V7_0', 'V7_1', 'V7_2', 'V7_3',
         'V8_0', 'V8_1', 'V8_2', 'V8_3', 'V8_4', 'W6', 'K5',
         'K5core_146', 'K5core_338', 'K5core_358', 'K5core_583', 'K5core_588', 'K5core_591', 'K5core_601',
         'K5core_603', 'K5core_594']
# graphs for which P_infinity is known as a set (upper inclusion proved, lower inclusion attained)
PROVED = {'K4': 'wheel thm', 'W4': 'wheel thm', 'W5': 'wheel thm', 'W6': 'wheel thm',
          'prism': '3-const thm', 'K33': '3-const thm', 'K5': '3-const thm', 'K5-e': '3-const thm + duality',
          'K4+K4': '2-sum of K_4', 'V7_1': '2-sum of K_4', 'V8_0': '2-sum of K_4'}


def texval(v):
    parts = []
    for k in S.BASIS:
        if k in v and F(v[k]):
            c = F(v[k])
            s = '-' if c < 0 else '+'
            a = abs(c)
            cs = '' if (a == 1 and k != '1') else (r'\tfrac{%d}{%d}' % (a.numerator, a.denominator)
                                                     if a.denominator != 1 else str(a.numerator))
            parts.append('%s%s%s' % (s, cs, '' if k == '1' else TEX[k]))
    out = ''.join(parts)
    return out[1:] if out.startswith('+') else out


def main():
    sp = json.load(open(os.path.join(HERE, 'spans.json')))
    mi = json.load(open(os.path.join(HERE, 'minors.json')))
    cores = {}
    for key, rec in sp.items():
        name, q = key.split('|')
        cores.setdefault(name, {})[int(q)] = rec
    table = {}
    for name in ORDER:
        lv = cores[name]
        E = S.GRAPHS[name]
        V = len({x for e in E for x in e})
        h = S.loops(E)
        N = len(E)
        if 2 not in lv:
            lv[2] = {'rank': 0, 'rref': [], 'maxweight': None, 'complete': True, 'labels': [],
                     'source': 'no convergent alpha: |E| != 2h' if N != 2 * h else 'not computed'}
            if N == 2 * h:
                lv[2]['complete'] = False
        qs = sorted(lv)
        spans_ = {}
        for q in qs:
            s = S.Span()
            for r in lv[q]['rref']:
                s.add({k: F(x) for k, x in r.items()})
            spans_[q] = s
        # nesting sanity (formal): P_q subset P_{q+1} for consecutive available complete levels
        nest = []
        for a, b in zip(qs, qs[1:]):
            if lv[a].get('complete') is True and lv[b].get('complete') is True and b == a + 1:
                nest.append([a, b, all(spans_[b].contains(r) for r in spans_[a].rref())])
        top = qs[-1]
        complete_all = all(lv[q].get('complete') is not False for q in qs)
        qstar = None
        if complete_all:
            for q in qs:
                if spans_[q].rank == spans_[top].rank and all(spans_[q].contains(r) for r in spans_[top].rref()):
                    qstar = q
                    break
        wb = min(2 * h - 3, 2 * V - 5)
        mw = max((lv[q]['maxweight'] or 0) for q in qs)
        table[name] = {
            'V': V, 'E': N, 'h': h, 'edges': [list(e) for e in E],
            'levels': {str(q): {'rank': lv[q]['rank'], 'basis_rref': lv[q]['rref'],
                                'witness_alpha_values': lv[q].get('witness', []),
                                'witness_minor_det': lv[q].get('witness_minor_det'),
                                'maxweight': lv[q]['maxweight'], 'complete': lv[q].get('complete'),
                                'orbits': lv[q].get('rows'), 'source': lv[q].get('source')} for q in qs},
            'formal_nesting_checks': nest,
            'first_level_equal_to_top_available': qstar,
            'P_infinity_status': PROVED.get(name, 'open (plateau observed only)' if complete_all
                                            else 'lower bound only (incomplete table)'),
            'max_weight_observed': mw, 'weight_bound_min(2h-3,2V-5)': wb, 'weight_bound_ok': mw <= wb}
    wq3 = open(os.path.join(HERE, 'wheels_q3.log')).read()
    wheel_q3 = [(int(n), int(r), int(e)) for n, r, e in re.findall(r'n=(\d+) q=3 convergent=\d+ rank=(\d+) '
                                                                   r'\(expected n-1=(\d+)\)', wq3)]
    minor_ok = [r for r in mi['span_checks'] if r.get('stable_check')]
    summary = {
        'cores': table,
        'wheels_q3_rank': wheel_q3,
        'minor_pairs': len(mi['minor_relation']),
        'minor_stable_checks_complete_tables': [len([r for r in minor_ok if r['big_tables_complete']]),
                                                 len([r for r in minor_ok if r['big_tables_complete']
                                                      and r['contained']])],
        'minor_level_checks_exceeding_theorem_shift': len(
            [r for r in mi['span_checks'] if not r.get('stable_check') and r['first_available_q_containing']
             and r['first_available_q_containing'] > r['theorem_level']]),
        'one_edge_identity_checks': [sum(r['checked'] for r in mi['identity_checks']),
                                     sum(r['mismatch'] for r in mi['identity_checks']),
                                     sum(r['rhs_divergent_or_missing'] for r in mi['identity_checks'])],
    }
    json.dump(summary, open(os.path.join(HERE, 'table.json'), 'w'), indent=1)

    # ---------------- LaTeX table ----------------
    L = []
    L.append(r'% generated by explore/circuit-general/period-tower/write_tex.py from table.json')
    L.append(r'\begin{table}[ht]\centering\scriptsize\setlength{\tabcolsep}{2.5pt}')
    L.append(r'\caption{Exact ranks of $\mathcal P_q(G)$ over $\mathbb Q$ in the fixed basis '
             r'$1,\zeta_3,\zeta_5,\zeta_3^2,\zeta_7,\zeta_3\zeta_5,\zeta_9,\zeta_3^3$ '
             r'(coefficient vectors from complete exact tables; no numerical fitting). '
             r'$q_*$: first level whose span equals the span at the highest computed level; '
             r"``thm'' marks graphs with $\mathcal P_\infty$ determined by a theorem. "
             r'$w$: maximal weight; $w_{\max}=\min(2h-3,2|V|-5)$. '
             r'Ranks in parentheses are lower bounds from incomplete tables.}')
    L.append(r'\label{periods:tower-table}')
    L.append(r'\begin{tabular}{@{}l c >{\raggedright\arraybackslash}p{2.5cm} >{\raggedright\arraybackslash}p{4.1cm} c c@{}}')
    L.append(r'\toprule')
    L.append(r'$G$ & $(|V|,|E|,h)$ & $q$: rank & span at top level & $q_*$ & $w/w_{\max}$\\')
    L.append(r'\midrule')
    for name in ORDER:
        t = table[name]
        qs = sorted(int(q) for q in t['levels'])
        ranks = []
        for q in qs:
            r = t['levels'][str(q)]
            s = str(r['rank']) if r['complete'] is not False else '(%d)' % r['rank']
            ranks.append('%d{:}%s' % (q, s))
        top = t['levels'][str(qs[-1])]
        gens = ',\\,'.join(texval(r) for r in top['basis_rref'])
        qs_ = t['first_level_equal_to_top_available']
        st = t['P_infinity_status']
        qtxt = '--' if qs_ is None else (str(qs_) + (r'\,(thm)' if name in PROVED else ''))
        nm = NAME.get(name, r'\mathrm{%s}' % name.replace('K5core_', r'K_5\text{-core }'))
        L.append(r'$%s$ & $(%d,%d,%d)$ & %s & $\langle %s\rangle$ & %s & %s/%d\\' % (
            nm, t['V'], t['E'], t['h'], ' '.join(ranks), gens, qtxt,
            t['max_weight_observed'] if t['max_weight_observed'] else '--', t['weight_bound_min(2h-3,2V-5)']))
    L.append(r'\bottomrule')
    L.append(r'\end{tabular}')
    L.append(r'\end{table}')
    body = '\n'.join(L) + '\n'
    open(os.path.join(HERE, 'tower_table_body.tex'), 'w').write(body)
    stm = open(os.path.join(HERE, 'tower_statements.tex')).read()
    open(os.path.join(HERE, 'tower_table.tex'), 'w').write(body + '\n' + stm)
    print('\n'.join(L))
    print(json.dumps({k: v for k, v in summary.items() if k != 'cores'}))


if __name__ == '__main__':
    main()
