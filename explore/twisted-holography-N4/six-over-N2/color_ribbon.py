"""Independent recomputation of the boundary color polynomial of Q_n on
tr(beta1 beta2 beta3 b^{n-2} gamma^I): input trace tr(X_1...X_m F), m=n+1,
adjoint chain tr([X_s(m),[...,[X_s(1),D]]] E), summed over s in S_m,
U(N) completeness sum_A (t_A)_ij (t_A)_kl = d_il d_jk (tau=1).
Exact integer bookkeeping; N kept symbolic by counting free index loops.
Also records (h, f) = (handles, empty faces) per term."""
import itertools, sys, json
from collections import defaultdict

def contract(W1, W2, m):
    # letters: list of (trace_id, name); names 'X1'..'Xm','D','E','F'
    letters = [(0, x) for x in W1] + [(1, x) for x in W2]
    par = list(range(2 * len(letters)))
    def f(a):
        while par[a] != a:
            par[a] = par[par[a]]; a = par[a]
        return a
    def u(a, b): par[f(a)] = f(b)
    IN = lambda i: 2 * i; OUT = lambda i: 2 * i + 1
    for t, W in ((0, W1), (1, W2)):
        idx = [i for i, (tt, _) in enumerate(letters) if tt == t]
        for a, b in zip(idx, idx[1:] + idx[:1]):
            u(OUT(a), IN(b))
    pos = defaultdict(list)
    for i, (_, x) in enumerate(letters):
        if x.startswith('X'): pos[x].append(i)
    for k in range(1, m + 1):
        x, y = pos['X%d' % k]
        u(IN(x), OUT(y)); u(OUT(x), IN(y))
    mats = {x: i for i, (_, x) in enumerate(letters) if x in 'DEF'}
    classes = {f(n) for n in range(2 * len(letters))}
    used = set()
    for x, i in mats.items():
        used.add(f(IN(i))); used.add(f(OUT(i)))
    free = len(classes - used)
    nxt = {}
    inof = {f(IN(i)): x for x, i in mats.items()}
    for x, i in mats.items():
        nxt[x] = inof[f(OUT(i))]
    cyc, seen = [], set()
    for x in 'DEF':
        if x in seen: continue
        c = [x]; seen.add(x); y = nxt[x]
        while y != x:
            c.append(y); seen.add(y); y = nxt[y]
        r = min(range(len(c)), key=lambda j: c[j:] + c[:j])
        cyc.append(''.join(c[r:] + c[:r]))
    return tuple(sorted(cyc)), free

def color_poly(n):
    m = n + 1
    W1 = ['X%d' % k for k in range(1, m + 1)] + ['F']
    res = defaultdict(lambda: defaultdict(int))
    for s in itertools.permutations(range(1, m + 1)):
        words = [(1, ['D'])]
        for k in s:
            X = 'X%d' % k
            words = [w for (sg, ww) in words for w in ((sg, [X] + ww), (-sg, ww + [X]))]
        for sg, ww in words:
            st, free = contract(W1, ww + ['E'], m)
            res[st][free] += sg
    return {k: dict(v) for k, v in res.items()}

out = {}
for n in range(2, 6):
    r = color_poly(n)
    clean = {'|'.join(k): {str(p): c for p, c in sorted(v.items()) if c} for k, v in r.items()}
    clean = {k: v for k, v in clean.items() if v}
    out[n] = clean
    print('n =', n)
    for k, v in clean.items():
        print('   ', k, ' N^power: coeff ->', v)
    # handle data: power f of N on connected single-trace term; h = (n - f)/2
    for k, v in clean.items():
        if '|' not in k:
            print('    (h,f,coeff) on', k, ':', [((n - int(p)) // 2, int(p), c) for p, c in sorted(v.items(), key=lambda t: -int(t[0]))])
expected = {2: {2: 1, 0: 6}, 3: {3: 1, 1: 12}, 4: {4: 1, 2: 36, 0: 120}, 5: {5: 1, 3: 63, 1: 360}}
ok = True
for n, e in expected.items():
    a = {int(p): c for p, c in out[n]['DEF'].items()}
    b = {int(p): c for p, c in out[n].get('DFE', {}).items()}
    lead = a[n]
    norm_a = {p: c // lead for p, c in a.items()}
    sgn = (-1) ** (n + 1)
    norm_b = {p: (c // lead) * sgn for p, c in b.items()}
    multi = [k for k in out[n] if '|' in k]
    good = (norm_a == e and norm_b == e and all(c % lead == 0 for c in a.values()))
    print('n=%d  DEF poly/lead=%s  (-1)^{n+1} DFE poly/lead=%s  lead=%d  multitrace structures=%s  match README=%s'
          % (n, norm_a, norm_b, lead, multi, good))
    ok &= good
formula = lambda n: (__import__('math').comb(n + 2, 4) + n * (n - 1) + __import__('math').comb(n, 3) + 2 + (-1) ** n * (n - 1))
print('one-handle formula n=2..5:', [formula(n) for n in range(2, 6)])
ok &= [formula(n) for n in range(2, 6)] == [6, 12, 36, 63]
print('ALL_OK' if ok else 'FAIL')
json.dump(out, open(sys.argv[1] if len(sys.argv) > 1 else '/dev/null', 'w'), indent=1)
