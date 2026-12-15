#!/usr/bin/env python3
"""LLC 2611.24160: replay of the author's exact (PRIME=0) certificate verifier on the author's certificates
(companion repo quantum-lifts-results, local clone ~/claude_work/qlr_repo, read-only; run from a temporary cwd with
PYTHONDONTWRITEBYTECODE=1 so nothing is written into the clone).

Rows: A48 (four-loop lift certified on 106,587 monomials), A47 (rows (9;1,1;-4) r=2 and (16;1,1;-8) r=4 of
local-ch9-higher-lifts, theory U(1) with W = y g0 g+ g- + (h/3) g0^3 = family singlet_cubic_self).
Also records which certificates have no runnable verifier in the clone (cert_dr.py imports nonab, elim, hunt2, hunt3,
nonab_hunt, absent) and which carry no verifier at all (ls_su3_P14, mass_su2_O7).
Verifier checks (V1) chain sum_{a+b=k} Q_a x_b = 0, (V2) phi vanishes on all stacked images of every stage monomial,
(V3) Q_0 t = 0, phi_r(t) != 0: d_r[x_0] != 0, i.e. rank d_r >= 1 (not = 1).
"""
import json
import os
import subprocess
import sys
import tempfile
import time

QLR = os.path.expanduser('~/claude_work/qlr_repo/certificates')
VER = os.path.join(QLR, 'verify_abelian_cert.py')
RUNS = [
    ('A47 (9;1,1;-4) r=2', 'singlet_cubic_self', [9, 1, 1, -4, [0], [0]], 2, 'singlet_cubic_self_9_1_1_m4_d2_cert.json.gz', None),
    ('A47/A48 (16;1,1;-8) r=4', 'singlet_cubic_self', [16, 1, 1, -8, [0], [0]], 4,
     'singlet_cubic_self_16_1_1_m8_d4_cert.json.gz', 106587),
]


def run(fam, key, r, cert):
    env = dict(os.environ, PRIME='0', PYTHONDONTWRITEBYTECODE='1', MAX_RSS_MB='1200')
    with tempfile.TemporaryDirectory() as tmp:
        t0 = time.time()
        p = subprocess.run([sys.executable, '-B', VER, fam, json.dumps(key), str(r), os.path.join(QLR, cert)],
                           cwd=tmp, env=env, capture_output=True, text=True)
        dt = time.time() - t0
    rep = None
    for line in p.stdout.splitlines():
        if line.startswith('{'):
            rep = json.loads(line)
    return p.returncode, rep, dt, p.stderr.strip().splitlines()[-3:]


ok = {}
for tag, fam, key, r, cert, nmon in RUNS:
    rc, rep, dt, tail = run(fam, key, r, cert)
    good = rc == 0 and rep is not None and rep.get('verified') is True and rep.get('P') == 0
    stages = [rep.get('V2_stage%d_monomials' % m) for m in range(1, r + 1)] if rep else None
    tot = sum(stages) if stages else None
    line = '%s: %s %s r=%d PRIME=0 rc=%d verified=%s phi_r(t)=%s V2 stage monomials %s (sum %s) %.1f s' % (
        tag, fam, json.dumps(key), r, rc, rep.get('verified') if rep else None, rep.get('phi_%d(t)' % r) if rep else None,
        stages, tot, dt)
    if nmon is not None:
        good_n = tot is not None and (tot == nmon or (tot + 0) == nmon)
        line += ' ; LLC count %d: %s' % (nmon, 'match' if tot == nmon else 'differs')
    print(line)
    if not good:
        print('  stderr tail:', tail)
    ok[tag] = good

# certificates without a runnable verifier in the clone
mods = ['nonab', 'elim', 'hunt2', 'hunt3', 'nonab_hunt']
missing = [m for m in mods if not os.path.exists(os.path.join(QLR, m + '.py'))]
print('cert_dr.py (verifier of n2su2_10_0_0_m5_m2_d2_cert.json.gz) imports %s; absent from the clone: %s' % (mods, missing))
for c in ['ls_su3_P14_d2_cert.json.gz', 'mass_su2_O7_cert.json.gz']:
    print('%s: no verifier shipped (stored self-reported checks only)' % c)

# the 106,587 of LLC l.~916 versus the stage blocks of the d4 certificate
print('checks:', ' '.join('%s=%s' % (k, v) for k, v in ok.items()))
print('RESULT LLC certificate replay (A47 rows (9;1,1;-4), (16;1,1;-8); A48 four-loop clause): %s'
      % ('PASS' if all(ok.values()) else 'FAIL'))
