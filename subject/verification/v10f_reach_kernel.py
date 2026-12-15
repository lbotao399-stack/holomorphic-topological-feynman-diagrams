"""v10f: s07 cor:reach-kernel, eq:reach-kernel-core, numeric instances with C = nf(Gamma) = K4:
I_q(Gamma; alpha) = beta_Gamma(alpha) I_q(K4; alpha_C), beta_Gamma from the S/P moves of eq:reach-period.
Direct sector integrals (v9lib.period_sector_gj: Hepp sectors + Gauss-Jacobi, own code) on both sides; mpmath Beta.
Run: python3 v10f_reach_kernel.py"""
import os
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import v9lib as V  # noqa: E402

T0 = time.time()
NFAIL = 0


def log(*a):
    print(*a, flush=True)


def check(name, ok, detail=""):
    global NFAIL
    NFAIL += (not ok)
    log(("PASS " if ok else "FAIL ") + name + ("  " + detail if detail else ""))


K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
q = 2.0
cases = []
# K4 with edge 01 subdivided by vertex 4: edges (0,4),(4,1) + rest; S_4: alpha_01 = a + b, beta = B(a, b)
for a, b, rest in ((0.5, 0.5, [1, 1, 1, 1, 1]), (0.7, 0.3, [1, 1, 1, 1, 1]), (0.6, 0.8, [1.1, 0.9, 0.8, 1.2, 0.6])):
    ed = [(0, 4), (4, 1)] + K4[1:]
    cases.append(("K4, 01 subdivided", 5, ed, [a, b] + rest, [a + b] + rest, mp.beta(a, b), "B(%g,%g)" % (a, b)))
# K4 with edge 01 doubled: P_ef: alpha_01 = a + b - q, beta = B(q - a, q - b)
for a, b, rest in ((1.5, 1.5, [1, 1, 1, 1, 1]), (1.2, 1.8, [1, 1, 1, 1, 1]), (1.6, 1.8, [1.1, 0.9, 0.8, 1.2, 0.6])):
    ed = [(0, 1), (0, 1)] + K4[1:]
    cases.append(("K4, 01 doubled", 4, ed, [a, b] + rest, [a + b - q] + rest, mp.beta(q - a, q - b), "B(%g,%g)" % (q - a, q - b)))
MS = (7, 9)
k4cache = {}
for name, nv, ed, al, alC, beta, bstr in cases:
    assert abs(sum(al) - q * (len(ed) - nv + 1)) < 1e-12 and abs(sum(alC) - 3 * q) < 1e-12
    assert V.convergent(nv, ed, al, q) and V.convergent(4, K4, alC, q)
    t1 = time.time()
    lhs = [V.period_sector_gj(nv, ed, al, q, m) for m in MS]
    alC = [round(x, 12) for x in alC]
    key = tuple(alC)
    if key not in k4cache:
        k4cache[key] = [V.period_sector_gj(4, K4, alC, q, m) for m in (9, 12)]
    rhsK = k4cache[key]
    rhs = float(beta) * rhsK[-1]
    rel = abs(lhs[-1] - rhs) / abs(rhs)
    drift = abs(lhs[-1] - lhs[0]) / abs(lhs[-1])
    log("   %-18s alpha=%s: I(Gamma) m=%d %.12g, m=%d %.12g;  %s * I(K4; %s) = %.12g * %.12g = %.12g;  rel %.1e (m-drift %.1e) %.1fs"
        % (name, al, MS[0], lhs[0], MS[1], lhs[1], bstr, [round(x, 6) for x in alC], float(beta), rhsK[-1], rhs, rel, drift,
           time.time() - t1))
    check("eq:reach-kernel-core %s alpha=%s" % (name, al), rel < max(20 * drift, 1e-5))
z3 = 6 * mp.zeta(3)
k1 = k4cache[(1.0, 1, 1, 1, 1, 1)][-1]
check("control I_2(K4; 1) = 6 zeta(3)", abs(k1 - float(z3)) / float(z3) < 1e-6, "%.12g vs %.12g" % (k1, float(z3)))
log("=" * 100)
log("v10f: %d FAIL; wall %.1f s" % (NFAIL, time.time() - T0))
