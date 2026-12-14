#!/usr/bin/env python3
"""S2 physics benchmarks: run each replay, extract the REPO quantity, compare with the independent value.

usage (REPO root):
  python3 subject/atlas/guard.py --rss 3000 --wall 1200 -- python3 subject/physics/bench.py [ROW ...]
No ROW: all rows.  Output: one block per row, last line "ROW <id> <PASS|FAIL> <seconds>".
Scripts that rewrite their own .log (explore/taxonomy/one-loop/*) run in a temporary copy of their folder;
3d induced level writes its JSON to a temporary file.  No file of the repository is written.
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[2]
ENV = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
ENV["PYTHONPATH"] = os.pathsep.join([p for p in ENV.get("PYTHONPATH", "").split(os.pathsep) if p] + [str(ROOT / "code")])
CACHE = {}
TMP = []


def run(rel, argv, copy=False):
    """run argv in ROOT/rel (or in a temporary copy of it); cached per process; returns (stdout, seconds)"""
    key = (rel, tuple(argv), copy)
    if key in CACHE:
        return CACHE[key][0], 0.0
    cwd = ROOT / rel
    if copy:
        t = Path(tempfile.mkdtemp(prefix="bench_"))
        TMP.append(t)
        shutil.copytree(cwd, t / rel)
        (t / "code").symlink_to(ROOT / "code")
        cwd = t / rel
    t0 = time.time()
    p = subprocess.run([sys.executable] + list(argv), cwd=cwd, env=ENV, capture_output=True, text=True, timeout=1150)
    dt = time.time() - t0
    if p.returncode != 0:
        raise RuntimeError("%s %s: rc %d\n%s" % (rel, argv, p.returncode, p.stderr[-2000:]))
    CACHE[key] = (p.stdout, dt)
    return p.stdout, dt


def need(cond, msg):
    if not cond:
        raise AssertionError(msg)


# ------------------------------------------------------------------ one-loop anomalies
ONE = "explore/taxonomy/one-loop"


def supertrace_rows(name):
    """lines 'name ... S_H = a  I_phys = b  S_H = -I_phys: True' for both test algebras, and the formal S_H"""
    out, dt = run(ONE, ["supertrace.py"], copy=True)
    pat = re.compile(r"^\s+" + re.escape(name) + r"(?: \[N\+=(\d)\])?\s+H=(\d)\s+S_H = (\S+)\s+I_phys = (\S+)\s+S_H = -I_phys: (\w+)\s+sides: (\w+)\s+forms: (\w+)")
    num = [m.groups() for m in map(pat.match, out.splitlines()) if m]
    formal = [l.split(name, 1)[1].strip() for l in out.splitlines()
              if l.startswith("  " + name) and "S_" in l and "I_phys" not in l]
    return num, formal, dt


def check_anomaly(name, formal_expected, nonzero=True, extra=()):
    num, formal, dt = supertrace_rows(name)
    need(num, "no supertrace line for " + name)
    for (_, H, s, i, ok, sides, forms) in num:
        need(ok == "True" and sides == "True" and forms == "True", "supertrace flags %s" % ((s, i, ok, sides, forms),))
        need(sp.Rational(s) == -sp.Rational(i), "S_H != -I_phys")
    nz = sum(sp.Rational(g[3]) != 0 for g in num)
    need((nz > 0) == nonzero, "nonvanishing pattern")
    need(formal and formal[0] == formal_expected, "formal S_H %r != %r" % (formal, formal_expected))
    print("  supertrace: %d evaluations (sl3, sl2 at random rational x), S_H = -I_phys, %d nonzero" % (len(num), nz))
    print("  formal %s   (expected -I_phys: %s)" % (formal[0], formal_expected))
    for e in extra:
        dt += e()
    return dt


def casimir_line(prefix):
    out, dt = run(ONE, ["casimirs.py"], copy=True)
    ls = [l for l in out.splitlines() if l.strip().startswith(prefix)]
    need(ls, "casimirs: no line " + prefix)
    return ls[0].strip(), dt


def polygon_cH(H):
    out, dt = run(ONE, ["polygon.py"], copy=True)
    m = re.search(r"c_H = \(-1\)\^H/H!: \[(.*)\]", out)
    vals = [sp.Rational(v.strip(" '")) for v in m.group(1).split(",")]
    need(vals[H - 1] == sp.Integer(-1) ** H / sp.factorial(H), "c_H")
    print("  polygon kernel c_%d = %s = (-1)^H/H!" % (H, vals[H - 1]))
    return dt


N, nf, nA, nS, nv, nF = sp.symbols("N n_f n_A n_S n_v n_F")
p2, p3, p4, p6 = sp.symbols("p2 p3 p4 p6")


def ext_4d():
    line, dt = casimir_line("4d N=1, sl(N): anomaly coefficients")
    need("A(fund)=1, A(fund*)=-1, A(Lambda2) = N - 4 , A(Sym2) = N + 4 , A(adj) = 0" in line, line)
    # textbook: SU(5) 10 + 5bar anomaly free, A(Lambda2)+A(fund*) = (N-4) - 1 = 0 at N = 5
    need(sp.solve(sp.Eq(N - 4 - 1, 0), N) == [5], "SU(5)")
    print("  A(Lambda2) = N-4, A(Sym2) = N+4; Lambda2 + fund* anomaly-free iff N = 5 (SU(5) 10+5bar)")
    return dt


def ext_2d02():
    line, dt = casimir_line("2d (0,2), sl(N)")
    need("S_1 = -p2*(2*N + n_F - 2*n_f)" in line, line)
    print("  sl(N), n_f (N+Nbar) chirals, n_F Fermis in N: S_1 = -(2N + n_F - 2 n_f) p2")
    return dt


def ext_6d():
    line, dt = casimir_line("irreducible p4 coefficient")
    need("Eq(N*n_A + N*n_S - 2*N - 8*n_A + 8*n_S + n_f, 0)" in line, line)
    c = N * nA + N * nS - 2 * N - 8 * nA + 8 * nS + nf
    s1 = sp.solve(c.subs({nA: 0, nS: 0}), nf)
    s2 = sp.solve(c.subs({nA: 1, nS: 0}), nf)
    line2, dt2 = casimir_line("6d (1,0), so(N), n_v vector hypers")
    need("S_3 = -3*p2**2 + p4*(-N + n_v + 8)" in line2, line2)
    s3 = sp.solve(-N + nv + 8, nv)
    need(s1 == [2 * N] and s2 == [N + 8] and s3 == [N - 8], (s1, s2, s3))
    print("  tr F^4 cancels: SU(N) n_f = %s; SU(N)+Lambda2 n_f = %s; SO(N) n_v = %s" % (s1[0], s2[0], s3[0]))
    return dt + dt2


def ext_10d():
    line, dt = casimir_line("so(N)  Tr_adj x^6")
    need(line.endswith("N*p6 + 15*p2*p4 - 32*p6"), line)
    out, dt2 = run("explore/type-i", ["hexagon.py"])
    need("primitive coefficient N-32" in out, "hexagon")
    tr = N * p6 + 15 * p2 * p4 - 32 * p6
    need(sp.solve(sp.Poly(tr, p6, p2, p4).coeff_monomial(p6), N) == [32], "N=32")
    print("  so(N): Tr_adj x^6 = (N-32) p6 + 15 p2 p4; irreducible p6 vanishes iff N = 32; hexagon.py: primitive coefficient N-32")
    return dt + dt2


def ext_hcs3():
    out, dt = run(ONE, ["assemble.py"], copy=True)
    need("omega_1 = N_1 c_3 3! Delta S_3 = Delta*Str_ad/(16*pi**3)" in out and "equal: True" in out, "assemble (b)")
    line, dt2 = casimir_line("so(N)  Tr_adj x^4")
    need(line.endswith("N*p4 + 3*p2**2 - 8*p4"), line)
    need(sp.solve(N - 8, N) == [8], "")
    print("  assemble (b): omega_1 = Delta Str_ad x^4/(16 pi^3); so(N): Tr_ad x^4 = (N-8) p4 + 3 p2^2 -> irreducible part vanishes iff N = 8")
    return dt + dt2


# ------------------------------------------------------------------ twistor rows
LD = "explore/line-defects"


def sdym():
    dt = 0.0
    for script, tag in (("chain.py", "grounded covariance, gauge box, three gravity boxes passed"),
                        ("check_gauge.py", "published transverse coefficients 3696 ordered longitudinal tests 25"),
                        ("cartan_residue.py", "C = -1/(8*period**3)")):
        out, d = run(LD, [script])
        dt += d
        need(tag in out, script)
        print("  %s: %s" % (script, tag))
    sys.path.insert(0, str(ROOT / LD))
    import chain
    w, z = chain.w, chain.z
    pi, I = sp.pi, sp.I
    # REPO: M_0000 (Fernandez (7.10) prefactor, REPO Schwinger network integral)
    value, radial = chain.integrated((0, 1, 1, 0), (0, 0, 0, 0), (3, 3, 3), True)
    pref = -sp.Rational(1, 4) * (2 * pi * I) ** -2 * (4 * pi ** 2) ** -3 * 8
    M_repo = sp.simplify(pref * (-2 * pi * I) ** 6 * value / (w - z))
    z0, z12 = (w + z) / 2, w - z
    M_fern = (3 * z0 / z12 + sp.Rational(1, 2)) / (96 * pi ** 2)          # Fernandez (7.14) = (36) = (53)
    need(sp.simplify(M_repo - M_fern) == 0, "M_0000")
    # REPO: alpha = pi^-2 * gauge_box(...,0,0)
    gb = chain.gauge_box((0, 1, 1, 0), (0, 0, 0, 0), 0, 0)
    alpha_repo = sp.Rational(gb[0].numerator, gb[0].denominator) / pi ** 2
    alpha_fern = -sp.Rational(3, 2) / ((2 * pi * I) ** 2 * 12)            # Fernandez (7.22) = (44)
    C_cp = sp.Rational(3, 2) / ((2 * pi * I) ** 3 * 12)                   # Costello-Paquette 2204.05301 (21)
    need(sp.simplify(alpha_repo - alpha_fern) == 0 and sp.simplify(alpha_repo - 1 / (32 * pi ** 2)) == 0, "alpha")
    need(sp.simplify(alpha_repo + 2 * pi * I * C_cp) == 0, "C")
    print("  M_0000 REPO = %s/(w-z) * dbar z0 ; Fernandez (7.14): (3 z0/z12 + 1/2)/(96 pi^2): equal"
          % sp.factor(sp.simplify(M_repo * (w - z))))
    print("  alpha REPO = %s ; Fernandez (7.22) = %s ; -(2 pi i) C_CP(2204 (21)) = %s" % (
        alpha_repo, sp.simplify(alpha_fern), sp.simplify(-2 * pi * I * C_cp)))
    return dt


def sdgr():
    out, dt = run(".", ["subject/literature/repro_bittleston_alpha.py"])
    for tag in ("(C.11) jets (1, 0, 0, 1) pref 36: -22*w/35 - 13*z/35   printed -22*w/35 - 13*z/35   MATCH",
                "(C.14) jets (0, 1, 1, 0) pref 36: -8*w/35 - 6*z/35   printed -8*w/35 - 6*z/35   MATCH",
                "(C.15 l.1) jets (0, 0, 0, 0) pref 81/64: -3/16   printed -3/16   MATCH",
                "(C.15 l.2) jets (1, 0, 0, 1) pref 36: -1   printed -1   MATCH",
                "(C.15 l.3) jets (0, 1, 1, 0) pref 36: -2/5   printed -2/5   MATCH",
                "solution: [{alpha: 2/(5*pi**2), beta22: 7/(5*pi**2)}]",
                "beta44 = [{beta44: 3/(8*pi**2)}]"):
        need(tag in out, tag)
        print("  " + tag)
    need(out.rstrip().endswith("MATCH"), "RESULT")
    return dt


# ------------------------------------------------------------------ qualified / failing rows
def gkw109():
    out, dt = run("explore/taxonomy/higher-order-completion/gkw-eq109", ["check_bitriangle.py"])
    need(out.count("equals -l1(l1+l2+l3)/(8 pi U^{5/2}): True") == 4, "direct")
    need(out.count("direct omega/(alpha wedge rho) = {1}") == 4, "alpha rho")
    r = set(re.findall(r"printed\(eq\.109\)/direct = \{(.*)\}", out))
    print("  REPO omega_bitri = -l1(l1+l2+l3)/(8 pi U^{5/2}) iota_E at 4 rational t-points; = GKW alpha_bitri wedge rho")
    print("  printed (109) / REPO = %s" % r)
    need(r == {"-2*pi**3"}, "ratio")
    return dt, "FAIL"


def konishi():
    out, dt = run("explore/taxonomy/qn-holomorphic", ["n4_llc_check.py"])
    need("a2 a0 / a1^2 = -1/24   (LLC: -1/24)" in out and "b1 / a1 = -1   (LLC: -1)" in out, "ratios")
    print("  a2 a0/a1^2 = -1/24, b1/a1 = -1 (LLC eq-2-26..2-28, same framework); absolute a1 vs Konishi (1984): not computed")
    return dt


def operatope():
    out, dt = run(".", ["subject/literature/repro_operatope_tritriangle.py"])
    need("(119) = -I^{S1}(lex) = -K_htk(lex)" in out and "fails with the printed sign of (119): PASS" in out, "op")
    print("  REPO I_tritri = K_htk = -(119); (51) holds with +I^{S1}, fails with printed (119)")
    return dt, "FAIL"


def bgcap():
    out, dt = run(".", ["subject/literature/repro_bg_dunce.py"])
    need("route A (tb) MATCH, route B (definition) MATCH" in out, "bg")
    print("  alpha_cap = pi[a4(da1da3+da2da3) - a3(da1da4+da2da4) + (a1+a2)da3da4]/(8 psi^{3/2}): MATCH")
    return dt


def ind3d():
    f = Path(tempfile.mkdtemp(prefix="bench_")) / "u1m1_14.json"
    TMP.append(f.parent)
    out, dt = run("explore/physics/3d-induced-level",
                  ["ilevel.py", "U1_1,m1", "14", "--primes", "0,2147483647", "--level", "1", "--kernel-order", "4", "--out", str(f)])
    e3 = re.search(r"flav \(-1, -1\) H\(R,af\) \{[^}]*\} d2 \{\} E3 (\{[^}]*\})", out).group(1)
    lev = re.search(r"'\(-1, -1\)': (\{[^}]*\})", out).group(1)
    x = sp.Symbol("x")
    pe = sum(v * x ** (int(k.split(",")[0]) // 4) for k, v in eval(e3).items())
    pl = sum(v * x ** int(k) for k, v in eval(lev).items())
    print("  U(1), charges (1,-1), J=7/2, f=(-1,-1): E_inf(k=0) = %s ; H(Q_0(k_eff)) = %s" % (sp.expand(pe), sp.expand(pl)))
    need(sp.expand(pe - (3 * x + 5 * x ** 2 + 2 * x ** 3)) == 0 and sp.expand(pl - (2 * x + 3 * x ** 2 + x ** 3)) == 0, "witness")
    return dt, "FAIL"


def oz5d():
    out, dt = run(LD, ["oh_zhou.py"])
    need("wedge at the common bulk vertex = 0" in out, "oz")
    print("  " + out.strip().splitlines()[-1])
    return dt, "FAIL"


ROWS = {
    "anom_2d02": lambda: check_anomaly("2d N=(0,2) [ESW (2,0)], chirals R, Fermis F", "S_1 = -1 Tr_adj + 1 Tr_R + -1 Tr_F",
                                       extra=(ext_2d02, lambda: polygon_cH(1))),
    "anom_2d40": lambda: check_anomaly("2d N=(4,0), hypers U", "S_1 = -2 Tr_adj + 1 Tr_U"),
    "anom_2dN0": lambda: check_anomaly("2d N=(N+,0), N+ = 2..7", "S_1 = -1 Tr_adj + -1/2 Tr_adj*(N+-2)"),
    "anom_4dN1": lambda: check_anomaly("4d N=1, chirals R", "S_2 = -1 Tr_adj + 1 Tr_R", extra=(ext_4d, lambda: polygon_cH(2))),
    "anom_6d10": lambda: check_anomaly("6d N=(1,0), hypers U, form U//g", "S_3 = -1 Tr_adj + 1/2 Tr_U",
                                       extra=(ext_6d, lambda: polygon_cH(3))),
    "anom_10d": lambda: check_anomaly("10d N=(1,0)", "S_5 = -1/2 Tr_adj", extra=(ext_10d, lambda: polygon_cH(5))),
    "anom_zero": lambda: sum(check_anomaly(n, f, nonzero=False) for n, f in (
        ("2d N=(2,2), chirals R", "S_1 = 0"), ("2d N=(4,4), hypers U", "S_1 = 0"), ("2d N=(8,8)", "S_1 = 0"),
        ("4d N=2, hypers U", "S_2 = 1 Tr_U"), ("4d N=4", "S_2 = 0"), ("6d N=(1,1)", "S_3 = 0"), ("8d N=1", "S_4 = -1 Tr_adj"))),
    "hcs3": ext_hcs3,
    "sdym": sdym,
    "sdgr": sdgr,
    "gkw109": gkw109,
    "konishi": konishi,
    "operatope": operatope,
    "bgcap": bgcap,
    "ind3d": ind3d,
    "oz5d": oz5d,
}


def main(names):
    summary = []
    for name in names:
        print("== " + name, flush=True)
        t0 = time.time()
        try:
            r = ROWS[name]()
            status = r[1] if isinstance(r, tuple) else "PASS"
        except Exception as exc:  # noqa: BLE001
            print("  ERROR %s: %s" % (type(exc).__name__, str(exc)[:500]))
            status = "ERROR"
        dt = time.time() - t0
        print("ROW %s %s %.1f" % (name, status, dt), flush=True)
        summary.append((name, status, dt))
    print("== summary")
    for name, status, dt in summary:
        print("  %-10s %-5s %6.1f s" % (name, status, dt))
    for t in TMP:
        shutil.rmtree(t, ignore_errors=True)


if __name__ == "__main__":
    main(sys.argv[1:] or list(ROWS))
