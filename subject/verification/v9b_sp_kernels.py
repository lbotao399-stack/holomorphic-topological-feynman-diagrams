"""s08 Corollary cor:spkernel (eq:spkernel): K_Gamma(lambda) of series-parallel Gamma at (H,T) = (2,0), (1,1), (2,1).
Own Omega_Gamma (v9lib.Kernel: def:network, def:cycles, def:forms, def:kernel; numba; validated here against
vlib.kernel_form exact rational forms at random rational points), projective integral by Hepp sectors + Gauss-Legendre
(T=1: x = u^2). Sources and graphs: subject/atlas/values_computed.json (read only); k(Gamma) by v9lib SP code.
Usage: v9b_sp_kernels.py [VID ...] [m=a,b,...]"""
import json
import math
import os
import random
import sys
import time
from fractions import Fraction as Fr

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import v9lib as V  # noqa: E402
import vlib as L  # noqa: E402

T0 = time.time()
rng = random.Random(9002)
HERE = os.path.dirname(os.path.abspath(__file__))
JS = os.path.join(HERE, "..", "atlas", "values_computed.json")


def log(*a):
    print(*a, flush=True)


def load(vids):
    d = json.load(open(JS))
    return {x["vid"]: x for x in d["values"] if x["vid"] in vids}


def k_of(nv, edges):
    res = V.k_over_decompositions(nv, [tuple(e) for e in edges], rng, reps=4)
    vals = set().union(*res.values()) if res else set()
    return vals


def validate(K, nv, edges, H, T, lam, trials=3):
    G = L.Graph(nv, edges)
    worst = 0.0
    for _ in range(trials):
        t = [Fr(10 ** rng.uniform(-5, 0)).limit_denominator(10 ** 12) for _ in edges]
        W, net = L.kernel_form(G, t, H, T, lam=lam)
        Dv = ((1j) ** (G.n * T)).real * float(L.density_from_top(W, t, G.N)) * float(net["U"]) ** (-H - T / 2)
        for drop in range(G.N):
            Dn = K.density([float(x) for x in t], drop)
            worst = max(worst, abs(Dn - Dv) / abs(Dv))
    return worst


def frac_near(x, maxden):
    f = Fr(x).limit_denominator(maxden)
    return f, abs(float(f) - x)


def run(entry, ms):
    nv = entry["graph"]["nv"]
    edges = [tuple(e) for e in entry["graph"]["edges"]]
    H, T = entry["H"], entry["T"]
    src = [[Fr(c) for c in v] for v in entry["sources"]]
    assert all(sum(src[v][i] for v in range(nv)) == 0 for i in range(H))
    lam = src[:nv - 1]
    K = V.Kernel(nv, edges, H, T, lam)
    kv = k_of(nv, edges)
    val = entry["value"]
    if T == 0:
        ref = float(Fr(val["1"]))
        label = "%s" % val["1"]
    else:
        (lab, coef), = val.items()
        kk = int(lab.split("^")[1])
        ref = float(Fr(coef)) * math.pi ** kk
        label = "%s pi^%d" % (coef, kk)
    vrel = validate(K, nv, edges, H, T, lam)
    log("%s %s (H,T)=(%d,%d) n=%d N=%d edges=%s lambda=%s" % (entry["vid"], entry["id"], H, T, K.n, K.N, edges,
                                                             [[str(c) for c in v] for v in src]))
    log("   SP: (k,h) over decompositions %s; density vs vlib exact: max rel %.1e" % (sorted(kv), vrel))
    out = []
    for m in ms:
        t1 = time.time()
        v = K.integrate(m, usq=(T == 1))
        out.append(v)
        log("   m=%-2d K = %.15g   (%.0fs)" % (m, v, time.time() - t1))
    v = out[-1]
    rel = abs(v - ref) / abs(ref)
    if T == 0:
        f, err = frac_near(v, 1000)
        log("   json %s = %.15g; rel diff %.1e; nearest p/q (q<=1000) to own value: %s (|diff| %.1e)" % (label, ref, rel, f, err))
    else:
        k = next(iter(kv))[0]
        f, err = frac_near(v / math.pi ** k, 1000)
        log("   json %s = %.15g; rel diff %.1e; own K/pi^k(Gamma) = %.12g, nearest p/q (q<=1000): %s (|diff| %.1e); k(Gamma)=%d, json power %d"
            % (label, ref, rel, v / math.pi ** k, f, err, k, kk))
    return rel


if __name__ == "__main__":
    vids = [a for a in sys.argv[1:] if a.startswith("C")]
    ms_arg = [a for a in sys.argv[1:] if a.startswith("m=")]
    ms = [int(x) for x in ms_arg[0][2:].split(",")] if ms_arg else None
    E = load(set(vids))
    for vid in vids:
        e = E[vid]
        N = len(e["graph"]["edges"])
        mm = ms or {3: [12, 16], 5: [12, 16], 7: [6, 7]}[N]
        run(e, mm)
    log("total %.1fs" % (time.time() - T0))
