"""Numerator size of sample (0,3,6) K4 entries: k, total degree, max per-edge degree, terms (FAST.md section 5).
python3 probe_numerator.py VID ..."""
import json, sys, time
from pathlib import Path
from fractions import Fraction
REPO = Path("/Users/libotao/claude_work/holomorphic-topological-feynman-diagrams")
sys.path.insert(0, str(REPO/"subject/fast"))
import fast
vals = json.load(open(REPO/"subject/atlas/values_computed.json"))["values"]
want = set(sys.argv[1:])
for e in vals:
    if e["vid"] not in want: continue
    G = fast._graph(e["graph"]["edges"]); H, T = e["H"], e["T"]
    lamr = fast._lam_rows(G, e["sources"], H)
    t0=time.perf_counter(); P, c, q = fast.numerator(G, lamr, H, T); t1=time.perf_counter()
    n=G.loops; q0 = n+H+(Fraction(1,2) if T==1 else 0)
    degs = P.degrees(); 
    print(e["vid"], "T n H", T, n, H, "N", G.ne, "k", q0-q, "deg", P.total_degree(), "maxdeg_e", max(degs), "terms", len(P), "t_num %.2f"%(t1-t0), "chains", [len(ch.edges) for ch in fast.series_chains(G)], flush=True)
