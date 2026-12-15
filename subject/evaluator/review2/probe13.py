"""argv: line index in probe12.log, 'orig' | 'relab', 'fast' | 'evaluate'."""
import json, sys, time, resource
from fractions import Fraction as F
import common  # noqa
from common import relabel
import fast
from evaluate import evaluate
rec = json.loads(open("probe12.log").read().split("\n")[int(sys.argv[1])])
E0 = [tuple(e) for e in rec["E0"]]; lam = [[F(x) for x in r] for r in rec["lam"]]; H, T = rec["H"], rec["T"]
E, L = E0, lam
if sys.argv[2] == "relab":
    E, L = relabel(E0, lam, H, rec["perm"])
    E = [(b, a) if e in rec["R"] else (a, b) for e, (a, b) in enumerate(E)]
    E = [E[s] for s in rec["sig"]]
t0 = time.time()
if sys.argv[3] == "fast":
    v = fast.evaluate_fast(E, H, T, L); m = fast.LAST.get("route")
else:
    r = evaluate(E, H, T, L, escalate=False); v, m = (r.value or {}), "%s %s %s" % (r.kind, r.method, str(r.evidence)[:300])
print("%s %s %s: %s [%s] %.1f s maxrss %.0f MB" % (rec["id"], sys.argv[2], sys.argv[3], {k: str(x) for k, x in v.items()}, m,
      time.time() - t0, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20), flush=True)
