"""Atlas check of the value-ring theorem (RING.md): every exact atlas value against the weight-graded ring.

For each value of subject/atlas/db.json:
  C = nf(Gamma) (series/parallel normal form, Theorem thm:reach-nf), certificate tier of C (cores_h*.json; several
  records of one core: F before C before '--'); in scope of Theorem thm:ring: C = B_2 or tier F1, F1w3,
  labels: '1' (weight 0), 'z3','z5','z7' (3,5,7), 'z3*z3' (6), 'pi^k' (k; MZV iff k even), 'sqrtpi^k' (not MZV).
T = 0 checks, per nonzero label:
  (a) MZV label;
  (b) weight <= w(C) = |E_C| - 2  (B_2: 0)                       [Theorem thm:ring, per core]
  (c) weight <= w(H, n) = max(0, min(2n - 2, (H - 1) n + 2) + n - 3)   [Theorem thm:ring, per (H, n)]
  (d) weight <= min(2 h_C - 3, 2 |V_C| - 5)  (B_2: 0)             [PROBLEMS A4, conjecture]
T = 1: label pattern per (n, core) (pi^k, sqrtpi^k), recorded.
python3 check_atlas_ring.py  (from this folder)  -> stdout log
"""
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "subject" / "atlas"))
sys.path.insert(0, str(REPO / "code"))

import atlas_lib as A  # noqa: E402

WEIGHT = {"1": 0, "z3": 3, "z5": 5, "z7": 7, "z3*z3": 6}


def label_info(lab):
    if lab in WEIGHT:
        return True, WEIGHT[lab]
    if lab.startswith("pi^"):
        k = int(lab[3:])
        return k % 2 == 0, k
    if lab.startswith("sqrtpi^"):
        k = int(lab[7:])
        return False, Fraction(k, 2)
    raise ValueError(lab)


def nf(nv, edges):
    """S/P normal form: ('B2', None) or ('core', (nv, cert))."""
    E = [tuple(sorted(e)) for e in edges]
    while True:
        cnt = Counter(E)
        dup = next((e for e, c in sorted(cnt.items()) if c > 1), None)
        if dup is not None and len(E) >= 3:
            E.remove(dup)
            continue
        nbrs = defaultdict(list)
        for a, b in E:
            nbrs[a].append(b)
            nbrs[b].append(a)
        v = next((v for v in sorted(nbrs) if len(nbrs[v]) == 2 and nbrs[v][0] != nbrs[v][1]), None)
        if v is not None and len(nbrs) >= 3:
            u, w = nbrs[v]
            E.remove(tuple(sorted((u, v))))
            E.remove(tuple(sorted((v, w))))
            E.append(tuple(sorted((u, w))))
            continue
        break
    verts = sorted({x for e in E for x in e})
    if len(verts) == 2:
        assert len(E) == 2, E
        return ("B2", None)
    rel = {x: i for i, x in enumerate(verts)}
    E2 = [(rel[a], rel[b]) for a, b in E]
    assert len(set(E2)) == len(E2) and min(Counter(x for e in E2 for x in e).values()) >= 3
    cert, _lab, _aut = A.canon(len(verts), E2)
    return ("core", (len(verts), tuple(map(tuple, cert))))


def value_labels(rec):
    v = rec["value"]
    out = set()
    if rec["kind"] == "fixed":
        for lab, q in v.items():
            if Fraction(q) != 0:
                out.add(lab)
    else:
        for term in v:
            for lab, q in term["coeff"].items():
                if Fraction(q) != 0:
                    out.add(lab)
    return out


def tier_rank(c):
    t = c["tier"]
    return 0 if t.startswith("F1") else 1 if t.startswith("F") else 2 if t.startswith("C") else 3


def main():
    certs = {}
    for f in sorted(HERE.glob("cores_h*.json")):
        for c in json.loads(f.read_text())["cores"]:
            k = (c["nv"], tuple(map(tuple, c["edges"])))
            if k not in certs or tier_rank(c) < tier_rank(certs[k]):
                certs[k] = c
    db = json.loads((REPO / "subject" / "atlas" / "db.json").read_text())
    graphs = {g["id"]: g for g in db["graphs"]}
    nfcache = {}
    stats = defaultdict(Counter)
    viol = []
    t1 = defaultdict(Counter)
    cores_seen = defaultdict(Counter)
    for rec in db["values"]:
        g = graphs[rec["id"]]
        if rec["id"] not in nfcache:
            nfcache[rec["id"]] = nf(g["nv"], g["edges"])
        kind, core = nfcache[rec["id"]]
        H, T, n, D = rec["H"], rec["T"], g["n"], g["D"]
        labs = value_labels(rec)
        if kind == "B2":
            cname, tier, wC, a4 = "B2", "SP", 0, 0
        else:
            nvC, neC = core[0], len(core[1])
            hC = neC - nvC + 1
            wC, a4 = neC - 2, min(2 * hC - 3, 2 * nvC - 5)
            c = certs.get(core)
            cname = (c["name"] if c and c["name"] else "h%d|V|%d|E|%d" % (hC, nvC, neC))
            if c is not None:
                cname += "#%d" % c["index"]
            tier = c["tier"] if c is not None else "uncertified"
        cores_seen[(D, n)][(cname, tier)] += 1
        key = (D, H, T, n)
        stats[key]["values"] += 1
        if T == 1:
            t1[(n, cname)][tuple(sorted(labs))] += 1
            continue
        wHn = max(0, min(2 * n - 2, (H - 1) * n + 2) + n - 3)
        ok = {"mzv": True, "core": True, "Hn": True, "A4": True}
        wmax = 0
        for lab in labs:
            mz, w = label_info(lab)
            wmax = max(wmax, w)
            if not mz:
                ok["mzv"] = False
            if w > wC:
                ok["core"] = False
            if w > wHn:
                ok["Hn"] = False
            if w > a4:
                ok["A4"] = False
        stats[key]["tier:" + tier] += 1
        stats[key]["scope:" + ("in" if tier == "SP" or tier.startswith("F1") else "out")] += 1
        for k, v in ok.items():
            stats[key][k + (":pass" if v else ":FAIL")] += 1
        if not all(ok.values()):
            viol.append(dict(uid=rec["uid"], id=rec["id"], H=H, T=T, n=n, core=cname, tier=tier, labels=sorted(labs),
                             wmax=wmax, w_core=wC, w_Hn=wHn, A4=a4, value=rec["value"], word=rec["word"],
                             sources=rec["sources"], ok=ok))
    print("T=0 checks per (D,H,T,n): values, MZV labels, weight<=|E_C|-2, weight<=w(H,n), weight<=A4(C); tiers")
    tot = Counter()
    for key in sorted(stats):
        s = stats[key]
        if key[2] != 0:
            continue
        tot.update(s)
        print("  D=%d H=%d T=%d n=%d: values=%d (in scope %d) mzv %d/%d core %d/%d Hn %d/%d A4 %d/%d tiers %s" % (
            key + (s["values"], s["scope:in"], s["mzv:pass"], s["values"], s["core:pass"], s["values"], s["Hn:pass"],
                   s["values"], s["A4:pass"], s["values"],
                   {k[5:]: v for k, v in sorted(s.items()) if k.startswith("tier:")})))
    print("T=0 total: values=%d (in scope %d) mzv %d core %d Hn %d A4 %d; uncertified-core values %d" % (
        tot["values"], tot["scope:in"], tot["mzv:pass"], tot["core:pass"], tot["Hn:pass"], tot["A4:pass"],
        tot["tier:uncertified"]))
    print("violations (T=0): %d" % len(viol))
    for v in viol:
        print("  VIOLATION", json.dumps(v))
    print("cores of atlas graphs with values, per (D,n): (core, tier): #values")
    for k in sorted(cores_seen):
        print("  D=%d n=%d:" % k, dict(sorted(cores_seen[k].items())))
    print("T=1 label patterns per (n, core): {labels: count}")
    for k in sorted(t1):
        print("  n=%d core=%s:" % k, dict(t1[k]))


if __name__ == "__main__":
    main()
