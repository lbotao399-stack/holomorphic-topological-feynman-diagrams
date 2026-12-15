"""Core tables of RING.md section 5 and of Calculation calc:ring-cores from cores_h*.json and certify_h*.log.

Several records of one core (h, index): the best tier is kept (F1* < F2* < C* < '--'); tries of all records listed.
Core without a record: the GUARD line of its log(s) (certify_h{h}_{index}*.log).
In scope of Theorem thm:ring: tier F1 or F1w3 (Fubini sets, p = 1).
python3 ring_tables.py   -> stdout: markdown table, line '%%', LaTeX array
"""
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import certify_cores as CC  # noqa: E402

TEX = {"K4": "K_4", "W4": "W_4", "prism": "\\mathrm{prism}", "K33": "K_{3,3}", "K5-e": "K_5-e", "K33+e": "K_{3,3}+e",
       "G610": "G_{6,10}", "W5": "W_5", "V8": "V_8", "cube": "Q_3"}


def tier_rank(t):
    return 0 if t.startswith("F1") else 1 if t.startswith("F") else 2 if t.startswith("C") else 3


def main():
    recs = {}
    for f in sorted(HERE.glob("cores_h*.json")):
        for c in json.loads(f.read_text())["cores"]:
            recs.setdefault((c["h"], c["index"]), []).append(c)
    nm = CC.named()
    md = ["| $h$ | # | core | $(\\lvert V\\rvert,\\lvert E\\rvert)$ | planar | vw | tier | $p$ | in scope | "
          "$\\lvert E\\rvert-2$ | A4 | order $\\sigma$ | final letters | tries | edges |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    tex = []
    for h in (3, 4, 5):
        for c0 in CC.cores(h):
            i = c0["index"]
            rs = recs.get((h, i), [])
            name = nm.get((c0["nv"], tuple(map(tuple, c0["edges"]))), "")
            label = name or "C_{%d,%d}" % (h, i)
            if rs:
                c = min(rs, key=lambda r: tier_rank(r["tier"]))
                tries = "; ".join("%s %s (%d orders, %.0f s)" % (x["tier"], "yes" if x["found"] else "no", x["tested"],
                                                                x.get("seconds", 0)) for r in rs for x in r["tries"])
                planar, vw = int(c["planar"]), c["vw"]
            else:
                c = dict(c0, tier="--", weight_bound=c0["ne"] - 2, A4_bound=min(2 * h - 3, 2 * c0["nv"] - 5))
                planar = int(CC.nx.check_planarity(CC.nx.Graph([tuple(e) for e in c0["edges"]]))[0])
                vw = CC.R.vertex_width(c0["nv"], [tuple(e) for e in c0["edges"]])
                tries = []
            kills = []
            for lg in sorted(HERE.glob("certify_h%d_%d*.log" % (h, i)) if h == 5 else []):
                m = re.search(r"GUARD(.*)", lg.read_text())
                if m and "exit 0" not in m.group(1):
                    kills.append("%s: GUARD %s" % (lg.name, m.group(1).strip()))
            if kills:
                tries = (tries + "; " if tries else "") + "; ".join(kills)
            t = c["tier"]
            p = {"F1": 1, "C1": 1, "F2": 2, "C2": 2}.get(t[:2], "--")
            scope = t.startswith("F1")
            md.append("| %d | %d | %s | (%d,%d) | %s | %s | %s | %s | %s | %d | %d | %s | %s | %s | %s |" % (
                h, i, label, c["nv"], c["ne"], "--" if planar is None else planar, "--" if vw is None else vw, t, p,
                "yes" if scope else "no", c["weight_bound"], c["A4_bound"], c.get("order", "--"),
                c["limits"][-1] if c.get("limits") else "--", tries or "--",
                " ".join("%d%d" % tuple(e) for e in c["edges"])))
            sets = "\\text{--}" if t == "--" else "\\mathrm{%s}" % t[0] + ("^{(%s)}" % t.split("w")[1] if "w" in t else "")
            tex.append("%d&%s&(%d,%d)&%s&%s&%s&%s&%s&%d&%d" % (
                h, TEX.get(name, label), c["nv"], c["ne"], "\\checkmark" if planar else "", vw, sets,
                "\\text{--}" if p == "--" else p, "\\checkmark" if scope else "", c["weight_bound"], c["A4_bound"]))
    print("\n".join(md))
    print("%%")
    print("\\begin{array}{cl|ccc|cc|c|cc}")
    print("h&C&(|V|,|E|)&\\text{planar}&\\mathrm{vw}&\\text{sets}&p&\\text{Thm}&|E|-2&\\text{A4}\\\\\\hline")
    print("\\\\\n".join(tex))
    print("\\end{array}")


if __name__ == "__main__":
    main()
