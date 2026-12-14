"""values.json: kernel values transcribed from report files, mapped to canonical IDs by isomorphism.

python3 build_values.py            (needs graphs.json; writes values.json; log on stdout)

value kinds
  fixed    : sources = full balanced list (one row per vertex, root last); value = {period label: rational}
  det_sum  : K = sum_t c_t prod_f det(M_f(lambda)); support = vertices with nonzero sources (sum zero);
             M_f columns = stacked blocks, block = {vertex: rational} -> sum_v coeff lambda_v
period labels as htk.bulk_kernels.BulkKernelValue: "1", "pi^k", "z3", "z5", "z3*z3".
"""
import json
import re
import sys
from fractions import Fraction as F
from pathlib import Path

import atlas_lib as A

HERE = Path(__file__).resolve().parent
REPO = A.REPO
GRAPHS = json.loads((HERE / "graphs.json").read_text())
CERT2ID = {tuple(map(tuple, g["edges"])): g["id"] for g in GRAPHS["graphs"]}
BOUND = {int(k[1:]): v for k, v in GRAPHS["bounds"].items()}

HTK_NORM = ("htk K_Gamma(lambda;0), code/htk/CONVENTIONS.md §2: Graph(nv, edges) with the listed edge order "
            "and orientation, root = nv-1, full balanced vertex sources")


def rel(path):
    return str(Path(path).resolve().relative_to(REPO))


def perm_sign(p):
    p, s, seen = list(p), 1, [False] * len(p)
    for i in range(len(p)):
        if not seen[i]:
            j, L = i, 0
            while not seen[j]:
                seen[j] = True
                j = p[j]
                L += 1
            if L % 2 == 0:
                s = -s
    return s


def locate(D, nv, edges):
    """(id, lab, sign): lab[v] = canonical label of source vertex v; sign = eps with
    K[canonical graph](lambda') = sign * K[source graph](lambda), lambda'_{lab v} = lambda_v,
    eps = sgn(lab)^D sgn(edge permutation)^(D+1) (-1)^(D * #reversed)   (CONVENTIONS.md §2.2)."""
    edges = [tuple(e) for e in edges]
    cert, lab, _ = A.canon(nv, edges)
    gid = CERT2ID.get(cert)
    if gid is None:
        return None, lab, None
    pos = {e: i for i, e in enumerate(cert)}
    order, rev = [], 0
    for a, b in edges:
        x, y = lab[a], lab[b]
        order.append(pos[(min(x, y), max(x, y))])
        rev += x > y
    sign = perm_sign(lab) ** D * perm_sign(order) ** (D + 1) * (-1) ** (D * rev)
    return gid, lab, sign


def q(x):
    return str(F(x))


def period(d):
    return {k: q(v) for k, v in d.items() if F(v) != 0}


ENTRIES, SKIPPED = [], []


def add(family, H, T, nv, edges, prov, normalization, kind, value, sources=None, support=None, extra=None, to_htk=1):
    D = H + T
    gid, lab, sign = locate(D, nv, edges)
    n = len(edges) - nv + 1
    if gid is None:
        SKIPPED.append((family, D, n, "no canonical ID" + (" (beyond bound)" if n > BOUND.get(D, 0) else "")))
        return
    e = dict(id=gid, family=family, H=H, T=T, graph=dict(nv=nv, edges=[list(x) for x in edges]),
             to_canonical=lab, sign_to_canonical=sign, kind=kind)
    if kind == "fixed":
        e["sources"] = [[q(x) for x in row] for row in sources]
    else:
        e["support"] = support
    e["value"] = value
    e["normalization"] = normalization
    e["to_htk"] = to_htk
    e["provenance"] = prov
    if extra:
        e.update(extra)
    ENTRIES.append(e)


def bracket(i, j):
    """det(lambda_i, lambda_j) as a det_sum factor (H = 2)."""
    return [[{str(i): "1"}], [{str(j): "1"}]]


def lin(d):
    return {str(k): q(v) for k, v in d.items() if v}


# ---------------------------------------------------------------------- 1. polygons, n = 1, T = 0

def polygons():
    path = REPO / "explore/taxonomy/one-loop/REPORT.md"
    text = path.read_text().splitlines()
    ln = next(i for i, L in enumerate(text, 1) if "K=\\int_{\\Sigma t=1}D=(-1)^H\\Delta/H!" in L)
    from math import factorial
    for H in range(2, 7):
        g = __import__("htk.graph", fromlist=["polygon"]).polygon(H + 1)
        c = F((-1) ** H, factorial(H))
        add("polygon", H, 0, g.nv, g.edges,
            dict(file=rel(path), lines="%d-%d" % (ln - 6, ln + 3), section="§1 Polygon kernel at (H,0)",
                 status="[drv; chk polygon.log]", source_form="K = (-1)^H Delta/H!, Delta = det(lambda_0..lambda_{H-1})"),
            "htk.polygon(H+1): edges e_j = (j, j+1 mod H+1), root H; " + HTK_NORM,
            "det_sum", [dict(coeff={"1": q(c)}, factors=[[[{str(v): "1"}] for v in range(H)]])],
            support=list(range(H + 1)))


# ---------------------------------------------------------------------- 2. two-loop thetas, Paper II tab:theta

def thetas():
    from htk.graph import theta
    path = REPO / "papers/II_supercharges/sec2_setup.tex"
    lines = path.read_text().splitlines()
    t1 = next(i for i, L in enumerate(lines, 1) if L.startswith("$T=1$, $H$"))
    t0 = next(i for i, L in enumerate(lines, 1) if L.startswith("$T=0$, $H$"))
    rowre = re.compile(r"^(\d) & (.*) & \$([-+,]+)\$\\\\")
    pairre = re.compile(r"\$\((\d)(\d)(\d)\)\$: \$(?:\\frac(\d+)\{?(\d+)\}?|(\d+))\$")
    rows = []
    for i, L in enumerate(lines, 1):
        m = rowre.match(L)
        if not m or i < t1:
            continue
        T = 1 if t1 < i < t0 else 0
        H = int(m.group(1))
        signs = [1 if s == "+" else -1 for s in m.group(3).split(",")]
        pairs = pairre.findall(m.group(2))
        assert len(pairs) == len(signs), L
        for (p, qq, r, num, den, whole), s in zip(pairs, signs):
            c = F(int(whole)) if whole else F(int(num), int(den))
            rows.append((T, H, (int(p), int(qq), int(r)), c, s, i))
    thm = next(i for i, L in enumerate(lines, 1) if "label{thm:theta-closed}" in L)
    for T, H, (p, qq, r), c, s, ln in rows:
        D = H + T
        if D < 2:
            continue
        if T == 1:
            sf = (-1) ** (-(-H // 2) + (H + 1) * (qq + 1))
            assert sf == s, ("tab:theta sign vs s formula", H, p, qq, r)
        g, interior = theta(p, qq, r)
        N, Np = 0, g.nv - 1
        A_, B_, C_ = interior
        cols = []
        if T == 1:
            cols = [[{str(v): "1"}, {}] for v in A_] + [[{str(v): "1"}, {str(v): "1"}] for v in B_] + \
                   [[{}, {str(v): "1"}] for v in C_]
            coeff = {"pi^1": q(s * c)}
            form = "K_htk = s c_1 pi D_theta, D_theta = det[[Lambda_A, Lambda_B, 0], [0, Lambda_B, Lambda_C]], c_1 = %s, s = %+d" % (c, s)
        else:
            mu = {N: F(1)}
            for P, nP in zip((A_, B_, C_), (p, qq, r)):
                for k, v in enumerate(P, 1):
                    mu[v] = F(nP - k, nP)
            Lbar = lin(mu)
            cols = [[Lbar, {}], [{}, Lbar]] + [[{str(v): "1"}, {}] for v in A_] + \
                   [[{str(v): "1"}, {str(v): "1"}] for v in B_] + [[{}, {str(v): "1"}] for v in C_]
            coeff = {"1": q(s * c)}
            form = ("K_htk = sgn c_0 Q(Lbar), Q(v) = det[[v, 0, Lambda_A, Lambda_B, 0], [0, v, 0, Lambda_B, Lambda_C]], "
                    "Lbar = sum mu_v lambda_v, mu_N = 1, mu_N' = 0, mu_{P_k} = (n_P - k)/n_P, c_0 = %s, sgn = %+d" % (c, s))
        assert len(cols) == 2 * H
        add("theta", H, T, g.nv, g.edges,
            dict(file=rel(path), lines="%d-%d, %d" % (thm, thm + 10, ln), section="§2.2 sec:theta, Theorem thm:theta-closed, Table tab:theta",
                 status="untagged (paper; Theorem with proof sketch, certificates cited)", source_form=form),
            "htk.graph.theta(%d,%d,%d): N = 0, N' = root, edge order A, B, C oriented N -> N'; " % (p, qq, r) + HTK_NORM,
            "det_sum", [dict(coeff=coeff, factors=[cols])], support=list(range(g.nv)))


# ---------------------------------------------------------------------- 3. D = 2, n = 3: K4 subdivision (nonSP README)

def nonsp_three_loop():
    path = REPO / "explore/nonSP/README.md"
    lines = path.read_text().splitlines()
    l0 = next(i for i, L in enumerate(lines, 1) if "Use ordered edges $(01,02,03,14,42,13,23)$" in L)
    l1 = next(i for i, L in enumerate(lines, 1) if "-\\frac{71}{12}" in L)
    edges = [(0, 1), (0, 2), (0, 3), (1, 4), (4, 2), (1, 3), (2, 3)]
    Av, Bv, Cv, Dv = {1: 1, 2: -1}, {0: 1, 3: -1}, {0: 1, 3: 1}, {4: 1}
    br = lambda X, Y: [[lin(X)], [lin(Y)]]
    terms = [dict(coeff={"1": q(F(-3, 2304))}, factors=[br(Av, Dv), br(Av, Bv), br(Av, Bv)]),
             dict(coeff={"1": q(F(6, 2304))}, factors=[br(Av, Dv), br(Bv, Cv), br(Bv, Cv)]),
             dict(coeff={"1": q(F(-1, 2304))}, factors=[br(Av, Dv), br(Bv, Dv), br(Bv, Dv)])]
    norm = "ordered edges (01,02,03,14,42,13,23), root 4, 'project orientation' = " + HTK_NORM
    add("nonSP-C2-n3", 2, 0, 5, edges,
        dict(file=rel(path), lines="%d-%d" % (l0, l0 + 5), section="The three-loop graph on C^2", status="untagged",
             replay="explore/nonSP/verify/three_loop_sources.py",
             source_form="K = [AD]/2304 (-3[AB]^2 + 6[BC]^2 - [BD]^2), A = l1-l2, B = l0-l3, C = l0+l3, D = l4"),
        norm, "det_sum", terms, support=[0, 1, 2, 3, 4])
    add("nonSP-C2-n3", 2, 0, 5, edges,
        dict(file=rel(path), lines="%d-%d" % (l1 - 2, l1), section="The three-loop graph on C^2 (fixture, insertion 1)",
             status="untagged", replay="explore/nonSP/verify/three_loop_current.py"),
        norm, "fixed", {"1": q(F(-71, 12))}, sources=[[1, 2], [2, -1], [-1, 3], [-3, -4], [1, 0]])


# ---------------------------------------------------------------------- 4. D = 2, n = 4: thirteen kernels

def full_ward():
    path = REPO / "explore/nonSP/verify/full_ward/polynomials.json"
    readme = REPO / "explore/nonSP/verify/full_ward/README.md"
    data = json.loads(path.read_text())
    pairs = data["pairs"]
    labels = ("1", "z3", "z5")
    for idx, (edges, rows) in enumerate(zip(data["edges"], data["coefficients"])):
        terms = []
        for seed_index, triple in rows.items():
            seed = data["seeds"][int(seed_index)]
            terms.append(dict(coeff=period(dict(zip(labels, triple))),
                              factors=[bracket(*pairs[k]) for k in seed]))
        add("full_ward-C2-n4", 2, 0, 6, edges,
            dict(file=rel(path), lines="coefficients[%d], edges[%d]" % (idx, idx), section=rel(readme) + " l.3",
                 status="untagged", replay="explore/nonSP/verify/full_ward/polynomials.py"),
            "catalog graph %d (htk.catalog.tight_graphs(2,4)), lambda_5 eliminated, brackets [ij] = det(lambda_i, lambda_j), "
            "triples multiply 1, zeta(3), zeta(5); " % idx + HTK_NORM,
            "det_sum", terms, support=list(range(6)))
    cat = REPO / "explore/nonSP/verify/prism_forcer/catalogue.json"
    catr = REPO / "explore/nonSP/verify/prism_forcer/README.md"
    ln = next(i for i, L in enumerate(catr.read_text().splitlines(), 1) if "catalogue.json" in L)
    d = json.loads(cat.read_text())
    for idx, g in enumerate(d["graphs"]):
        add("catalogue-C2-n4", 2, 0, 6, g["edges"],
            dict(file=rel(cat), lines="graphs[%d]" % idx, section=rel(catr) + " l.%d" % ln, status="untagged",
                 replay="explore/nonSP/verify/prism_forcer/catalogue.py"),
            "catalog graph %d, coefficient triple multiplies 1, zeta(3), zeta(5); " % idx + HTK_NORM,
            "fixed", period(dict(zip(labels, g["coefficients"]))), sources=d["source"])


def nonsp_c2_tables():
    path = REPO / "explore/nonSP/results_nonSP_C2.json"
    readme = REPO / "explore/nonSP/README.md"
    ln = next(i for i, L in enumerate(readme.read_text().splitlines(), 1) if "results_nonSP_C2.json" in L)
    d = json.loads(path.read_text())
    pr = d["prism_4src"]
    terms = []
    for key, (rat, z3) in pr["table"].items():
        i, j, k = map(int, key[2:])
        fac = [bracket(0, 1)] * i + [bracket(0, 2)] * j + [bracket(1, 2)] * k
        c = period({"1": rat, "z3": z3})
        if c:
            terms.append(dict(coeff=c, factors=fac))
    add("nonSP-C2-prism", 2, 0, 6, pr["edges"],
        dict(file=rel(path), lines="prism_4src", section=rel(readme) + " l.%d" % ln, status="untagged",
             replay="explore/nonSP/verify/prism_series.py",
             source_form="K = sum c_ijk <l0,l1>^i <l0,l2>^j <l1,l2>^k; (rational, zeta3) pairs; lam3 = -(lam0+lam1+lam2), lam4 = lam5 = 0"),
        d["convention"], "det_sum", terms, support=[0, 1, 2, 3])
    terms = [dict(coeff={"1": q(F(1, 34560))}, factors=[bracket(0, 1)] * 4)]
    add("nonSP-C2-prism", 2, 0, 6, pr["edges"],
        dict(file=rel(path), lines="prism_3src", section=rel(readme) + " l.%d" % ln, status="untagged",
             source_form="K = 1/34560 <l0,l1>^4, lam2 = -(lam0+lam1), other sources zero"),
        d["convention"], "det_sum", terms, support=[0, 1, 2])
    c2 = d["C2_n3_nonSP"]
    # K = -(p^3 + p^2 q - 3 p^2 s - 5 p q^2 - 12 p q s - 3 p s^2)/576, p=<l3,l0>, q=<l3,l2>, s=<l0,l2>
    P, Q, S = bracket(3, 0), bracket(3, 2), bracket(0, 2)
    poly = [(1, [P, P, P]), (1, [P, P, Q]), (-3, [P, P, S]), (-5, [P, Q, Q]), (-12, [P, Q, S]), (-3, [P, S, S])]
    terms = [dict(coeff={"1": q(F(-c, 576))}, factors=f) for c, f in poly]
    add("nonSP-C2-n3", 2, 0, 5, c2["edges"],
        dict(file=rel(path), lines="C2_n3_nonSP[3;0,2,4]", section="results_nonSP_C2.json", status="untagged",
             source_form=c2["[3;0,2,4]"]["K"] + "; lam1 = 0"),
        d["convention"], "det_sum", terms, support=[0, 2, 3, 4])


# ---------------------------------------------------------------------- 5. D = 3, n = 3: K4 subdivisions

def nonsp_c3():
    path = REPO / "explore/nonSP/results_nonSP_C3.json"
    readme = REPO / "explore/nonSP/README.md"
    ln = next(i for i, L in enumerate(readme.read_text().splitlines(), 1) if "source assignment in [graphs.py]" in L)
    d = json.loads(path.read_text())
    for name, g in d["graphs"].items():
        edges = g["edges"]
        nv = 1 + max(max(e) for e in edges)
        deg = [0] * nv
        for a, b in edges:
            deg[a] += 1
            deg[b] += 1
        dv = [v for v in range(nv) if deg[v] == 2]
        assert len(dv) == 4
        vals = {(x["c_rational_part"], x["c_zeta3_part"]) for x in g["exact"]}
        assert len(vals) == 1, name
        rat, z3 = vals.pop()
        src = [[0, 0, 0] for _ in range(nv)]
        src[dv[0]], src[dv[1]], src[dv[2]], src[dv[3]] = [1, 0, 0], [0, 1, 0], [0, 0, 1], [-1, -1, -1]
        add("nonSP-C3-n3", 3, 0, nv, edges,
            dict(file=rel(path), lines="graphs[%s].exact[*].c_rational_part, c_zeta3_part" % name,
                 section=rel(readme) + " l.%d-%d" % (ln, ln + 7), status="untagged",
                 replay="explore/nonSP/verify/graph_k4_series.py",
                 source_form="K(lambda;0) = c Delta^3, Delta = det(lambda_d1, lambda_d2, lambda_d3) = 1"),
            d["convention"], "fixed", period({"1": rat, "z3": z3}), sources=src, extra=dict(name=name))


# ---------------------------------------------------------------------- 6. D = 2, n = 5: product-forest census

def forest_census():
    path = REPO / "explore/circuit-general/five-loop-forest-census/certificate.json"
    d = json.loads(path.read_text())
    for r in d["records"]:
        add("forest-census-C2-n5", 2, 0, len(r["full_balanced_sources"]), r["edges"],
            dict(file=rel(path), lines="records[%d].bare" % r["index"],
                 section="explore/circuit-general/five-loop-forest-census/README.md", status="[chk] (PLAN.md l.206)",
                 replay="explore/circuit-general/five-loop-forest-census/run_checks.py"),
            d["normalization"] + "; marked (A,B) = %s" % (r["marked"],), "fixed", period(r["bare"]),
            sources=r["full_balanced_sources"], extra=dict(marked=r["marked"]))


# ---------------------------------------------------------------------- 7. D = 3, n = 5

def five_loop_d3():
    tw = REPO / "explore/circuit-general/fiveloop/d3_sp_twistor.jsonl"
    b3 = REPO / "explore/circuit-general/fiveloop/d3_sp_bulk3.jsonl"
    kj = REPO / "explore/circuit-general/five-loop-twistor-sp/kernels.json"
    rep = REPO / "explore/circuit-general/fiveloop/REPORT.md"
    ln = next(i for i, L in enumerate(rep.read_text().splitlines(), 1) if "**SP graphs** (`htk.kernel_exact`" in L)
    kern = {(k["set"], k["index"]): k["K"] for k in json.loads(kj.read_text())}
    for path, setname in ((tw, None), (b3, "bulk3")):
        for i, L in enumerate(path.read_text().splitlines(), 1):
            r = json.loads(L)
            src = [list(x) for x in r["sources"]]
            src.append([-sum(row[a] for row in src) for a in range(3)])
            K = r.get("K")
            prov = dict(file=rel(path), lines="%d" % i, section=rel(rep) + " l.%d" % ln, status="[chk] (fiveloop/REPORT.md l.%d)" % ln)
            if setname is None:
                K2 = kern.get((r["set"], r["idx"]))
                if K is None or not re.fullmatch(r"-?\d+(/\d+)?", str(K)):
                    K = K2
                    prov = dict(file=rel(kj), lines="index %d" % r["idx"],
                                section="explore/circuit-general/five-loop-twistor-sp/README.md; graph and sources: %s l.%d" % (rel(path), i),
                                status="untagged (README); PLAN.md/README.md l.88")
                else:
                    assert K2 is None or F(K2) == F(K), (r["set"], r["idx"])
            if K is None or not re.fullmatch(r"-?\d+(/\d+)?", str(K)):
                SKIPPED.append(("five-loop d3_sp", 3, 5, "no value at %s l.%d" % (rel(path), i)))
                continue
            add("twistor-sp-C3-n5" if setname is None else "bulk3-sp-C3-n5", 3, 0, r["nv"], r["edges"], prov,
                "H=3, T=0, root = 11, sources rows 0..10 as stored, root = -sum; " + HTK_NORM,
                "fixed", period({"1": K}), sources=src, extra=dict(source_index="%s %d" % (r["set"], r["idx"])))
    cert = REPO / "explore/circuit-general/five-loop-completion/certificate.json"
    d = json.loads(cert.read_text())
    for r in d["all_complete_bare_kernels"]:
        s = r["source_vertices"]
        det = [[{str(v): "1"}] for v in s[:3]]
        add("bulk3-completion-C3-n5", 3, 0, 12, r["ordered_oriented_edges"],
            dict(file=rel(cert), lines="all_complete_bare_kernels[index=%d]" % r["index"],
                 section="explore/circuit-general/five-loop-completion/README.md", status="[chk] (PLAN.md l.44)",
                 replay="explore/circuit-general/five-loop-completion/verify.py",
                 source_form=d["bare_reconstruction"] + "; " + d["source_scope"]),
            "H=3, T=0; " + HTK_NORM + "; core %s" % r["core"],
            "det_sum", [dict(coeff=period(r["bare_coefficient"]), factors=[det] * 5)] if period(r["bare_coefficient"]) else [],
            support=s, extra=dict(source_index="bulk3 %d" % r["index"]))


# ---------------------------------------------------------------------- 8. D = 3, n = 3, 4: atlas e3 logs

def atlas_e3():
    """explore/circuit-general/atlas/e3_*.log: graphs and sources regenerated with the generating code
    (atlas.set_bulk3 / set_twistor, from_networkx(G, root=O), seeded sources of e3_open_kernels.sources)."""
    import ast
    import random
    adir = REPO / "explore/circuit-general/atlas"
    sys.path.insert(0, str(adir))
    import atlas as AT  # explore/circuit-general/atlas/atlas.py (read only)
    import networkx as nx
    from htk import catalog
    from htk.graph import from_networkx
    rep = adir / "REPORT.md"
    rl = rep.read_text().splitlines()
    keys = {"twistor3": "twistor BF $Q_3$, $D=3$: 23/23", "bulk3(3,4)": "bulk3$(3,4)$, hCS / KS",
            "twistor4": "twistor BF $Q_4$ non-SP: 85/85"}
    line_of = {k: next(i for i, L in enumerate(rl, 1) if v in L) for k, v in keys.items()}

    def sources(Gh, lab, S0, root, seed, H):
        rng = random.Random(seed)
        lam = {lab[v]: [rng.randint(-3, 3) for _ in range(H)] for v in S0 if v != root}
        full = [lam.get(v, [0] * H) for v in range(Gh.nv - 1)]
        full.append([-sum(r[i] for r in full) for i in range(H)])
        return full

    pat = re.compile(r"^(twistor3|twistor4|bulk3\(3,4\)) #(\d+) SP=(True|False) fastker K = (.*?) \((\d+)s\)")
    tw3, tw4 = AT.set_twistor(3), AT.set_twistor(4)
    b3 = []
    for it in AT.set_bulk3(3, 4):
        G = it[0]
        S0 = [v for v in G if G.degree(v) == 2]
        b3.append((G, S0[-1], S0))
    jobs = [("twistor3", [it for k in ("tree", "unicyclic") for it in tw3[k]], ["e3_twistor3.log"], "set_twistor(3)"),
            ("bulk3(3,4)", b3, ["e3_bulk3_s0.log", "e3_bulk3_s1.log"], "set_bulk3(3,4)"),
            ("twistor4", [it for k in ("tree", "unicyclic") for it in tw4[k]], ["e3_twistor4_s0.log", "e3_twistor4_s1.log"], "set_twistor(4)")]
    fams = {"twistor3": "atlas-e3-twistor3-C3-n3", "twistor4": "atlas-e3-twistor4-C3-n4", "bulk3(3,4)": "atlas-e3-bulk3-C3-n4"}
    for label, items, logs, setname in jobs:
        for logname in logs:
            for i, L in enumerate((adir / logname).read_text().splitlines(), 1):
                m = pat.match(L)
                if not m:
                    continue
                idx, sp, val = int(m.group(2)), m.group(3) == "True", m.group(4)
                G, O, S0 = items[idx]
                assert bool(catalog.is_sp(nx.Graph(G))) == sp, (label, idx)
                if val.startswith("FAILED"):
                    SKIPPED.append(("atlas-e3 " + label, 3, None, "FAILED at %s l.%d" % (logname, i)))
                    continue
                K = ast.literal_eval(val)
                Gh, lab = from_networkx(G, root=O)
                full = sources(Gh, lab, S0, O, 1000 * idx + 7, 3)
                add(fams[label], 3, 0, Gh.nv, Gh.edges,
                    dict(file=rel(adir / logname), lines="%d" % i, section=rel(rep) + " l.%d" % line_of[label],
                         status="[chk] (%s l.%d)" % (rel(rep), line_of[label]),
                         replay="explore/circuit-general/atlas/e3_open_kernels.py",
                         regeneration="atlas.py %s item %d; htk.graph.from_networkx(G, root=O); sources "
                                      "random.Random(1000*%d+7).randint(-3,3) on S0 minus root (e3_open_kernels.sources)"
                                      % (setname, idx, idx)),
                    "H=3, T=0, fastker value (= htk.kernel_exact on SP graphs, same log line); " + HTK_NORM,
                    "fixed", period(K), sources=full, extra=dict(source_index="%s #%d" % (label, idx)))


# ---------------------------------------------------------------------- 9. D = 3, n = 5: six-d-Q3 rooted periods (S2)

def sixd_q3():
    qdir = REPO / "explore/six-d-Q3"
    sys.path.insert(0, str(qdir))
    from rooted_trees import graphs  # explore/six-d-Q3/rooted_trees.py (read only)
    path = qdir / "five_loop_periods.jsonl"
    readme = qdir / "README.md"
    ln = next(i for i, L in enumerate(readme.read_text().splitlines(), 1) if "At five loops all 49 rooted kernel polynomials" in L)
    n = 5
    edges_of = {k: e for k, e in enumerate(graphs(n), 1)}
    for i, L in enumerate(path.read_text().splitlines(), 1):
        r = json.loads(L)
        edges = edges_of[r["number"]]
        nv = 2 * n + 2
        src = [[0, 0, 0] for _ in range(nv)]
        for v, vec in r["momenta"].items():
            src[int(v)] = list(vec)
        src[nv - 1] = [-sum(row[a] for row in src[:nv - 1]) for a in range(3)]
        add("sixdQ3-rooted-C3-n5", 3, 0, nv, edges,
            dict(file=rel(path), lines="%d" % i, section=rel(readme) + " l.%d" % ln, status="untagged",
                 replay="explore/six-d-Q3/rooted_periods.py 5 --jsonl",
                 regeneration="explore/six-d-Q3/rooted_trees.py graphs(5), number %d; Graph(12, edges), root 11 = insertion; "
                              "momenta at listed vertices, others 0, root = -sum" % r["number"]),
            "I^S2 = (-1)^{n(n+1)/2} K_htk (code/htk/conventions.py S2_kernel; CONVENTIONS.md §3), n = 5: K_htk = -I^S2; field value = I^S2",
            "fixed", period({"1": r["value"]}), sources=src, to_htk=(-1) ** (n * (n + 1) // 2),
            extra=dict(source_index="number %d" % r["number"]))


# ---------------------------------------------------------------------- 10. D = 2, n = 6: K5 subdivisions

def k5_six_loop():
    sdir = REPO / "explore/circuit-general/series-fibres"
    core = sdir / "CORE_RESULTS.md"
    ln = next(i for i, L in enumerate(core.read_text().splitlines(), 1) if L.startswith("## 1. The three completed results"))
    for name in ("six_loop_k5.json", "six_loop_k5_triangle.json", "six_loop_k5_three_edge_path.json"):
        d = json.loads((sdir / name).read_text())
        add("K5-C2-n6", 2, 0, d["vertices"], d["original_oriented_edges"],
            dict(file=rel(sdir / name), lines="exact_value", section=rel(core) + " l.%d (§1)" % ln, status="untagged",
                 replay="explore/circuit-general/series-fibres/run_k5_family.py"),
            d["convention"] + "; " + HTK_NORM, "fixed", period(d["exact_value"]), sources=d["full_balanced_sources"],
            extra=dict(source_index=d["name"]))


# ---------------------------------------------------------------------- 11. D = 5, n = 3: 10d-order-three rooted.jsonl

def tend_order_three():
    tdir = REPO / "explore/taxonomy/10d-order-three"
    path = tdir / "rooted.jsonl"
    readme = tdir / "README.md"
    ln = next(i for i, L in enumerate(readme.read_text().splitlines(), 1) if "give 111 scalar kernels altogether" in L)
    code = (tdir / "third_order.py").read_text().splitlines()
    cl = next(i for i, L in enumerate(code, 1) if "assert bare == tuple(Fraction(reference[family, idx]" in L)
    for i, L in enumerate(path.read_text().splitlines(), 1):
        r = json.loads(L)
        add("tenD-order3-C5-n3", 5, 0, len(r["sources"]), r["edges"],
            dict(file=rel(path), lines="%d (field bare = [coefficient of 1, coefficient of z3])" % i,
                 section=rel(readme) + " l.%d" % ln,
                 status="untagged (%s l.%d asserts equality with explore/circuit-general/assembly bare values)"
                        % (rel(tdir / "third_order.py"), cl),
                 replay="explore/taxonomy/10d-order-three/third_order.py"),
            "K_Gamma(lambda; z=0), H=5, T=0, bare (README l.44: repository projective integral); " + HTK_NORM,
            "fixed", period({"1": r["bare"][0], "z3": r["bare"][1]}), sources=r["sources"],
            extra=dict(source_index="%s #%d" % (r["family"], r["index"])))


def main():
    polygons()
    thetas()
    nonsp_three_loop()
    full_ward()
    nonsp_c2_tables()
    nonsp_c3()
    forest_census()
    five_loop_d3()
    atlas_e3()
    sixd_q3()
    k5_six_loop()
    tend_order_three()
    for k, e in enumerate(ENTRIES):
        e["vid"] = "V%04d" % k
    by_id = {}
    for e in ENTRIES:
        by_id.setdefault(e["id"], []).append(e["vid"])
    fam = {}
    for e in ENTRIES:
        fam.setdefault(e["family"], [0, set()])
        fam[e["family"]][0] += 1
        fam[e["family"]][1].add(e["id"])
    with open(HERE / "values.json", "w") as f:
        f.write('{\n"schema": "see README.md",\n')
        f.write('"skipped": ' + json.dumps(SKIPPED) + ",\n")
        f.write('"values": [\n')
        f.write(",\n".join(json.dumps(e, separators=(",", ":")) for e in ENTRIES))
        f.write("\n]}\n")
    for k, (cnt, ids) in fam.items():
        print("%-24s entries %4d  IDs %4d" % (k, cnt, len(ids)))
    print("values.json: %d entries, %d distinct IDs, %d skipped" % (len(ENTRIES), len(by_id), len(SKIPPED)))
    for s in SKIPPED:
        print("  skipped:", s)


if __name__ == "__main__":
    main()
