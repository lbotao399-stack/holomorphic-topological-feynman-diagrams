"""Compare E_3(k=0) with H(Q_0(k)) per (theory, Jw, flavour sector) from runs/*.json.
status: '=' E_3 = H(Q_0(k)) and no d_4 room (so E_inf = E_3 = H(Q_0(k)));
        '=?' equal but d_4 room exists; 'd4' unequal, d_4 room exists and the difference is
        compatible with d_4 (equal Euler characteristic, d_4 ranks solvable >= 0); 'X' unequal, no room
        for any d_{2m}, m >= 2 (E_inf = E_3 != H(Q_0(k))).
Usage: python3 summarize.py [theory ...] > summary.log ; writes summary.json"""
import json, glob, os, sys, re

HERE = os.path.dirname(os.path.abspath(__file__))
want = sys.argv[1:]
rows = []
for path in sorted(glob.glob(os.path.join(HERE, "runs", "*.json"))):
    d = json.load(open(path))
    if "theory" not in d or "k0" not in d or not isinstance(d.get("level"), dict) or (want and d["theory"] not in want):
        continue
    if os.path.basename(path).startswith("GL2F_24_") and "merged" not in path:
        continue
    for tag, lev in d.get("level", {}).items():
        for f, r in d["k0"].items():
            if not r["H_R"]:
                continue
            ff = f if f in lev["H_R"] or not d.get("weyl_split", "," in f) else f
            hk = lev["H_R"].get(f)
            if hk is None:   # Weyl-split runs: flavour key carries the Weyl sign as last entry
                t = eval(f)
                hk = lev["H_R"].get(str(t[:-1]) if len(t) > 2 else "(%d,)" % t[0], {}) if t[-1] == 1 else {}
            e3 = r["E3_R"]
            Rs = sorted({int(x) for x in list(hk) + list(e3) + list(r["H_R"])})
            vec = lambda D: [D.get(str(R), 0) for R in Rs]
            E = {tuple(map(int, k.split(","))): v for k, v in r["E3"].items()}
            # possible d_{2m}, m>=2 : (Rw,af) -> (Rw+4, af-2m)
            room = [(a, b) for a in E for b in E if b[0] == a[0] + 4 and a[1] - b[1] >= 4 and (a[1] - b[1]) % 2 == 0]
            diff = [x - y for x, y in zip(vec(e3), vec(hk))]
            if not any(diff):
                st = "=?" if room else "="
            elif not room or any(x < 0 for x in diff):
                st = "X"
            else:
                # higher differentials R -> R+1 : need t_R >= 0 with diff_R = t_{R-1} + t_R
                t, ok = 0, True
                for n, x in enumerate(diff):
                    t = x - t
                    if t < 0: ok = False
                    R = Rs[n] * 4      # rank of all d_{2m>=2} from R to R+1 is bounded by sum of min(dims) over room pairs
                    bound = sum(min(E[a], E[b]) for a, b in room if a[0] == R)
                    if t > bound: ok = False
                ok = ok and t == 0
                st = "d4" if ok else "X"
            rows.append({"theory": d["theory"], "Jw": d["Jw"], "flav": f, "level": tag,
                         "R": Rs, "H0": vec(r["H_R"]), "E3": vec(e3), "Hk": vec(hk),
                         "d2": r["d2"], "room": ["%d,%d->%d,%d" % (a + b) for a, b in room], "status": st,
                         "exact": 0 in d["primes"]})
rows.sort(key=lambda x: (x["theory"], x["level"], x["Jw"], x["flav"]))
for x in rows:
    if x["H0"] == x["Hk"] and not x["d2"]:
        continue   # H(Q_0(0)) = H(Q_0(k)) and no lift: uninformative
    print("%-9s Jw=%2d %-12s %-10s R=%s H0=%s E3=%s Hk=%s d2=%s room=%s  [%s]%s" % (
        x["theory"], x["Jw"], x["flav"], x["level"], x["R"], x["H0"], x["E3"], x["Hk"], x["d2"],
        x["room"], x["status"], " exact" if x["exact"] else " mod p"))
json.dump(rows, open(os.path.join(HERE, "summary.json"), "w"), indent=1)
