"""Both nonplanar five-loop cores with their original weights."""

from pathlib import Path
import argparse, json, sys
import networkx as nx
import cube_rank as cr

sections = {
    0: {
        56: 0,
        220: 0,
        336: 0,
        58: 0,
        217: 1,
        59: 0,
        221: 0,
        335: 0,
        60: 6,
        218: 0,
        333: 0,
        61: 0,
        331: 0,
        332: 0,
        62: 0,
        219: 1,
        340: 0,
        65: 0,
        66: 0,
        67: 6,
        68: 6,
        328: 3,
        69: 7,
        338: 2,
        70: 6,
        71: 6,
        327: 3,
        72: 7,
        339: 1,
    },
    2: {
        116: 4,
        161: 8,
        117: 3,
        121: 1,
        169: 1,
        119: 3,
        155: 3,
        168: 3,
        120: 1,
        160: 6,
        167: 6,
        122: 3,
        130: 3,
        170: 3,
        123: 10,
        162: 3,
        124: 9,
        125: 3,
        182: 3,
        127: 3,
        174: 3,
        128: 1,
        159: 0,
        129: 3,
        163: 3,
        181: 3,
        131: 3,
        154: 3,
        171: 3,
        133: 1,
        180: 3,
        134: 1,
        176: 3,
        152: 3,
        178: 3,
        157: 0,
        158: 0,
        165: 0,
        164: 0,
        172: 0,
        166: 0,
        183: 0,
        173: 1,
        175: 3,
        179: 3,
    },
}
counts = {(0, 0): 14, (0, 6): 10, (0, 8): 5, (2, 0): 29, (2, 2): 16}


def verify(path, base, choices, cached):
    jobs = {k: [] for k in choices}
    for g in [0, 2]:
        targets = [j for core, j in choices if g == core]
        if not targets:
            continue
        for info, maps, rules, desc in cr.inputs(path, g, sections[g], targets):
            j = info["j"]
            assert not nx.is_planar(nx.Graph(desc[1]))
            assert not info["weights"][2]
            assert info["pairs"] <= (672 if g == 0 else 736)
            dest = base / str(j) / "stream.bin.zst"
            if not cached:
                cr.reconstruct(dest, info, rules, desc)
            info.update(cr.check(dest, info))
            d = maps[0][info["d"]]
            print(
                g, j, d, info["negative"], info["positive"], file=sys.stderr, flush=True
            )
            jobs[g, d].append((info, maps))
    ans = {}
    for g, d in choices:
        rows = jobs[g, d]
        assert len(rows) == counts[g, d]
        rec = cr.merge(rows, base, base / f"np-{g}-{d}.zst", d)
        ans[f"{g}:{d}"] = dict(
            denominator=cr.norm * cr.velocity,
            placements=[v for v, m in rows],
            merged=rec,
        )
    return ans


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("fold", type=Path)
    p.add_argument("base", type=Path)
    p.add_argument("--cached", action="store_true")
    p.add_argument("--only", nargs=2, type=int)
    a = p.parse_args()
    targets = [tuple(a.only)] if a.only else list(counts)
    print(json.dumps(verify(a.fold, a.base, targets, a.cached), indent=2))
