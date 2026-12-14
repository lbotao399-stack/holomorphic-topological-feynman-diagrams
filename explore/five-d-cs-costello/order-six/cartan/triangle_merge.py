"""All 58 marked placements on the third core, separated by distinguished edge."""

from pathlib import Path
import argparse
import sys, json
import cube_rank as cr

sections = {
    143: 3,
    289: 3,
    144: 3,
    255: 3,
    291: 3,
    145: 3,
    290: 3,
    146: 3,
    256: 3,
    196: 1,
    274: 3,
    283: 1,
    197: 3,
    241: 3,
    285: 3,
    198: 1,
    284: 1,
    293: 3,
    199: 1,
    254: 1,
    278: 3,
    200: 3,
    243: 3,
    253: 3,
    201: 1,
    252: 1,
    294: 3,
    202: 1,
    275: 0,
    287: 1,
    203: 3,
    246: 4,
    288: 3,
    204: 1,
    286: 1,
    292: 4,
    230: 6,
    250: 1,
    297: 3,
    231: 3,
    232: 0,
    295: 0,
    233: 0,
    296: 0,
    242: 3,
    248: 3,
    282: 3,
    245: 1,
    300: 3,
    247: 1,
    276: 0,
    280: 1,
    249: 1,
    277: 0,
    281: 1,
    272: 0,
    298: 0,
    299: 0,
}
counts = {9: 4, 0: 9, 2: 4, 4: 14, 3: 27}


def verify(path, base, targets, cached):
    jobs = {k: [] for k in targets}
    for record, maps, rules, desc in cr.inputs(path, 3, sections, targets):
        j = record["j"]
        stream = base / str(j) / "stream.bin.zst"
        if not cached:
            cr.reconstruct(stream, record, rules, desc)
        record.update(cr.check(stream, record))
        i = maps[0][record["d"]]
        print(j, i, record["negative"], record["positive"], file=sys.stderr, flush=True)
        jobs[i].append((record, maps))
    ans = {}
    for i in targets:
        v = jobs[i]
        assert len(v) == counts[i]
        meta = cr.merge(v, base, base / f"merged-{i}.zst", i)
        ans[str(i)] = dict(
            denominator=cr.norm * cr.velocity, placements=[r for r, _ in v], merged=meta
        )
    return ans


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("fold", type=Path)
    p.add_argument("base", type=Path)
    p.add_argument("--cached", action="store_true")
    p.add_argument("--only", nargs="+", type=int, choices=list(counts))
    a = p.parse_args()
    print(
        json.dumps(verify(a.fold, a.base, a.only or list(counts), a.cached), indent=2)
    )
