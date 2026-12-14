"""Merge the full 52-disk subtotal on six unlabelled networks."""

import argparse, json, subprocess
from collections import defaultdict
from hashlib import sha256
from itertools import permutations
from pathlib import Path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent


def rows(graphs):
    d = defaultdict(dict)
    for k in sorted(graphs):
        E = graphs[k]
        key, p = min(
            (tuple(sorted(tuple(sorted((p[a], p[b]))) for a, b in E)), p)
            for p in permutations(range(6))
        )
        d[key][k] = [p, [key.index(tuple(sorted((p[a], p[b])))) for a, b in E]]
    return [dict(H=key, charts=d[key]) for key in sorted(d, key=lambda k: (len(k), k))]


def classes():
    import atlas, atlas_negative as neg

    r = rows({k: atlas.columns(k) for k in atlas.disks() + neg.disks()})
    assert [len(x["charts"]) for x in r] == [12, 1, 12, 6, 15, 6]
    return r


def cuts():
    import atlas, atlas_cuts as sep

    r = rows({k: atlas.columns(k) for k in sep.disks()})
    assert [len(x["charts"]) for x in r] == [1, 2, 6, 1, 8, 3, 3, 8, 2, 9, 2]
    return r


def build(root):
    exe = root / "total"
    subprocess.run(
        ["g++", "-std=c++17", "-O3", str(here / "mesh_total.cpp"), "-o", str(exe)],
        check=True,
    )
    return exe


def transport(root, base, j, G, meta):
    H, charts = G["H"], G["charts"]
    config = [len(H), len(charts), *(x for e in H for x in e)]
    labels = sorted(map(int, charts))
    for k in labels:
        v, e = charts[k]
        assert sorted(v) == list(range(6)) and sorted(e) == list(range(len(H)))
        config.extend([meta[k]["factorial_terms"], *v, *e])
    tmp = base / f"{j}.bin.tmp"
    cfg = base / f"{j}.cfg"
    cfg.write_text(" ".join(map(str, config)))
    log = base / f"{j}.log"
    with tmp.open("wb") as stream, log.open("wb") as err:
        with subprocess.Popen(
            ["zstd", "-q", "-T1", "-4c"], stdin=subprocess.PIPE, stdout=stream
        ) as writer, subprocess.Popen(
            [str(base / "total"), str(cfg)],
            stdin=subprocess.PIPE,
            stdout=writer.stdin,
            stderr=err,
        ) as calc:
            for k in labels:
                digest = sha256()
                with subprocess.Popen(
                    ["zstd", "-qdc", str(root / f"{k}.bin.zst")], stdout=subprocess.PIPE
                ) as proc:
                    while data := proc.stdout.read(1 << 20):
                        digest.update(data)
                        calc.stdin.write(data)
                    assert proc.wait() == 0 and digest.hexdigest() == meta[k]["sha256"]
            calc.stdin.close()
            assert calc.wait() == 0
            writer.stdin.close()
            assert writer.wait() == 0
    digest = sha256()
    with subprocess.Popen(["zstd", "-qdc", str(tmp)], stdout=subprocess.PIPE) as proc:
        while data := proc.stdout.read(1 << 20):
            digest.update(data)
        assert proc.wait() == 0
    totals = log.read_text().splitlines()[-1].split()
    assert totals[0] == "total"
    p, n, pw, nw = map(int, totals[1:])
    assert pw - nw == sum(meta[k]["unit_value"] for k in labels)
    out = dict(
        disks=labels,
        edges=H,
        positive=p,
        negative=n,
        positive_weight=pw,
        negative_weight=nw,
        sha256=digest.hexdigest(),
    )
    tmp.replace(base / f"{j}.bin.zst")
    return out


def verify(path, base, only=None, separated=False):
    import atlas

    meta = {
        int(k): v
        for stem in (["atlas_cuts"] if separated else ["atlas", "atlas_negative"])
        for k, v in atlas.records(stem)["disks"].items()
    }
    base.mkdir(parents=True, exist_ok=True)
    build(base)
    return {
        str(j): transport(path, base, j, g, meta)
        for j, g in enumerate(cuts() if separated else classes())
        if only is None or j in only
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("path", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--only", nargs="+", type=int)
    p.add_argument("--cuts", action="store_true")
    x = p.parse_args()
    print(json.dumps(verify(x.path, x.out, x.only, x.cuts), indent=2))
