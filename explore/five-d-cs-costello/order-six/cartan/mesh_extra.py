"""Merge the 23 negative cuts outside the previously quantified subtotal."""

from pathlib import Path
import argparse
import json

import mesh_total as m


def groups():
    import atlas, atlas_cuts

    negative = json.loads((m.here / "height.json").read_text())["negative"]
    assert len(negative) == len(set(negative)) == 23 and set(negative) <= set(
        atlas_cuts.disks()
    )
    rows = m.rows({i: atlas.columns(i) for i in negative})
    assert [len(r["charts"]) for r in rows] == [4, 2, 6, 2, 8, 1]
    return rows


def verify(path, base):
    import atlas

    meta = {int(k): v for k, v in atlas.records("atlas_cuts")["disks"].items()}
    base.mkdir(exist_ok=True, parents=True)
    m.build(base)
    return {str(j): m.transport(path, base, j, g, meta) for j, g in enumerate(groups())}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("path", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = verify(args.path, args.output)
    assert all(n["positive"] == 0 for n in result.values())
    print(json.dumps(result, indent=2))
