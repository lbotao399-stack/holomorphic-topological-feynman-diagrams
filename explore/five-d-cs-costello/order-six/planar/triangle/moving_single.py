"""Interpolate the 234 homogeneous numerators after one integration."""

import json
from pathlib import Path
import tri
import moving_sign as ms


def sample(T, n, p, i):
    c = ms.coefficients([ms.beta(T, ms.add(n, p, s), i) for s in range(1, 54)])
    return c


def run():
    root = Path(__file__).resolve().parent
    diskmap = json.loads((root.parents[1] / "cartan/disk_map.json").read_text())[
        "classes"
    ]
    inputs = json.loads((root / "moving_sign_inputs.json").read_text())["centroid"]
    checks = json.loads((root / "moving_sign.json").read_text())["centroid"]
    V = tri.tri(6)
    out = {}
    for j, (n, p) in inputs.items():
        T = V[diskmap[j]["disks"][0]]
        c = [sample(T, n, p, i) for i in range(18)]
        assert (
            ms.digest([[w[k] for w in c] for k in [0, 52]])
            == checks[j]["beta_sign_numerators"]
        )
        out[j] = dict(brackets=[ms.bracket(z) for z in c], coefficients=ms.digest(c))
    assert len(out) == 13
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
