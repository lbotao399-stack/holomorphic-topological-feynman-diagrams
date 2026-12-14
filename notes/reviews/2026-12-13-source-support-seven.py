"""A real Euler check with six additional convergent calibrations at seven loops."""

from collections import Counter
from contextlib import redirect_stdout
from math import factorial
from pathlib import Path
import json
import os
import runpy
import sys

from flint import fmpq as Q

here = Path(__file__).resolve().parent
base = here.parents[1] / "explore/circuit-general"
os.environ["SV_WMAX"] = "9"
inverted = runpy.run_path(str(here / "2026-12-13-source-support-six.py"))["inverted"]
import euler
from ordinary_words import labels

# (ladder label, triangle exponent, two log exponents, first denominator exponent)
# The second denominator exponent is always one.
probes = [
    ("KK", 0, 0, 0, 0),
    ("K", 0, 1, 1, 1),
    ("K", 1, 0, 1, 0),
    ("K", 1, 0, 1, 1),
    ("K", 1, 1, 0, 0),
    ("G", 0, 1, 0, 1),
]


def probe(tag, n, i, j, m):
    odd = (n + tag.count("K")) % 2
    rows = [[-m, -1, -m, -1, -odd, n, i, j, tag, "1"]]
    parts = Counter()
    for a, b, s in [(-1, 0, 1), (0, -1, -1)]:
        for c, d, t in [(-1, 0, 1), (0, -1, -1)]:
            if not m and (a or c):
                continue
            if odd and a == c:
                continue
            for key, v in labels(a, b, c, d, n, i, j, tag).items():
                parts[key] += v * (s if odd else s * t)
    return rows, {key: str(v) for key, v in parts.items() if v}


def run(path):
    original = next(
        row
        for row in json.loads((base / "source-support/ladder.json").read_bytes())
        if row["n"] == 7
    )
    rows = json.loads(Path(path).read_bytes())
    assert euler.digest(sorted(rows)) == original["plane_sha256"]
    endpoint = Counter()
    scale = Q(factorial(5) ** 6 * factorial(6) ** 2, 18)
    for u, v, sign in [(7, 8, 1), (8, 7, 1), (8, 8, -1)]:
        for (a, b), c in inverted(u, v, d=6, q=9).items():
            assert c > 0
            endpoint[a, b, 6, 1, 1] += sign * c * scale
    assert [[list(k), str(v)] for k, v in sorted(endpoint.items()) if v] == original[
        "endpoint"
    ]
    with redirect_stdout(sys.stderr):
        bank, originals, _ = euler.calibrate()
    controls = []
    for num, args in enumerate(probes):
        form, value = probe(*args)
        controls.append(dict(row=form[0], value=value))
        for power, r in euler.equations(form).items():
            label = f"extra.{num+1}.{power}"
            originals[label] = r
            bank.insert(label, r, {} if power < 0 else value)
    assert len(bank.rows) == 131
    result = euler.evaluate(rows, bank, originals)
    assert result["channels"] == original["channels"]
    return dict(
        endpoint=len(endpoint), controls=controls, rank=len(bank.rows), terminal=result
    )


if __name__ == "__main__":
    print(json.dumps(run(sys.argv[1]), indent=1, sort_keys=True))
