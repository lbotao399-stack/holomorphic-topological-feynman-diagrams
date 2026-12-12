"""Independent exact ledger and complete K3,4 archive audit at b43f9f8.

This checks the pinned score arithmetic, recorded input hashes, and all eight
original polynomial current equations without importing the current assembler.
It does not recompute the scalar integrations or assign a new research score.
"""

from collections import defaultdict
from fractions import Fraction
import argparse
import hashlib
import json
from math import comb, prod
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[2]
PIN = "b43f9f899523fc2b2935c645619a8fcd8eaf8b56"
BASE = "5fac5689a79f0b52b2b4accd1301d22e9b6ac9ef"
HERE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256((ROOT / path).read_bytes()).hexdigest()


def rows(commit):
    contents = subprocess.check_output(
        ["git", "show", commit + ":SCORE.md"], cwd=ROOT, text=True
    )
    result = {}
    for line in contents.splitlines():
        if re.match(r"^\| [A-D][1-6] \|", line):
            cells = line.split(" | ")
            key = cells[0][2:]
            result[key] = {
                "item": cells[1],
                "maximum": Fraction(cells[2]),
                "score": Fraction(re.match(r"[0-9.]+", cells[3]).group()),
                "gate": cells[-1].rstrip(" |"),
            }
    assert len(result) == 18
    assert sum(row["maximum"] for row in result.values()) == 100
    return result


def polynomial(records, degree):
    result = {}
    for exponents, channel, coefficient in records:
        exponents = tuple(exponents)
        assert len(exponents) == 7 and sum(exponents) == degree
        assert min(exponents) >= 0
        assert channel in ("sqrtpi^6", "sqrtpi^10")
        key = exponents, channel
        assert key not in result
        value = Fraction(coefficient)
        assert value
        result[key] = value
    return result


def compute():
    old, current = rows(BASE), rows(PIN)
    ledger = []
    for key, row in current.items():
        assert row["item"] == old[key]["item"]
        assert row["maximum"] == old[key]["maximum"]
        ledger.append({
            "id": key,
            "maximum": str(row["maximum"]),
            "base": str(old[key]["score"]),
            "score": str(row["score"]),
            "increment": str(row["score"] - old[key]["score"]),
            "gap": str(row["maximum"] - row["score"]),
            "literal_base_gate_retained": old[key]["gate"] in row["gate"],
        })
    assert sum(row["score"] for row in old.values()) == 88
    assert sum(row["score"] for row in current.values()) == Fraction(743, 8)

    # These are specific earlier complete replay receipts. Hash equality
    # authenticates the files being assessed; it is not a new integration.
    hashes = []
    for filename in (
        "2026-12-11-sixth-order-replay.json",
        "2026-12-09-general-flavour-root-replay.json",
    ):
        receipt = json.loads((HERE / filename).read_text())
        for values in receipt.values():
            if not isinstance(values, dict):
                continue
            for path, expected in values.items():
                if "/" not in path or not isinstance(expected, str):
                    continue
                if not re.fullmatch("[0-9a-f]{64}", expected):
                    continue
                assert sha(path) == expected, path
                hashes.append({"receipt": filename, "path": path, "sha256": expected})
    assert len(hashes) == 26

    path = "explore/circuit-general/subdivided-bipartite/all-first-currents/"
    receipt = json.loads((HERE / "2026-12-11-k34-full-current-root-replay.json").read_text())
    for name, key in (("values.json", "values_sha256"),
                      ("checks.json", "checks_sha256"),
                      ("calculate.py", "source_after_sha256")):
        assert sha(path + name) == receipt[key]
        hashes.append({"receipt": "2026-12-11-k34-full-current-root-replay.json",
                       "path": path + name, "sha256": receipt[key]})
    assert sha(receipt["log_path"]) == receipt["log_sha256"]

    values = json.loads((ROOT / path / "values.json").read_text())
    bare_values = json.loads((ROOT / "explore/circuit-general/subdivided-bipartite/bare.json").read_text())
    expected_edges = [(0,7),(7,3),(0,4),(0,5),(0,6),(1,3),(1,4),
                      (1,5),(1,6),(2,3),(2,4),(2,5),(2,6)]
    assert list(map(tuple, values["edges"])) == expected_edges
    assert values["source_vertices"] == list(range(1, 8))
    bare = polynomial(bare_values["bare_polynomial"], 6)
    currents = [polynomial(row["polynomial"], 7) for row in values["currents"]]
    assert [tuple(row["edge"]) for row in values["currents"]] == expected_edges
    assert sum(map(len, currents)) == 13272
    assert len(bare) == 192

    for vertex in range(8):
        difference = defaultdict(Fraction)
        for edge, current in zip(expected_edges, currents):
            sign = int(edge[0] == vertex) - int(edge[1] == vertex)
            for key, value in current.items():
                difference[key] += sign * value
        # Source zero is minus the sum of all seven independent sources.
        sources = [(vertex - 1, 1)] if vertex else [(j, -1) for j in range(7)]
        for (exponents, channel), value in bare.items():
            for slot, sign in sources:
                shifted = list(exponents)
                shifted[slot] += 1
                difference[tuple(shifted), channel] -= sign * value
        assert not any(difference.values()), ("original vertex", vertex)

    full_source = (1, 2, -1, 2, 1, -1, 1, -5)
    source = full_source[1:]
    evaluations = []
    for edge, current in zip(expected_edges, currents):
        channels = defaultdict(Fraction)
        for (exponents, channel), value in current.items():
            channels[channel] += value * prod(x**e for x, e in zip(source, exponents))
        evaluations.append({"edge": edge, "pi3": str(channels["sqrtpi^6"]),
                            "pi5": str(channels["sqrtpi^10"])})
    assert evaluations[6]["pi3"] == "-161078729243/6129723600"
    assert evaluations[6]["pi5"] == "355119091/133436160"
    return {
        "pinned_commit": PIN, "base_commit": BASE,
        "score": "743/8", "maximum": "100", "gap": "57/8",
        "ledger": ledger, "verified_hashes": hashes,
        "k34_full_vertex_equations": 8,
        "k34_conservation_coefficient_positions": 8 * 2 * comb(13, 6),
        "k34_nonzero_current_coefficients": 13272,
        "k34_historical_values": evaluations,
        "scalar_integrations_recomputed_by_this_script": False,
        "new_score_credit": "0",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    actual = compute()
    target = HERE / "2026-12-12-score-audit.json"
    encoded = json.loads(json.dumps(actual))
    if args.write:
        target.write_text(json.dumps(encoded, indent=2) + "\n")
    else:
        assert json.loads(target.read_text()) == encoded
    print("PASS: exact pinned ledger, 29 input/archive hashes, all eight complete K3,4 vertex equations.")
