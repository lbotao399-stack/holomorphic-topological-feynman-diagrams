"""Verify both normalizations, every deletion and the guarded level-nine table."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from guarded import (E5, FRAMES, HERE, channels, dim, guarded_classes, k5_bridge,
                     lower, scalar_from_completed)

LABELS = ("1", "z3", "z5")
TABLE = HERE.parent / "k5/tables/K5_q9.json"
REPORT = HERE / "guarded_checks.json"
INTERIOR = HERE.parent / "k5-uniform/q9_interior.json"


def encode(value):
    return {k: str(v) for k, v in zip(LABELS, value) if v}


def add(table, alpha, kind, coefficients):
    key = k5_bridge.canonical_powers(tuple(alpha))
    row = [list(key), kind, coefficients]
    if key in table and table[key] != row:
        raise ArithmeticError(f"Scalar period disagreement at {key}.")
    table[key] = row


def reconstruct():
    table, report = {}, {}
    for q in range(5, 10):
        classes = guarded_classes(q)
        counts, scalar_orbits = Counter(), set()
        for beta in classes:
            value, deletions = lower(beta, q, verify_frames=True)
            counts.update(deletions)
            kind = "T2" if any(sum(beta[i] for i in t) == q for t in dim.TRIANGLES6) else "G"
            for frame in FRAMES:
                finite = frame(beta)
                alpha = tuple(q-b for b in finite)
                scalar_orbits.add(k5_bridge.canonical_powers(alpha))
                scalar = scalar_from_completed(finite, q, value)
                if q < 9:
                    if scalar != channels(k5_bridge.k5_period(E5, alpha, q)):
                        raise ArithmeticError(f"Independent upward table disagrees at {q}, {alpha}.")
                else:
                    add(table, alpha, kind, encode(scalar))
        report[str(q)] = dict(completed_orbits=len(classes), labelled_inputs=sum(classes.values()),
                              scalar_orbits=len(scalar_orbits), determinant_terms=sum(counts.values()),
                              terms_by_deleted_edges=dict(sorted(counts.items())),
                              lower_frame_evaluations=6*sum(counts.values()))
        print(f"q={q}: {len(classes)} completed, {len(scalar_orbits)} scalar orbits", flush=True)

    interior = json.loads(INTERIOR.read_bytes())["complete_values"]
    overlap = 0
    for row in interior:
        overlap += tuple(row["alpha"]) in table
        add(table, row["alpha"], row["kind"], encode(channels(
            {k: Fraction(v) for k, v in row["coefficients"].items()})))
    result = dict(core="K5", edges=E5, q=9, coverage="partial",
                  region="guarded completed weights >=2, union the 73 k5-uniform scalar orbits",
                  values=[table[key] for key in sorted(table)])
    report["published_level_nine"] = dict(old_interior=len(interior), overlap=overlap,
                                          new_orbits=len(table)-len(interior), scalar_orbits=len(table))
    return result, report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    table, report = reconstruct()
    content = json.dumps(table, separators=(",", ":"))+"\n"
    report["public_table_sha256"] = sha256(content.encode()).hexdigest()
    # The deletion calculation certifies a subset of the current public table.
    # Its original serialization and fingerprint remain independently reproducible.
    public = json.loads(TABLE.read_bytes())
    if public["edges"] != list(map(list, E5)) or public["q"] != 9 or public["core"] != "K5":
        raise ArithmeticError("Invalid public table header.")
    rows = {tuple(row[0]): row for row in public["values"]}
    if any(rows.get(tuple(row[0])) != row for row in table["values"]):
        raise ArithmeticError("Guarded replay disagrees with the public table.")
    if report["public_table_sha256"] != "215fef2d1fb14a58ac0b7b6f7beac518f407642170bc4341f42aebe244d0d64c":
        raise ArithmeticError("Guarded table fingerprint changed.")
    record = json.dumps(report, indent=2)+"\n"
    if args.write:
        REPORT.write_text(record)
    elif REPORT.read_text() != record:
        raise ArithmeticError(f"Replay differs from {REPORT.name}.")
    print(report["published_level_nine"])


if __name__ == "__main__":
    main()
