"""Reconcile the explicit level-36 lift and the five-loop rank theorem with the 93.5 research ledger."""
from fractions import Fraction
from math import factorial
import json
import re

from verify_20261213_ledger import (
    ROOT, REV, digest, read, require, verify_census, verify_physical_terms,
)

LIFT = ROOT / "explore/twisted-holography-N4/finiteN_k2/stable-lift/level36-explicit"
BASE = REV / "2026-12-13-research-score.json"


def verify_lift():
    gram = REV / "2026-12-13-colour-gram.log"
    paths = [LIFT / "verified-coherent.json", LIFT / "pure-seed.json",
             REV / "2026-12-13-colour-words.json", REV / "2026-12-13-colour-vacuum.json",
             REV / "2026-12-13-characters.json"]
    data, seed, words, vacuum, chars = map(read, paths)
    for index in (data["sha256"], vacuum["input_sha256"],
                  {"pure-seed-correction.gz": seed["sha256"],
                   "prefix-inverse.txt": seed["prefix_table_sha256"],
                   "coloured-inverse.txt.gz": chars["source_sha256"]}):
        for name, value in index.items():
            require(digest(LIFT / name) == value, name)
    require(len(data["stored"]) == 10 and data["stored"] == words["stored_sizes"]
            and data["full"] == words["before_stabilizers"]
            and sum(data["stored"]) == words["number_of_signed_records"] == 15211619
            and sum(data["full"]) == 20924487, "Word orbits")
    splits = data["physical_incidences_by_column"]
    deletion = words["deletions_per_endpoint"]
    require(splits == words["physical_splits"] == deletion[1:] + [0]
            and sum(splits) == 127113300 and splits[-1] == data["terminal_splits"] == 0
            and data["endpoint_h_to_x_by_column"] == data["endpoint_h_to_y_by_column"] == deletion
            and deletion == [j * n for j, n in enumerate(data["full"])], "Physical endpoints")
    lines = gram.read_text().splitlines()
    require(lines[0] == "vacuum_convolution 30 10886400" and len(lines) == 11, "Gram base")
    counts = []
    for j, (line, t, c) in enumerate(zip(lines[1:], data["inverse_tables"], chars["columns"], strict=True)):
        key, *numbers = line.split()
        column, classes, size, choices, recoloured = map(int, numbers)
        require(key == "column" and column == t["column"] == c["column"] == j
                and classes == c["marked_classes"] == t["classes"]
                and size == t["multiplicities"] == c["population"] == factorial(9 + j)
                and choices == j * classes and c["word_records"] == data["stored"][j]
                and t["summands"] == c["summands_before_correction"] == size * data["stored"][j],
                f"Permutation coefficients in column {j}")
        counts.append((classes, choices, recoloured))
    require([sum(row) for row in zip(*counts)] == [263433, 2144151, 229019]
            and sum(c["character_identities"] for c in chars["columns"]) == chars["characters"] == 1530,
            "Endpoint and ordinary class checks")
    require(vacuum["determinant_vacuum"] == data["vacuum"] == factorial(18) * factorial(19)
            and vacuum["traceless_odd_top_coefficient"] == -7680
            and vacuum["ordinary_edge_residual_by_source"] == vacuum["ten_inverse_component_residual"] == 0,
            "Normalized primary")
    total = sum(c["summands"] for c in data["inverse_tables"])
    require(total == chars["summands_before_correction"]
            and seed["pure_seed_terms"] == vacuum["integral_seed_weights"] == 633
            and seed["prefix_homotopy_terms"] == 9 * 633 and seed["prefix_table_identities"] == 187
            and seed["stored_correction_terms"] == 118044 and seed["second_column_change"] == 0
            and seed["corrected_endpoint_terms"] == vacuum["ten_inverse_trace_products"] == 7222
            and total - data["inverse_tables"][0]["summands"] + 633 + seed["uncollected_correction"]
            == seed["uncollected_corrected_total"] == 3524041247232241753941, "Pure-seed correction")
    return paths + [gram, LIFT / "coherent-lift.md", REV / "2026-12-13-colour-gram.md",
                    REV / "2026-12-13-characters.md"]


def verify_currents():
    star = ROOT / "explore/circuit-general/bulk3-star"
    files = [star / "summary.json", star / "period_rank.json",
             REV / "2026-12-13-bulk3-ranks.json", REV / "2026-12-13-bulk3-currents.jsonl"]
    totals, proof, ranks = map(read, files[:3])
    currents = [json.loads(line) for line in files[3].read_text().splitlines()]
    graphs = totals["checked_bare"]
    require(graphs == totals["new_first_currents"] == [r["index"] for r in proof["graphs"]]
            == [r["index"] for r in ranks["graphs"]] == [r["index"] for r in currents]
            and len(set(graphs)) == len(graphs) == totals["allowed_star_routes"] == ranks["verified"] == 22
            and ranks["compared"] and not ranks["skipped"], "Coverage")
    require(totals["complete_bare_count"] == 111 and totals["complete_first_current_count"] == 91
            and totals["bare_remaining"] == 299 and totals["first_current_remaining"] == 319
            and totals["first_current_entries"] == 1056
            and totals["checked_source_and_symmetry_rows"] == 1243
            and [sum(r[key] for r in currents) for key in ("independent", "positive", "negative", "zero")]
            == [253, 487, 543, 26], "Current tensors")
    require(proof["by_chart"] == [110, 125, 128, 137, 218, 242, 243]
            and len(proof["full_everywhere"]) == 15, "Exceptional sets")
    for a, b, c in zip(proof["graphs"], ranks["graphs"], currents, strict=True):
        name = f"graph_{a['index']:03d}.json"
        require(a["input_sha256"] == digest(star / name) == totals["sha256"][name]
                and bool(Fraction(a["determinant"])) and b["channels"] == len(a["weights"])
                and bool(b["rank_below"]) == ("rank_loci" in a), name)
        graph = read(star / name)
        direct = c["direct"]
        edge, index = divmod(direct["slot"], 3)
        require(direct["channels"] == graph["first_current_coefficients"][edge][index]
                and direct["slot"] not in [r["index"] for r in graph["scalar_sums"]]
                and c["independent"] == len(graph["scalar_sums"]) - 1, "Direct integral " + name)
    return files + [star / "period_rank.md", REV / "2026-12-13-bulk3-ranks.md",
                    REV / "2026-12-13-bulk3-currents.md"]


def verify_three_stars():
    base = ROOT / "explore/circuit-general/three-stars"
    files = [base / name for name in ("kernels.json", "controls.json", "regulator.json",
                                     "regulator_controls.json", "original_57_61.json", "repeat_65.json")]
    files += [REV / name for name in ("2026-12-13-three-stars.json", "2026-12-13-diagonal.json")]
    results, controls, euler, checks, original, replay, review, diagonal = map(read, files)
    original["65"] = replay
    require([item["index"] for item in results["cases"]] == [57, 61, 65]
            and results["remaining_historical_c2"] == [49,51,53,54,58,66,67,68]
            and sum(r["terms"] for r in results["cases"]) == 598131, "Three-star inputs")
    for r, comparison in zip(results["cases"], review["cases"], strict=True):
        key = str(r["index"])
        raw = original[key]
        second = euler["cases"][key]
        require(r["index"] == comparison["index"] and r["diagonal_terms"] == 0
                and r["record_sha256"] == second["original_sha256"]
                and raw["record_sha256"] == comparison["input_sha256_excluding_seconds"]
                and raw["integer_determinant_line"]["determinant_evaluations"] == 650
                and r["terms"] == comparison["scalar_terms"] == second["original_terms"]
                and r["plane_rows"] == comparison["direct_rows"] == second["combined_terms"]
                and r["channels"] == comparison["channels"] == second["value"],
                "Three-star integral " + key)
    require(controls["3"]["determinant"] == review["sharpness"]["determinant"] == "-5/24"
            and controls["3"]["orbits"] == 18 and review["ordinary_cases"] == 5120
            and sum(r["negative_coefficients"] for r in diagonal) == 47784
            and sum(r["triangles"] for r in diagonal) == 3641, "Period proof controls")
    for level, count in (("2",1), ("4",429)):
        require(controls[level]["orbits"] == checks[level]["checked"] == count
                and controls[level]["values_sha256"] == checks[level]["sha256"], "Scalar agreement")
    return files + [base / "periods.md", base / "triangles.md", REV / "2026-12-13-three-stars.md",
                    REV / "2026-12-13-diagonal.md"]


def assessment():
    baseline = read(BASE)
    for name, expected in baseline["evidence_sha256"].items():
        require(digest(ROOT / name) == expected, name)
    scores = {k: Fraction(v) for k, v in baseline["row_scores"].items()}
    before = sum(scores.values())
    require(len(scores) == 18 and before == Fraction(baseline["after_total"]) == Fraction(187, 2),
            "Earlier ledger")
    evidence = [BASE] + verify_lift() + verify_currents() + verify_three_stars()
    increments = {"B1": Fraction(1, 4), "A2": Fraction(1, 16) + Fraction(1, 8)}
    for row, increment in increments.items():
        scores[row] += increment
    text = (ROOT / "SCORE.md").read_text()
    rows = re.findall(r"^\| ([ABCD][1-6]) \| [^|]+ \| (\d+) \| ([\d.]+)", text, re.M)
    require(len(rows) == 18 and sum(int(n) for _, n, _ in rows) == 100
            and all(0 <= Fraction(value) <= int(n) for _, n, value in rows)
            and {key: Fraction(v) for key, _, v in rows} == scores, "Ledger rows")
    total = sum(scores.values())
    require(Fraction(re.search(r"^\| \| total \| 100 \| ([\d.]+)", text, re.M)[1]) == total
            and Fraction(re.search(r"Recorded research score ([\d.]+)", (ROOT / "README.md").read_text())[1])
            == total, "Total differs from sum")
    return dict(date="2026-12-13", baseline_commit="22c1d5ec5fffca4159ff3bcefab573ba4588b8f9",
                before_total=str(before), increments={k: str(v) for k, v in increments.items()},
                row_scores={k: str(v) for k, v in scores.items()}, after_total=str(total),
                total_maximum="100", remaining_gap=str(100 - total), external_referee_approval=False,
                evidence_sha256={str(p.relative_to(ROOT)): digest(p) for p in evidence})


if __name__ == "__main__":
    verify_physical_terms()
    verify_census()
    print(json.dumps(assessment(), indent=2))
