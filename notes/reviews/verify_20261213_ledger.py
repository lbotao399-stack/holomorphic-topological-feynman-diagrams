"""Verify the December 13 assessment against the earlier ledger and evidence."""
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]
REV = ROOT/"notes/reviews"
TWISTOR = ROOT/"explore/circuit-general/twistor-completion"
CS = ROOT/"explore/five-d-cs-costello/order-six"


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_inputs(data):
    for name, expected in data["input_sha256"].items():
        require(digest(ROOT/name)==expected, name)
    return len(data["input_sha256"])


def verify_physical_terms():
    transfer = read(REV/"2026-12-13-routes.json")
    routes = read(TWISTOR/"routes.json")
    line = read(TWISTOR/"dipole/polynomial.json")
    require(routes["counts"] == transfer["routes"]["counts"]
            and sum(routes["counts"].values()) == 555
            and sum(transfer["routes"]["reductions"].values()) == 161
            and transfer["routes"]["full_resistance_derivatives"] == 865024,
            "Terminal reductions")
    require(line["determinant"] == transfer["dipole"]["determinant"]
            and Fraction(line["determinant"]) and line["sixth_differences_zero"] == 387632
            and transfer["arithmetic"]["five_nonzero_obstructions"] == 49,
            "Physical lower bound")
    quadratic = read(CS/"quadratic/assembly.json")
    review = read(REV/"2026-12-13-quadratic-review.json")
    require(verify_inputs(quadratic)==67 and verify_inputs(review)>50, "Four-loop inputs")
    require(review["placements"]==2750 and review["separate_series_parallel_placements"]==165
            and review["permuted_placements"]==66000
            and review["four_loop_detector"]==quadratic["four_loop_divided_by_epsilon_pi_nu_cubed"]
            and review["tree_theta_four_loops_and_ladders_over_64"]==
            quadratic["known_detector_divided_by_64_epsilon_pi_nu_cubed"]
            and not review["full_sixth_order"] and not quadratic["full_i6_computed"]
            and quadratic["six_loop_remaining_determining_graphs"] == 4368, "Sixth-order scope")
    words = read(REV/"2026-12-13-current-words.json")
    require(words["insertions_sha256"]==digest(CS/"ladders/insertions.json")
            and words["different_shape_and_monomial_moment_pairs"]==8655,
            "Ladder word review")


def verify_census():
    census = read(TWISTOR/"census.json")
    replay = read(TWISTOR/"full_replay.json")
    kernels = read(TWISTOR/"kernels.json")
    intervals = read(TWISTOR/"separation.json")
    require(verify_inputs(replay)>50 and replay["complete"]
            and replay["all_full_case_receipts_equal"]
            and census["remaining"]==0 and census["previously_complete"]==136
            and len(census["cases"])==len(replay["cases"])==419, "Full census")
    require([x["index"] for x in kernels] == list(range(555)), "Historical order")
    seen = set()
    for row,control in zip(census["cases"],replay["cases"],strict=True):
        i = row["index"]
        path = TWISTOR/"cases"/f"case_{i:03}.json"
        case = read(path)
        require(i not in seen and control["full_case_receipt_equal"]
                and digest(path)==control["case_json_sha256"]
                and digest(path.with_suffix(".txt.gz"))==control["integer_archive_sha256"]
                and all(v==case[k] for k,v in row.items())
                and all(control[k]==case[k] for k in
                        ("index","core","interpolation_nodes","integer_sha256","nonzero_coefficients"))
                and all(kernels[i][k]==case[k] for k in ("original_edges","full_balanced_sources","core"))
                and all(Fraction(v)==Fraction(case["channels"].get(k,"0"))
                        for k,v in kernels[i]["channels"].items()), f"Original graph {i}")
        seen.add(i)
    for field in ("full_coefficient_slots","nonzero_coefficients"):
        key = "interpolation_nodes" if field=="full_coefficient_slots" else field
        require(sum(c[key] for c in census["cases"])==census[field]==replay[field],field)
    require(intervals["intervals_sha256"]==digest(TWISTOR/"intervals.csv")
            and intervals["nonzero"]==533 and len(intervals["zero_indices"])==22
            and intervals["pair_comparisons"]==141778, "Signed intervals")
    bulk = read(REV/"2026-12-13-first-star-checkpoint.json")
    require(bulk["complete_bare_count"]==111 and bulk["complete_first_current_count"]==80
            and bulk["bare_remaining"]==299 and bulk["first_current_remaining"]==330
            and bulk["checked_source_and_symmetry_rows"]==616, "Bulk tensor checkpoint")
    scalar = read(REV/"2026-12-13-scalar.json")
    order = read(REV/"2026-12-13-historical.json")
    require(scalar["indices"]==sorted(seen) and scalar["records"]==419
            and scalar["slots"]==census["full_coefficient_slots"]
            and scalar["scalar_terms"]==census["nonzero_coefficients"],
            "Separate scalar integration")
    require(order["mixed_rank"]["independent_subsets"]==[533,135892,19070338,926849433]
            and order["comparison"]["counts_by_minimum"]==intervals["counts_by_minimum"]
            and order["comparison"]["absolute_pair_comparisons"]==141778, "Historical rank and signs")
    minor = read(TWISTOR/"generic/minors.json")
    for name, expected in minor["input_sha256"].items():
        base = TWISTOR/"generic" if name.endswith(".jsonl") else TWISTOR
        require(digest(base/name)==expected, name)
    require(minor["rows"]==minor["distinct_magnitudes"]==555
            and minor["nonvanishing"]==sum(x["nonvanishing"] for x in minor["minors"])==1098757757
            and minor["minors"][-1]["nonvanishing"]==1059721980, "Shifted minors")
    require(order["signs"]["zero"]==22, "Historical zero count")



def verify_score():
    baseline=read(REV/"2026-12-12-manuscript-score-update.json")
    scores={key:Fraction(value) for key,value in baseline["row_scores"].items()}
    require(len(scores)==18 and sum(scores.values())==93, "Prior ledger")
    scores["A2"] += Fraction(1,8) + Fraction(1,4)
    scores["A3"] += Fraction(1,16)
    scores["B2"] += Fraction(1,16)
    text=(ROOT/"SCORE.md").read_text()
    rows=re.findall(r"^\| ([ABCD][1-6]) \| [^|]+ \| (\d+) \| ([\d.]+)",text,re.M)
    require(len(rows)==18 and sum(int(n) for _,n,_ in rows)==100
            and all(0<=Fraction(value)<=int(n) for _,n,value in rows)
            and {key:Fraction(v) for key,_,v in rows}==scores, "Ledger rows")
    total = sum(scores.values())
    require(Fraction(re.search(r"^\| \| total \| 100 \| ([\d.]+)",text,re.M)[1])==total
            and Fraction(re.search(r"Recorded research score ([\d.]+)",(ROOT/"README.md").read_text())[1])==total,
            "Total differs from sum")

    evidence = [REV/"2026-12-12-manuscript-score-update.json", REV/"2026-12-13-routes.json",
                REV/"2026-12-13-current-words.json", REV/"2026-12-13-quadratic-review.json",
                REV/"2026-12-13-historical.json", REV/"2026-12-13-scalar.json",
                TWISTOR/"census.json", TWISTOR/"full_replay.json", TWISTOR/"kernels.json",
                TWISTOR/"separation.json", TWISTOR/"generic/minors.json",
                REV/"2026-12-13-first-star-checkpoint.json", CS/"bubbles/reduction.json"]
    return dict(date="2026-12-13",baseline_commit="0b4ed8a6a6b83a628894e2292306ef06e856a4b0",before_total="93",
                increments=dict(A2=["1/8","1/4"],A3=["1/16"],B2=["1/16"]),
                row_scores={k:str(v) for k,v in scores.items()},
                after_total=str(total),total_maximum="100",remaining_gap=str(100-total),
                external_referee_approval=False,
                evidence_sha256={str(p.relative_to(ROOT)):digest(p) for p in evidence})


if __name__=="__main__":
    verify_physical_terms()
    verify_census()
    print(json.dumps(verify_score(), indent=2))
