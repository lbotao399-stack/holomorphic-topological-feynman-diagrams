"""Reconcile the December 13 results with the 93.5 research ledger."""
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


def verify_plane():
    from csv import DictReader
    base = ROOT / "explore/circuit-general/zigzag-angular"
    local = ["z5.json", "z5_controls.json", "original_z5.json", "original_v7.json",
             "historical.json", "identities.json", "diagonal.json", "boundary_words_extended.json"]
    audits = ["zigzag", "zigzag-ordinary", "zigzag-v7", "v7-planes", "v7-census", "v7-controls"]
    files = [base / name for name in local] + [REV / f"2026-12-13-{name}.json" for name in audits]
    (z5, tests, inputs, seven, census, poisson, diagonal, words,
     review, ordinary, inverted, reflected, complete, small) = map(read, files)
    inputs.update(seven)
    kernels = z5["cases"][:]
    for i, check in zip((66,67,68), small, strict=True):
        controls = base / f"control{i}.json"
        kernel = base / f"case_{i}.json"
        files.extend((kernel, controls))
        require(read(controls)==check and check["index"]==i, "Level-three seven-vertex controls")
        kernels.append(read(kernel))
    require([r["index"] for r in kernels]==[49,51,53,54,58,66,67,68]
            and sum(r["scalar_terms"] for r in kernels)==3698162
            and sum(r["plane_rows"] for r in kernels)==98129
            and sum(len(r["simple_poles"]) for r in kernels)==989, "Historical plane totals")
    for r, chart in zip(kernels, review["cases"]+reflected, strict=True):
        i = r["index"]
        raw = inputs[str(i)]
        row = census["cases"][i]
        require(i==chart["index"]==row["index"]==raw["index"]
                and r["scalar_terms"]==raw["nonzero_coefficients"]==chart["scalar_terms"]
                and r["plane_sha256"]==chart["plane_sha256"]
                and r["record_sha256"]==raw["record_sha256"]
                and r["plane_rows"]==chart.get("direct_rows",chart.get("plane_rows"))
                and r["diagonal_terms"]==0 and r["channels"]==chart["channels"]==row["channels"]
                and row["edges"]==raw["original_edges"]
                and row["sources"]==[list(map(int,s)) for s in raw["sources"]]
                and int(raw["modulus"]) > 2*int(raw["coefficient_bound"]), f"Plane kernel {i}")
    require(inverted["plane_sha256"]==kernels[6]["plane_sha256"]
            and inverted["channels"]==kernels[6]["channels"] and inverted["index"]==67
            and inverted["tangents"][0]["channels"]=={"z7":"-21"}
            and inverted["endpoints"]["9"]["words"]==1023, "Logarithmic primitive")
    require([tests[k]["orbits"] for k in ("2","3","4")]==[1,74,1956]
            and tests["3"]["determinant"]=="18865/128"
            and sum(r["orbits"] for r in small)==181 and words["binary_words"]==511
            and sum(t["powers"] for t in poisson.values())==6405
            and sum(t["negative_laurent_coefficients"] for t in diagonal["path_tests"])==33728
            and ordinary["total"]==ordinary["both_primitives"]==972, "Plane controls")
    require(census["covered"]==len(census["cases"])==70
            and census["ordered_channels"]==review["ordered_channels"]==complete["labels"]
            and census["determinant"]==review["determinant"] and Fraction(complete["determinant"])
            and sorted(census["increasing_nonzero_magnitudes"])==sorted(complete["positive"]+complete["negative"])
            and complete["separated_magnitudes"]==66 and complete["duplicates"]==census["duplicate_indices"]
            and census["zero_indices"]==complete["zero"]==[11,23,29,50], "All original two-dimensional cases")
    table = base / "historical.csv"
    with table.open() as stream:
        for i,(r,line) in enumerate(zip(census["cases"],DictReader(stream),strict=True)):
            sign = int(i in complete["positive"])-int(i in complete["negative"])
            require(i==r["index"]==int(line["index"]) and r["sign"]==sign==int(line["sign"])
                    and all(line[k]==r["channels"].get(k,"0") for k in complete["labels"]), f"Table row {i}")
    return files + [table, base / "README.md", base / "spectrum.md", base / "diagonal.md",
                    base / "integration.md", base / "original_v7.md", base / "identities.md",
                    REV / "2026-12-13-v7.md", REV / "2026-12-13-zigzag.md"]


def verify_span():
    base = ROOT / "explore/circuit-general/zigzag-angular"
    files = [base / name for name in ("earlier.json", "higher.json", "dual.json", "graph29.json",
                                     "ladder_regulator.json", "z5.json")]
    files += [REV / f"2026-12-13-{name}.json" for name in ("graph29", "five-loop-bound")]
    early, higher, dual, current, euler, zig, other, review = map(read,files)
    require([(r["labeled"],r["graphs"]) for r in early["census"]]==
            [(r["labeled"],r["graphs"]) for r in review["census"]]==
            [(1,1),(6,1),(100,3),(3355,13),(190491,70)], "Two-dimensional enumeration")
    require(sum(r["source_derivatives"] for r in review["census"])==56766
            and sum(r["orbits"] for r in higher["controls"].values())==2927
            and {k:r["determinant"] for k,r in review["witnesses"]["cases"].items()}==
            {"V7_0":"77875/1728","V7_2":"175/36","V7_3":"-245/9"}, "Upper and lower bounds")
    require(current["first_currents"]==[
        [{k:v for k,v in zip(other["channel_order"],values) if Fraction(v)} for values in pair]
        for pair in other["first_edge_major"]] and current["residues"]==other["direction_determinant"]["mod7"]
        and all(current["residues"]) and other["cubature"]["grounded_points"]==245, "Graph 29")
    for entry in current["integrations"]:
        first, = [t for t in other["integrals"] if t["word"]==entry["word"]]
        require(entry["terms_sha256"]==first["numerator"]["sha256"] and
                entry["wheel_terms"]==first["numerator"]["terms"] and entry["channels"]==first["channels"],
                "Graph 29 original branch moments")
    require(sum(t["wheel_terms"] for t in current["integrations"])==362436, "Shared coefficients")
    for case in zig["cases"]+[read(base/f"case_{i}.json") for i in (66,67,68)]:
        test = euler["cases"][str(case["index"])]
        require(test["channels"]==case["channels"] and test["plane_sha256"]==case["plane_sha256"]
                and euler["rank"]==125 and euler["equations"]==1512, "Euler moments")
    return files + [base / f"{name}.md" for name in ("earlier","higher","dual","graph29","ladder_regulator")] + [
        REV / f"2026-12-13-{name}.md" for name in ("graph29","five-loop-bound")]


def verify_six_d():
    base = ROOT / "explore/six-d-Q3/direct-color"
    files = [base / "checks.json", REV / "2026-12-13-six-d.json"]
    data, review = map(read, files)
    for key, field, expected in (("active_cubic_shapes","cubic",498), ("active_quartic_shapes","quartic",503),
                                 ("total_pairs","pairs",148), ("labelled_nested","nested",12892219200),
                                 ("labelled_resolutions","pure",19168228800)):
        require(data[key]==review[field]==expected, "Six-dimensional "+key)
    require([r["labelled"] for r in data["bridges"]]==[r["polarizations"] for r in review["by_split"]]
            and data["total_cuts"]==1646 and review["components"]["ordered_placements"]==15092
            and sum(x["jacobi"] for x in data["physical_bases"].values())==14177,
            "Full physical bases and insertion choices")
    return files + [base / "README.md", REV / "2026-12-13-six-d.md"]


def verify_tetrahedra():
    base = ROOT / "explore/five-d-cs-costello/order-six/k4"
    files = [base / f"{name}.json" for name in ("kernels", "assembly", "verified", "period_checks")]
    files += [REV / "2026-12-13-k4-six.json", base.parent / "quadratic/assembly.json"]
    data, added, physical, periods, review, old = map(read, files)
    ids = list(range(3,11)) + list(range(55,59))
    require(review["census"]["tetrahedra"] == sorted(map(int, data)) == ids
            and list(review["census"]["terminal_sizes"].values()) == [3,12,53,358,3994]
            and review["distinct_position_integrals"] == 496, "Tetrahedral census")
    for key, row in data.items():
        second = review["graphs"][key]
        require(all(row[name] == second[name] for name in
                    ("terms","tetrahedral_powers","polynomial","pole"))
                and len(second["samples"]) == 4 and len(second["vanishing_at_last_chart"]) == 2
                and set(row["values"]) == set(second["positive"]+second["negative"]+second["zero"])
                and set(second["zero"]) == {p for p,pair in row["values"].items()
                                            if not any(map(Fraction,pair))}, "Original graph "+key)
    require(sum(row["terms"] for row in data.values()) == 21460
            and sum(len(row["polynomial"]) for row in data.values()) == 26
            and sum(row["orbits"] for row in periods) == 56189
            and sum(row["marked_checks"] for row in periods) == 204774
            and sum(row["position_controls"] for row in periods) == 1210, "Scalar integrations")
    cp = physical["checkpoint"]
    total = "known_detector_divided_by_64_epsilon_pi_nu_cubed"
    require(physical["assignments"] == 288 and physical["after_exchange"] == 24
            and physical["signed_automorphisms"] == 1512 and physical["exchanges"] == 192
            and physical["tetrahedral_before_divisor"] == added
            and cp[total] == {k:[str(Fraction(x)+Fraction(y)/64)
                                 for x,y in zip(old[total][k],pair,strict=True)] for k,pair in added.items()}
            and cp["remaining_after_exchange"] == dict(graphs=4160,representatives=41410)
            and cp["full_i6_computed"] is False, "Physical checkpoint")
    return files + [base / f"{name}.md" for name in
                    ("original","local","base","period","currents","README")] + [REV/"2026-12-13-k4-six.md"]


def verify_ten_d():
    base = ROOT / "explore/taxonomy/10d-order-three"
    files = [base / name for name in ("ce/detector.json", "sl2/insertion.json",
                                     "sl2/cohomology/witnesses.json")]
    direct, ward, minors = map(read, files)
    require(len(direct["graphs"]) == 83 and sum(r["groups"] for r in direct["graphs"]) == 2421
            and [str(sum(Fraction(r["value"][i]) for r in direct["graphs"])) for i in range(2)]
            == direct["total"] == ["1/4320","0"], "Integrated third-order test")
    for case, terms, result in (("sl8_cycle", [1,1,1,-64,1], "-1/72"),
                                ("sl5_block", [12,-32,32,4,4,-108,-32], "-1/36")):
        data = direct[case]
        require(data["pairs"] == 55 and all(sum(c)==0 for c in zip(*data["momenta"]))
                and [4320*Fraction(t["term"]) for t in data["nonzero"]] == terms
                and data["value"] == result == str(Fraction(sum(terms),4320)), case)
    require(ward["theta"]["dimension"]==0 and len(ward["theta"]["rows"])==22
            and len(ward["graphs"])==17 and sum(len(r["scalar_controls"]) for r in ward["graphs"])==34
            and sum(Fraction(r["unit_pairing_insertion"]) for r in ward["graphs"])/15
            == -Fraction(ward["Q2_O1"]) == Fraction(ward["Q0_O3"]) == Fraction(1850472337,19440000),
            "Anomalous integrated Ward identity")
    from flint import fmpz_mat
    require([(r["arity"],len(r["values"])) for r in minors] == [(9,13),(10,9)]
            and all(int(fmpz_mat(r["values"]).det()) == int(r["determinant"]) != 0 for r in minors),
            "Classical invariant cochain minors")
    return files + [base / name for name in ("ce/README.md","sl2/README.md","sl2/cohomology/README.md")] + [
        REV / "2026-12-13-ten-d-check.py", REV / "2026-12-13-ten-d.md"]


def verify_towers():
    base = ROOT / "explore/five-d-cs-costello/order-six/k4/towers"
    files = [base / (name+".json") for name in
             ("classification", "pfaffian", "values", "opposite", "opposite_checks", "separated")]
    files.append(REV / "2026-12-13-towers.json")
    census, wick, data, opposite, grounded, separated, review = map(read, files)
    require([r["graphs"] for r in census] == [8,12,16,20]
            and sum(row["min_cuts"] for row in census)==1352
            and sum(row["signed_polynomial_transports"] for row in census[0]["records"])==27
            and sum(s["metric_entries"] for r in wick for s in r["samples"])==5956
            and sum(r["matchings_per_case"]*len(r["samples"]) for r in wick)==544829928,
            "Tower classification and pairings")
    for group, terms, nonzero in zip(census,(4970,21460,66478,169768),(6,12,6,20),strict=True):
        level = str(group["loops"])
        rows = data[level]
        require([r["case"] for r in rows]==[r["parameters"] for r in group["records"]]
                and len(rows)==2*int(level) and sum(r["monomials"] for r in rows)==terms
                and sum(bool(r["polynomial"]) for r in rows)==nonzero, "Census through ten loops")
        if int(level)>6:
            checks = review["position"]["graphs"][level]
            require([(r["case"],r["polynomial"],r["monomials"]) for r in rows]==
                    [(r["case"],r["polynomial"],r["terms"]) for r in checks],
                    "Higher loop values")
    require(len(review["samples"])==72 and review["position"]["distinct_vectors"]==2997
            and grounded["counts"]["grounded_solves"]==870 and len(opposite)==200
            and grounded["counts"]["integrated_marked"]==90, "Original resistance checks")
    expected = {(tuple(r["case"]),k):v for r in opposite for k,v in r["values"].items()}
    require(len(expected)==290 and expected=={(tuple(r["case"]),r["word"]):r["coefficients"]
                                              for r in review["opposite"]["results"]},
            "Opposite-arm integrals")
    samples = {(r["case"],k):(v["insert_Y2x"],v["coefficient"]) for r in separated for k,v in r["samples"].items()}
    require(len(samples)==24 and samples=={
        (r["index"],str(r["loops"])+"_"+str(int(r["split"]))):(r["entering_current"],r["values"])
        for r in review["separated"]["results"]}, "Separated moments")
    return files + [base / (name+".md") for name in
                    ("classification","pfaffian","README","opposite","separated")] + [
                        REV/"2026-12-13-towers.md"]


def verify_bulk_angular():
    base = ROOT / "explore/circuit-general/bulk3-angular"
    files = [base / (name+".json") for name in ("routes","transport","glue","residual","direct_rank",
                                                 "bare_236","bare_286","bare_288","direct_307")]
    files.append(REV / "2026-12-13-bulk3-angular.json")
    routes, transport, glue, residual, rank, *cases, review = map(read,files)
    for key, name, count in (("bare","bare",172),("first_current","current",180)):
        covered = set(routes[key+"_included"])
        rest = set(routes[key+"_outside"])
        require(not (covered & rest) and len(covered)==count
                and len(covered | rest)==review["routes"][name]==(299 if key=="bare" else 319)
                and len(rest)==sum(r[key.split("_")[0]] for r in residual.values()),
                "Angular and residual coverage")
    require(transport["derivatives"]==259200 and transport["original_currents"]==17280
            and transport["nonzero"]==360 and glue["face_tests"]==114592
            and sum(len(r["star_checks"]) for r in residual.values())==24, "Angular transport")
    require([r["index"] for r in cases]==rank["bare_indices"]==[236,286,288,307]
            and review["V8_1"]["determinant"]=="-245/1024"
            and [t["determinant"] for t in rank["checks"]]==review["physical"]
            and all(map(Fraction,review["physical"])), "Sharp period bounds")
    for graph,test in zip(cases,review["cases"],strict=True):
        signs = graph["exact_checks"]["signs"]
        require(graph["index"]==test["index"] and test["signs"]==
                dict(minus=signs.count(-1),zero=signs.count(0),plus=signs.count(1)),
                "Original signs")
        for entry,check in zip(graph["integrations"],test["integrals"],strict=True):
            slot = entry["slot"]
            actual = graph["bare_coefficient"] if slot is None else graph[
                "first_current_coefficients"][slot//3][slot%3]
            require(entry["channels"]==actual and slot==check["slot"] and not entry["diagonal_terms"]
                    and entry["scalar_terms"]==check["convergence"]["tuples"]
                    and check["convergence"]["minimum"]>0 and check["euler"]["powers"][-1]==0
                    and len(check["densities"])==2,"Euler integration")
    require(cases[-1]["independent_slots"]==[46,47] and cases[-1]["rank"]==46
            and cases[-1]["equations"]==252 and cases[-1]["exact_checks"]["row_rank"]==2,
            "Cube tensor")
    return files + [base/(name+".md") for name in ("README","direct_307","direct_rank","residual")] + [
        REV/"2026-12-13-bulk3-angular.md"]


def verify_continuations():
    """Extra tests under previously credited A2, A3 and B4 results."""
    bulk = ROOT / "explore/circuit-general/bulk3-angular"
    towers = ROOT / "explore/five-d-cs-costello/order-six/k4/towers"
    ten = ROOT / "explore/taxonomy/10d-order-three/small-matrices"
    paths = [bulk / "direct_286.json", REV / "2026-12-13-cube-currents.json", ten / "results.json"]
    current, review, matrices = map(read, paths)
    require(current["rank"] == 43 and current["equations"] == 148
            and current["independent_slots"] == [17,34,35,46,47]
            and current["dipole_multiplier"] == "3/8"
            and len(current["exact_checks"]["signs"]) == 49
            and all(current["exact_checks"]["signs"])
            and sum(c["scalar_terms"] for c in current["integrations"][1:]) == 97275,
            "Second cube")
    for row, inv in zip(current["integrations"], review["original"]["integrals"], strict=True):
        require(row["slot"] == inv["slot"] and row["scalar_terms"] == inv["convergence"]["tuples"]
                and inv["convergence"]["minimum"] > 0 and inv["euler"]["powers"][-1] == 0,
                "Cube integral")
    require(len(review["support"]) == 7 and all(s["all"] == 5 for s in review["support"].values())
            and Fraction(review["single_edge"]["determinant"])
            and set(review["single_edge"]["edges"]) == {"14","15"}, "Common sources")
    require([r["N"] for r in matrices] == [2,3,4]
            and [r["Q0_O3"] for r in matrices] == [
                "-118430229568/151875","-5090733036967/5670000","-8678471455177/8505000"],
            "Small matrix witnesses")
    for row in matrices:
        require(len(row["theta_roots"]) == 17
                and sum(Fraction(row[key]) for key in ("Q0_O3","Q1_O2","Q2_O1")) == 0,
                "Small matrix insertions")
    return paths + [bulk / n for n in ("direct_286.md","direct_286.py","sharp_286.py","sharp_286.json")] + [
        REV / "verify_20261213_cube_currents.py", REV / "2026-12-13-cube-currents.md",
        ten / "README.md", ten / "replay.py", towers / "exceptional.md", towers / "exceptional.py"]


def verify_exchange():
    base = ROOT / "explore/physics/anomalies/ks-exchange"
    files = [base / "exchange.json", REV / "2026-12-13-closed.json"]
    data, check = map(read,files)
    require(data["inventory"] == {"133 order 3":7,"223 order 3":7,"box order 2":4,
                                  "box order 3":2,"tree order 1":1}, "Closed graph inventory")
    records = {(row["graph"],tuple(row["closed"])):row for row in check["mixed"]}
    require(len(records)==len(check["mixed"])==17 and len(check["ordinary_open"])==9
            and sum(row["marks"] for row in check["heat"].values()) +
            sum(row["heat"]["marks"] for row in check["ordinary_open"]) == 109, "Heat lines")
    marks = 0
    raw = {}
    for name, graph in data["graphs"].items():
        factor = 3 if name in ("133","223") else 1
        raw[name] = 0
        for row in graph["markings"]:
            other = records.pop((name,tuple(row["closed_edges"])))
            marks += row["marked_edges"]
            value = Fraction(24,graph["divisor"])*row["orientation"]*Fraction(row["kernel"])
            value *= Fraction(other["raw_colour"])
            require(other["integral"]==row["kernel"] and other["wick"]==row["orientation"]
                    and other["divisor"]==graph["divisor"] and value==Fraction(other["polarized"])
                    ==factor*Fraction(row["polarized"]), "Closed marking "+name)
            raw[name] += value
        require(raw[name]==Fraction(check["raw_sums"][name])
                ==factor*Fraction(graph["polarized"]), "Exchange total "+name)
    require(not records and marks==107 and raw["tree"]==-12 and raw["box"]==Fraction(4,5)
            and raw["133"]==Fraction(7,120) and raw["223"]==Fraction(1,20), "Exchange signs")
    pair = -Fraction(check["open_box"])/raw["tree"]
    terms = [Fraction(24,23040),-pair*(raw["133"]+raw["223"]),pair**2*raw["box"]]
    require(str(pair)==check["effective_pair"]==data["effective_so8"]=="1/8" and not sum(terms)
            and list(map(str,terms))==check["order_three"]==data["so8_open_theta_box"]
            and [str(256*x) for x in terms]==data["general_open_theta_box"], "Calibrated third order")
    return files + [base / "README.md",base / "exchange.py",REV / "2026-12-13-closed.py",
                    REV / "2026-12-13-closed.md",REV / "2026-12-13-exchange-scope.md"]


def verify_minimal():
    base = ROOT / "explore/physics/anomalies/ks-exchange"
    paths = [base / "transverse.json", base / "minimal.json", REV / "2026-12-13-closed-stokes.json"]
    primary, minimal, stokes = map(read,paths)
    require(len(primary["mixed"]) == 4 and len(primary["gravity"]) == 16
            and sum(bool(r["tree_tt"]) for r in primary["gravity"]) == 8, "Primary polarizations")
    for r in primary["mixed"]:
        require(r["open_tree"] == -2*r["sphere_tree"]
                and 12*Fraction(r["gauge_box"]) == r["correction_tree"], "Mixed cancellation")
    for r in primary["gravity"]:
        require(r["tree_ss"] == r["tree_st"] == 0
                and r["tree_tt"] == -15*Fraction(r["gauge_box"]) == -120*Fraction(r["sphere_box"]),
                "Sphere cancellation")
    examples = stokes["examples"]
    faces = [r for example in examples for r in example["faces"]]
    require(len(examples) == 38 and len(faces) == 175 and all(Fraction(r["value"]) for r in faces)
            and sum(r["closed_spokes"]==2 for r in faces) == 161
            and sum(r["added_order"]==0 for r in faces) == 3
            and all(sum(Fraction(r["value"]) for r in e["faces"])==0 for e in examples),
            "Signed five-label faces")
    require([r["scalars"] for r in minimal["leading"]] == list(range(7))
            and all(r["tree_distributions"]==2**r["scalars"] and r["box_distributions"]==4**r["scalars"]
                    for r in minimal["leading"])
            and len(minimal["off_shell_mixed"])==9
            and all(sum(Fraction(r[k]) for k in ("box","sphere","linear_differential"))==0
                    for r in minimal["off_shell_mixed"]), "Scalar and unrestricted vector checks")
    return paths + [base / n for n in ("transverse.py","transverse.md","mixed_check.py","mixed-check.md",
                                       "koszul.md","koszul.py","minimal.py","minimal.md")] + [
        REV / ("2026-12-13-"+n+suffix) for n in ("transverse","closed-stokes") for suffix in (".py",".md")]


def verify_six_vertex():
    base = ROOT / "explore/five-d-cs-costello/order-six/six-core"
    files = [base / (n+".json") for n in ("classification","single","single_mixed","single_currents",
                                        "two","two_sign","two_series","mixed","assembly")]
    files += [REV / ("2026-12-13-"+n+".json") for n in ("single-arm","two-arm","two-series","mixed")]
    files.append(base.parent / "k4/verified.json")
    census,same,separate,lift,powers,sign,series,mixed,assembly,sr,tr,hr,mr,prior = map(read,files)
    require((census["graphs"],census["before"],census["after"],census["after_graphs"])==(53,247,172,25)
            and assembly["assignments"]==1272 and assembly["surviving"]==dict(single=164,double=8)
            and sum(assembly["signed_automorphisms"].values())==4032,"Six-vertex inputs")
    data = same | separate
    require(len(same)==6 and len(separate)==38 and sorted(map(int,data))==list(range(11,55))
            and sum(sr["controls"].values())==5723 and list(k for k,v in data.items() if not v["polynomial"])==["54"]
            and lift==dict(trees=3372,incidence=47208,cycle_voltages=176,
                           subset_inequalities=1719720,original_currents=5016), "Nested-arm checks")
    for key,record in data.items():
        other = sr["graphs"][key]
        require(len(record["values"])==24 and len(record["grounded"])==3
                and all(x["sign"]==other["sign"] for x in record["grounded"])
                and other["terms"]==record["terms"] and other["unique"]==record["scalar_powers"]
                and other["coefficients"]==2*len(record["polynomial"]), "Single arm "+key)
    require(sum(r["terms"] for r in data.values())==2*651210 and
            sr["channels"]==assembly["single_before_divisor"],"Single-arm colour sum")
    previous = prior["checkpoint"]["known_detector_divided_by_64_epsilon_pi_nu_cubed"]
    require(assembly["finite_channels"]==
            {k:[str(Fraction(a)+Fraction(b)/64) for a,b in zip(previous[k],v,strict=True)]
             for k,v in sr["channels"].items()} and assembly["full_i6_computed"] is False
            and assembly["pending_finite_evaluations"]==dict(graphs=4138,representatives=41246)
            and assembly["outside_six_vertex_formulas"]==dict(graphs=4135,representatives=41238),
            "Six-vertex finite channels")
    require(sign["weights"]==[57,-576,64512,-266240]
            and sum(Fraction(r["lower_bound"]) for r in sign["cases"])==Fraction(sign["lower_bound"])>0
            and sum(Fraction(r["lower_bound_over_10_to_10"],10**10) for r in tr["groups"].values())
            ==Fraction(tr["lower_bound"])==Fraction(83891,1250000000)>Fraction(1,15000),
            "Nonzero combined physical polynomial")
    for row,n in zip(sign["cases"],(433,640,405),strict=True):
        k = str(row["base"])
        review, case, hull = tr["groups"][k], powers[k], hr["bases"][k]
        require(n==len(case["rows"])==review["orbits"]==series[k]["powers"]==hull["powers"]
                ==mixed["graphs"][k]["scalar_requests"]==mr[k]["active_rows"]
                and review["raw_powers"]==case["raw_powers"] and review["raw_margin"]==case["raw_twice_min_margin"]==1
                and review["content"]==row["factor"] and review["positive_terms"]==sum(row["histogram"].values())
                and review["weighted_terms"]==row["monomials"] and case["rank"]==2
                and hull["first_two_sha256"]==series[k]["sha256"]
                and hull["first_three_moments"][:2]==series[k]["first"],"Two-arm checks "+k)
    require(hr["series"]["polynomial_coefficients"]==861 and Fraction(hr["series"]["tail_512"])<Fraction(1,2**113)
            and mixed["independent_side_moments"]==255 and mixed["ordinary_controls"]==712
            and mr["59"]["single_active_rows_zero_based"]==list(range(119,129))
            and mr["single_star"]["moving_factors"]==mixed["singularities"]["one_star_factors"],
            "Mixed scalar checks")
    files += [base / (n+".md") for n in ("README","classification","single","two","two_series","mixed")]
    files += [base / (n+".py") for n in ("classify","assembly","single","single_base","single_chart",
             "single_mixed","single_mixed_base","single_currents","single_sign","two","two_sign","two_series","mixed")]
    return files + [REV / ("2026-12-13-"+n+suffix) for n in
                    ("single-arm","two-arm","two-series","mixed") for suffix in (".py",".md")]


def verify_twistor():
    base = ROOT / "explore/twistor-type-i/twistor"
    data = read(base / "twistor.json")
    pt = data["pointwise"]
    require(len(data["rows"]) == 4 and data["conditions"] == 20
            and data["solution_C_D_A"] == "{(D/3 + 2/3, D, 1/2)}"
            and pt["inversion_jacobian"] == "z**(-4)", "Twistor box")
    coeff = list(map(Fraction,pt["invariant_sphere_coefficients"]))
    basis = pt["sphere_action_on_basis"]
    require(basis == [[1,3,9],[0,-1,-6],[0,0,1]] and coeff == [1,Fraction(3,2),Fraction(5,2)]
            and 3*coeff[1]-coeff[2] == 2 and all(sum(x*y for x,y in zip(row,coeff,strict=True)) == z
            for row,z in zip(zip(*basis),coeff,strict=True)), "Twistor chart gluing")
    replay = REV / "2026-12-13-twistor-type-i.log"
    require("192 64" in replay.read_text() and "20 nonzero coefficient rows" in replay.read_text()
            and "[[1, -1/3, 0, -2/3], [0, 0, 1, -1/2]]" in replay.read_text(), "Twistor direct adjoint")
    return [base / name for name in ("twistor.json","twistor.py","README.md")] + [
        replay.with_suffix(suffix) for suffix in (".md",".py",".log")]


def verify_cuts():
    base = ROOT / "explore/five-d-cs-costello/order-six/color-spans"
    history = read(base.parent / "six-core/assembly.json")
    data, review = read(base / "counts.json"), read(REV / "2026-12-13-cuts.json")
    counts, check = data["counts"], review["counts"]
    require(all(counts[k] == v for k,v in check.items() if k != "series_requests")
            and counts["input_densities"] == history["outside_six_vertex_formulas"]["representatives"]
            and counts["input_densities"] - counts["output_densities"] ==
            review["removed_requests"] == sum(review["cut_multiplicities"].values()) == 3429
            and review["affected_targets"] == 1729 and review["vertex_bipartitions"] == 4420*(2**13-1)
            and check["series_requests"] == 8 and counts["output_densities"] + 8 == 37817
            and data["output_sha256"] == review["retained_sha256"], "Signed cut zeros")
    histogram = data["colored_dimension_histogram"]
    require(histogram == {"1":524,"2":3611} and sum(histogram.values()) == counts["graphs"] == 4135
            and sum(int(k)*v for k,v in histogram.items()) == counts["colored_dimension"] == 7746
            and counts["sampled_density_values"] == 12**2*4135 and counts["output_coefficients"] == 96732
            and counts["uncolored_lower_bound"] + sum(data["uncolored_upper_minus_lower"].values())
            == counts["output_densities"], "Colour rank witnesses")
    return [base / n for n in ("README.md","verify.py","values.cpp","counts.json")] + [
        REV / ("2026-12-13-cuts."+suffix) for suffix in ("md","py","json")]


def verify_even_arms():
    base = ROOT / "explore/five-d-cs-costello/order-six/six-core/even"
    files = [base / (name+".json") for name in ("controls","direct","nonzero","eight")]
    controls, direct, signs, eight = map(read,files)
    audit = read(REV / "2026-12-13-even.json")
    labels = [str(i) for i in range(11,55)]
    require(set(controls) == set(eight) == set(audit["poles"]) and len(controls) == 22
            and sum(c["six_loop"] for c in controls.values()) == 651210
            and sum(r["orbits"] for r in eight.values()) == 136777
            and sorted(str(i) for i,a,b in direct if Fraction(a)*Fraction(b)) == labels,
            "Even-arm coverage")
    rows = {k:v for r in eight.values() for k,v in r["rows"].items()}
    require(sorted(rows) == labels and [k for k,v in rows.items() if not v] == ["54"]
            and all(r["nonzero"] == 43 and len(r["mixed_rows"]) == 12 and Fraction(r["mixed_determinant"])
                    for r in audit["ranks"].values()) and len(audit["ranks"]) == 2
            and len(signs) == len(audit["signs"]) == 7 and len(audit["reflections"]) == 8
            and all(Fraction(r["vN"])*Fraction(r["a"]) and not Fraction(r["b"])
                    for r in audit["poles"].values()), "Ranks, signs and sharp poles")
    files += [base / (n+".py") for n in ("controls","direct","exterior","nonzero","replay","values")]
    return files + [base / "README.md"] + [REV / ("2026-12-13-even."+ext) for ext in ("md","py","json")]


def verify_further_contacts():
    base = ROOT / "explore/five-d-cs-costello/order-six"
    fixed = base / "six-core/fixed"
    sign = read(fixed / "verified.json")
    audit = read(REV / "2026-12-13-fixed.json")
    total,positive = 0,0
    for g,cs in sign["certificates"].items():
        for j,record in cs.items():
            require(all(record[k]==v for k,v in audit["checks"][g][j].items())
                    and record["minimum_final_margin_twice"] > 0, "Signed derivative "+g+"/"+j)
            total += record["primitive_rows"]
            positive += record["positive_rows"]
    require((total,positive)==(278,4268) and sign["scale"]==audit["scale"]==10**20
            and sign["negative_coefficients_between"]==audit["reproduced"]
            and set(audit["strengthened"])=={"0","2","4","6"}
            and all(0<lo<audit["strengthened"][j][0]<audit["strengthened"][j][1]<hi
                    for j,(lo,hi) in audit["reproduced"].items()), "Strict fixed-rank sign")
    gauge = ROOT / "explore/twistor-type-i/twistor/gauge"
    table = read(gauge / "gauge.json")
    check = read(REV / "2026-12-13-twistor-gauge.json")
    require(table["total_color_tuples"] == 28**4 and sum(table["orbit_sizes"]) == table["even_color_tuples"] == 7336
            and len(table["probes"])*len(table["orbit_sizes"]) == table["polynomial_colour_checks"] == 100
            and table["alpha_in_N2_units"] == check["gauge_coefficient_in_N2_units"] == "1/6"
            and len(table["nonzero"]) == check["nonzero_terms"] == 18 and check["contact_checks"]==80,
            "Twistor gauge terms")
    flags = base / "color-spans"
    result = read(flags / "flags.json")
    replay = read(REV / "2026-12-13-flags.json")
    before = read(flags / "counts.json")
    require(result["input_sha256"] == before["output_sha256"] and result["output_sha256"]==replay["sha256"]
            and result["counts"]==replay["final_stream"]==dict(coefficients=96573,densities=37762,graphs=4135)
            and len(result["graphs"])==len(replay["graphs"])==22 and result["sampled_relation_checks"]==528
            and sum(len(r["placements"])-len(r["pivots"]) for r in result["graphs"].values()) == 44
            and all(replay["graphs"][g]["rank"]==len(r["pivots"]) for g,r in result["graphs"].items()),
            "Independent pointwise relations")
    files = [fixed / n for n in ("README.md","verify.py","verified.json","witnesses.json")]
    files += [gauge / n for n in ("README.md","gauge.py","gauge.json")]
    files += [flags / n for n in ("flags.py","flags.json","flags.md","double.md")]
    return files + [REV / ("2026-12-13-"+n+"."+ext)
                    for n in ("fixed","twistor-gauge","flags") for ext in ("md","py","json")]


def verify_quantum_brane():
    base = ROOT / "explore/twisted-holography-N4/finiteN_k2/quantum-brane"
    packets = [REV / ("2026-12-13-quantum-"+k+".json") for k in ("brane","endpoint")]
    fan, rows = read(base / "fan.json"), read(base / "endpoint.json")
    review, checks = map(read, packets)
    require(fan["extreme"] == [(-2)**n for n in range(1,16)] and len(fan["nonzero"]) == 45
            and [fan["totals"]["squares_"+str(i)] for i in range(4)] == [60,60,24,9]
            and [fan["totals"]["curvature_terms_"+str(i)] for i in range(4)] == [0,246,45,16],
            "Absolute curved fan")
    require([r["raw_square"]["count"] for r in review["meson"][1:]] == [180,54]
            and [r["corrected_compositions"] for r in review["meson"]] == [[0],[2766,2766],[0,504,504]]
            and len(review["empty"])==12 and review["relative_witness"]==[[2,70,-1],[3,507,-1]]
            and [r["discrepancy"]["count"] for r in review["stabilization"]]==[1512,2808]
            and [row[2] for row in review["conjugation"]]==[288,402,90]
            and [r["image"]["count"] for r in review["integral"]]==[212,472,72],
            "Gauged meson and stabilization identities")
    endpoint = review["endpoint"]
    require([(r["level"],r["dimension"]) for r in endpoint]==[(16,126),(30,2288)]
            and all(sum(d for _,_,d,_ in r["shapes"]) == r["dimension"] for r in endpoint)
            and all(2*d == m*(a-b+1)*(a-c+2)*(b-c+1)
                    for r in endpoint for (a,b,c),m,d,_ in r["shapes"])
            and len(rows)==7 and len(checks)==8 and sum(len(c["closed_preimages"]) for c in checks)==39,
            "Quantum endpoint dimensions")
    for r in rows:
        match, = [c for c in checks if c["weight"]==r["weight"]]
        require(all(v==match[k] for k,v in r.items() if k!="basis_sha256")
                and r["physical"]-r["rank_physical"]==r["lifted_cycles"]==len(match["closed_preimages"]),
                "Physical connecting map "+str(r["weight"]))
    return [base / n for n in ("README.md","fan.py","fan.json","endpoint.py","endpoint.json","onset.md")] + [
            p.with_suffix(suffix) for p in packets for suffix in (".py",".md",".json")]


def verify_diamonds():
    base = ROOT / "explore/five-d-cs-costello/order-six/diamonds"
    part = read(base / "assembly.json")
    first = read(REV / "2026-12-13-diamonds.json")["assembly"]
    rest = read(REV / "2026-12-13-other-diamonds.json")
    prior = read(base.parent / "six-core/assembly.json")
    require(part["assignments"]==192==first["original_placements"]+rest["placements"]
            and part["signed_automorphism_checks"]==1296 and part["original_graphs"]==list(range(418,426))
            and rest["completed_side_settings"]==630 and part["full_i6_computed"] is False,
            "Diamond counts")
    for j in ("0","2","4","6"):
        values = list(map(Fraction,part["diamond_after_64"][j]))
        a = list(map(Fraction,first["normalized"][j]))
        b = list(map(Fraction,rest["divided_by_64"][j]))
        earlier = list(map(Fraction,prior["finite_channels"][j]))+[0]
        require(len(values)==3 and [x+y for x,y in zip(a,b,strict=True)]==values
                and [str(x+y) for x,y in zip(earlier,values,strict=True)]==part["finite_channels"][j]
                and [str(64*x) for x in values]==part["diamond_before_64"][j],
                "Diamond rank "+j)
        limits = rest["all_eight_times_10_to_20"][j]
        require((limits[0]<limits[1]<0 and values[-1]>0) if j!="6" else not any(values), "Signs")
    require(part["sparse_sha256"]==read(base.parent/"color-spans/flags.json")["output_sha256"]
            and part["removed_sparse"]==dict(coefficients=16,representatives=7)
            and part["remaining_outside_mixed"]==dict(coefficients=96557,graphs=4131,representatives=37755)
            and part["pending_including_mixed"]==dict(graphs=4134,representatives=37763), "Sparse balance")
    paths = [base / "README.md"] + [base / (stem+"."+suffix)
             for stem in ("direct","left","right","scalar","assembly") for suffix in ("json","py","md")
             if stem!="assembly" or suffix!="md"]
    return paths + [REV / ("2026-12-13-"+n+"."+ext)
                    for n in ("diamonds","other-diamonds") for ext in ("md","py","json")]


def verify_high_four():
    from hashlib import sha256
    import gzip
    base = ROOT / "explore/circuit-general/high-four"
    census, periods = base/"census",base/"lifts"
    counts, masks = [read(census/(s+".json")) for s in ("counts","masks")]
    check, frames, direct, primitive, support = [read(REV/("2026-12-13-"+s+".json")) for s in
        ("high-four","lifts","four-periods","primitive","all-supports")]
    values, extra = [read(periods/(s+".json")) for s in ("results","coverage")]
    def stream(name):
        return gzip.decompress(name.read_bytes())
    require(sha256(stream(census/"catalogue.json.gz")).hexdigest()==counts["catalogue_uncompressed_sha256"]
            and check["skeleton_counts"]==[1,4,17], "Four-loop skeletons")
    for d,n,r,t in (("4",1798,8753,66375),("5",10605,85138,451124)):
        require(counts[d]["unrooted"]==check[d]["comparison"]["records"]==frames[d]["count"]==n
                and counts[d]["rooted"]==support[d]["roots"]==r
                and support[d]["supports"]==masks[d]["orbits"]==t
                and direct["coverage"][d]["zero"]==support[d]["direct"]==frames["supplement"][d]["count"]
                and support[d]["positive"]+support[d]["negative"]==n,"Four-loop support "+d)
        for sign in ("positive","negative"):
            require(support[d][sign]==frames["supplement"]["after_replacements"]["signs"][d][sign]
                    ==extra[d+" "+sign],"Four-loop signs")
    require(values["frames_sha256"]==direct["frames"]==support["frames"]==
            sha256(stream(periods/"frames.jsonl.gz")).hexdigest(), "Signed source frames")
    raw = stream(periods/"values.jsonl.gz")
    require(values["values_sha256"]==direct["integrals"]==support["initial_integrals"]==
            primitive["values_sha256"]==sha256(raw).hexdigest() and direct["checked_integrals"]==21,
            "Four-loop values")
    triples = {(d,i):list(map(Fraction,row)) for d,i,*row in map(json.loads,raw.splitlines())}
    missing = {k for k,v in triples.items() if not any(v)}
    second = periods/"supplement.jsonl"
    require(len(triples)==12403 and len(missing)==170 and digest(second)==support["supplement"],
            "Supplement targets")
    for d,i,*_,row in map(json.loads,second.read_text().splitlines()):
        missing.remove((d,i))
        triples[d,i]=list(map(Fraction,row))
    require(not missing and all(any(v) for v in triples.values())
            and len({min(tuple(v),tuple(-x for x in v)) for v in triples.values()})==
            frames["supplement"]["after_replacements"]["absolute_values"]==11797
            and primitive["totals"]["terms"]==values["totals"]["scalar_terms"]==2075901
            and primitive["totals"]["distinct_powers"]==values["totals"]["distinct_scalar_requests"]==554237
            and primitive["totals"]["inequalities"]==23512666
            and extra["scalar_terms"]==sum(support[d]["scalar_weights"] for d in ("4","5"))==42855,
            "Nonzero witnesses and scalar replay")
    files = [base/"README.md"] + [p for folder in (census,periods) for p in sorted(folder.iterdir())
            if p.suffix in (".json",".jsonl",".md",".gz",".py")]
    return files+[REV/("2026-12-13-"+s+"."+ext) for s in
                  ("high-four","lifts","four-periods","primitive","all-supports") for ext in ("md","py","json")]


def verify_square_chains():
    base = ROOT/"explore/five-d-cs-costello/order-six/diamonds/chain"
    inputs = ("verified","arms","split","sharp","count","filtration")
    short,arms,split,sharp,counts,filt = [read(base/(s+".json")) for s in inputs]
    independent = read(REV/"2026-12-13-diamond-chain.json")
    probe = read(REV/"2026-12-13-chain-rank.json")
    require([r["s"] for r in short["cases"]]==list(range(2,9)) and len(independent["words"])==5
            and len(independent["signed_densities"])==4 and independent["distinct_signed_square_sums"]==436,
            "Chain signs and integrated words")
    for row in short["cases"][:2]:
        other=independent["integrals"][str(row["s"])]
        require(row["tree_count"]==other["trees"] and row["current_entries"]==3*len(other["first"]),
                "Chain tree count or currents")
    require(arms["ordered_cases"]==60 and len(split["cases"])==14 and sharp["square_powers"]==64
            and sharp["oriented_cases"]==probe["cases"]==180 and probe["terminals"]==2360
            and probe["ranks"]=={str(i):36 for i in range(2,7)}
            and sum(probe["squares"].values())==72 and len(sharp["transfer_cross_checks"])==4,
            "Sharp chain ranks")
    require(sum(row["all"] for row in filt["checks"])==1914
            and sum(row["c_zero"] for row in filt["checks"])==776
            and probe["filtration"]["scalar_settings"]==5074
            and all((x["shifts"],x["all"],x["all"]-x["nonzero_pi"])==
                    (y["masks"],y["cases"],y["vanishing"])
                    for x,y in zip(filt["checks"],probe["filtration"]["counts"],strict=True)),
            "Shifted square filtration")
    require(len(counts)==10 and counts[1]["original_indices"]==[6,10,55,56,57,58,418,422],
            "Chains at sixth order")
    for H,row in enumerate(counts,1):
        L=2*H+2
        require(row["loops"]==L and row["graphs"]==2*H*H==sum(row["by_automorphism_order"].values())
                and row["by_dimension"]=={str(s+1):2+4*(H-s) for s in range(1,H+1)}
                and row["subsets"]==2*H*H*(2**(2*L+2)-2*L-3), "Chain count")
    return [p for p in sorted(base.iterdir()) if p.suffix in (".md",".py",".json")]+[
            REV/("2026-12-13-"+s+"."+ext) for s in ("diamond-chain","chain-rank")
            for ext in ("md","py","json")]


def verify_one_flavour():
    from hashlib import sha256
    base = ROOT / "explore/twisted-holography-N4/finiteN_k2/quantum-brane/one-flavour"
    review = REV / "2026-12-13-one-flavour.json"
    audit = read(review)
    p, prescribed, family, levels = [read(base/(name+".json"))
                                      for name in ("primitive","prescribed","family","levels")]
    require(audit["inputs"]["one-flavour"]==digest(base/"primitive.json")
            and audit["inputs"]["threshold"]==digest(base.parent.parent/"threshold/primitive.json")
            and [x+[0]*(4-len(x)) for x in p["sizes"]]==audit["primitive"]
            and [len(p["solution"][k]) for k in ("K2","K3","rho1","rho2")]==[42,138,0,217]
            and audit["homotopy"]["swaps"]==13, "Corrected primitive")
    a = audit["family"]
    for r, (case, test) in enumerate(zip(prescribed["cases"],a["prescribed"],strict=True),1):
        require(case["charge"]==[4-r]*3+[r,r] and test["shift"]==r
                and case["generators"]==test["used"]
                and all(case[k]==test[k] for k in ("dimensions","products","length","incoming",
                                                  "outgoing","with_products","cohomology"))
                and case["cohomology"]==[172,0,181,0][r-1], "Threshold corrections")
    sub = family["subcharges"]
    require(family["prime"]==2147483647 and audit["prime"]==1000003
            and len(sub)==a["canonical_charges"]==126
            and sha256(json.dumps(sub,sort_keys=True).encode()).hexdigest()==a["subcharge_sha256"]
            and family["jet_fan_checks"]==83, "Rank comparison")
    for group,counts in (("SU(2)",[11,291,792,234,5]),("U(2)",[1757,25134,40070,8445,125])):
        for r,dim in enumerate(counts):
            target = family["sectors"][r][group]
            require(target==a["sectors"][r][group] and sum(target[2])==dim
                    and family["quadratic_counts"][str(r)]==a["sectors"][r]["generators"],
                    "Five shifted charges")
    balanced = audit["balanced"]
    require(balanced["balanced_weights"]==61, "Balanced charges")
    for (q,terms),test in zip(levels["controls"],balanced["extra"]+[balanced["adjacent"]],strict=True):
        d,b,h = test["table"]
        require(q==test["box"] and terms==[[j,k,b[j]] for j,k in enumerate(d) if k],
                "Additional rank cases")
    require(len(levels["weights"])==480 and sum(row[1] for row in levels["weights"])==2978
            and len(levels["levels"])==25, "Charge counts")
    for pos,group,dim,total in ((1,"SU(2)",35076,104021),(2,"U(2)",1814578,4485151)):
        by_level = audit["levels"][group]
        require(sum(by_level)==total and by_level[24]==dim, "Physical dimensions")
        for j,row in enumerate(levels["levels"]):
            require(row[0]==j and row[pos]==by_level[j]==sum(m for _,m in row[pos+2])
                    and row[pos]==sum(w[1]*sum(k for _,k in w[pos+1]) for w in levels["weights"]
                                    if 2*sum(w[0][:3])+3*sum(w[0][3:])==j), "Charge character")
    return [p for p in sorted(base.iterdir()) if p.suffix in (".py",".md",".json")] + [
            review.with_suffix(ext) for ext in (".md",".json",".py")]


def verify_parallel():
    folder = ROOT/"explore/five-d-cs-costello/order-six/links"
    base = read(folder.parent/"diamonds/assembly.json")
    data = read(folder/"parallel.json")
    test = read(REV/"2026-12-13-parallel-links.json")
    require(base["remaining_sha256"]==data["sparse_sha256"]
            and data["original_graphs"]==list(range(4313,4324))
            and data["assignments"]==test["assignments"]==264
            and data["completed_settings"]==test["position_settings"]==1331
            and data["signed_automorphism_checks"]==1008 and test["trace_choices"]==180224
            and data["local_profiles"]==110 and test["source_terms"]==97, "Parallel evaluations")
    for k,d in data["details"].items():
        p = test["graphs"][k]
        require(d["orientation"]==p["orientation"] and len(d["polynomial"])==p["source_terms"]
                and len(d["grounded"])==len(p["chart_values"])==3
                and len(data["original_geometric"][k])==24, "Parallel graph "+k)
    for k in ("0","2","4","6"):
        values = list(map(Fraction,data["after_64"][k]))
        require(data["after_64"][k]==test["after_64"][k]
                and [str(64*x) for x in values]==data["before_64"][k]
                and [str(Fraction(a)+b) for a,b in zip(base["finite_channels"][k],values,strict=True)]
                    ==data["finite_channels"][k], "Rank "+k)
    b = test["bounds_times_ten_to_23"]
    require(b["0"][1]<0 and b["2"][1]<0 and b["6"][1]<0<b["4"][0]
            and b["4"][1]**2<4*b["2"][1]*b["6"][1], "Parallel sign")
    require(data["removed_sparse"]==dict(coefficients=95,representatives=39)
            and data["remaining_outside_mixed"]==dict(coefficients=96462,graphs=4120,representatives=37716)
            and data["pending_including_mixed"]==dict(graphs=4123,representatives=37724)
            and not data["full_i6_computed"], "Unintegrated targets")
    files = [p.with_suffix(ext) for p in (folder/"parallel", REV/"2026-12-13-parallel-links")
             for ext in (".py",".md",".json")]
    star = ROOT/"explore/circuit-general/bulk3-angular/star-triangle"
    w = read(star/"wagner.json")
    t = read(star/"weight_eight.json")
    a = read(REV/"2026-12-13-wagner.json")
    require(len(w["bare"])==87 and len(w["first"])==90 and len(w["certificates"])==4
            and sorted(x["order"] for x in w["certificates"])==sorted(x["order"] for x in a["elimination"])
            and sum(sum(x["cliques"]) for x in a["elimination"])==1896
            and w["final"]==["x8 + x10","x8 - x10"] and a["cotrees"]==t["cores"]["V8_4"]["tree_terms"]==392,
            "Wagner order")
    require(a["logarithm_check"]["triples"]==t["totals"]["boxes"]==1086
            and a["logarithm_check"]["corners"]==7602 and a["logarithm_check"]["primitive_terms"]==113688
            and t["totals"]["monomial_tests"]==26316 and t["totals"]["power_combinations"]==44550
            and t["totals"]["nonzero_logarithms"]==6170
            and a["before_residue_test"]==w["weight_bound"]==9 and a["after_residue_test"]==8,
            "Top residue")
    return files + [p for p in sorted(star.iterdir()) if p.suffix in (".py",".md",".json")] + [
            REV/("2026-12-13-wagner"+ext) for ext in (".py",".md",".json")]


def verify_two_links():
    folder = ROOT/"explore/five-d-cs-costello/order-six/links"
    prior,local,sides,data = [read(folder/(n+".json")) for n in ("parallel","local","sides","cuts")]
    test = read(REV/"2026-12-13-linked-cores.json")
    require(len(local["forms"])==len(sides["profiles"])==len(test["orbit_counts"])==19
            and set(local["forms"])==set(sides["profiles"])==set(test["orbit_counts"])
            and sides["periods"]==49357 and sides["base_settings"]==7218
            and sum(sum(x.values()) for x in test["orbit_counts"].values())==1178287,
            "Linked integrations")
    require(prior["remaining_sha256"]==data["sparse_sha256"]
            and len(data["original_graphs"])==69 and not set(prior["original_graphs"]) & set(data["original_graphs"])
            and set(map(str,data["original_graphs"]))==set(local["geometry"])==set(test["grounded"])
            and data["assignments"]==test["assignments"]==1656 and test["orientation_choices"]==1130496
            and data["signed_automorphism_checks"]==2328 and test["local_charts"]==76
            and test["original_charts"]==138 and test["source_monomials"]==923
            and sum(len(d["polynomial"]) for d in data["details"].values())==923,
            "Original two-link checks")
    for k,d in data["details"].items():
        require(d["orientation"]==test["grounded"][k]["orientation"]
                and len(data["original_geometric"][k])==24, "Linked graph "+k)
    for j in ("0","2","4","6"):
        values = list(map(Fraction,data["after_64"][j]))
        require(data["after_64"][j]==test["normalized"][j]
                and [str(64*x) for x in values]==data["before_64"][j]
                and [str(Fraction(a)+b) for a,b in zip(prior["finite_channels"][j],values,strict=True)]
                    ==data["finite_channels"][j]
                and test["all_finite_through_cuts_times_ten_to_23"][j][1]<0, "Linked rank "+j)
    bounds = test["bounds_times_ten_to_23"]
    require(bounds["0"][1]<0 and bounds["6"][1]<0 and min(bounds["2"][0],bounds["4"][0])>0
            and all(sign*sum(v[sign<0]*n**int(k) for k,v in bounds.items())>0
                    for n,sign in ((0,-1),(1,1),(19,1),(20,-1))), "Linked sign changes")
    require(data["removed_sparse"]==dict(coefficients=1126,representatives=472)
            and data["remaining_outside_mixed"]==dict(coefficients=95336,graphs=4051,representatives=37244)
            and data["pending_including_mixed"]==dict(graphs=4054,representatives=37252)
            and not data["full_i6_computed"], "Remaining sixth-order stream")
    return [p.with_suffix(ext) for p in (folder/"cuts",folder/"local",folder/"sides",
            REV/"2026-12-13-linked-cores") for ext in (".py",".md",".json")
            if p.name!="sides" or ext!=".md"]


def verify_rigidity():
    base = ROOT/"explore/sugra-11d-qme/curvature-coupling/rigidity"
    blocks = read(base/"frames.json")["blocks"]
    require([(blocks[k]["columns"], blocks[k]["rank"]) for k in "2345"] ==
            [(1577,1577),(355,354),(29,29),(1,1)] and blocks["3"]["double_trace_support"]==3,
            "Unique coupled curvature tensor")
    for k in "23":
        require(sum(blocks[k]["constraints"][t]["tests"] for t in "135")==25620, "Ward tests")
    audit = read(REV/"2026-12-13-curvature-rigidity.json")
    systems = audit["systems"]
    require(len(systems)==4 and all(x["minor"]!=0 for x in systems)
            and {(x["base"],x["rank"],x["complement"]) for x in systems}==
                {(i,r,c) for i,r in [(0,38),(1,14)] for c in ("first","last")}
            and len({tuple(x["nullvector"]) for x in systems if x["base"]==1})==1,
            "Independent signed orbits and full minors")
    require(sum(r["tests"] for r in audit["comparison"]["nonzero"])==6405
            and audit["comparison"]["ratio"]==[16,5], "Closed symbol comparison")
    return [p for p in sorted(base.iterdir()) if p.suffix in (".py",".md",".json")] + [
        REV/("2026-12-13-curvature-rigidity"+ext) for ext in (".md",".json",".py")]


def verify_crossing_four():
    base = ROOT/"explore/line-defects/4d-cs-crossing/fourth"
    census = read(base/"four_census.json")
    full = read(base/"assembly.json")
    first = read(REV/"2026-12-13-crossing-four.json")
    test = read(REV/"2026-12-13-crossing-assembly.json")
    require(list(census["ordered_counts"].values())==[24,18,6,6,1,1,1]
            and len(census["rows"])==full["ordinary_chambers"]==full["rank_two_reversals"]==57
            and census["full_integer_tensor_replays"]==171 and first["colors_and_line"]["quantum_line"]
            and len(first["exchange_by_order"])==24 and first["ring"]["wick"]
            and first["signed_path_classes"]==12, "Ordered fourth-order crossings")
    a=test["assembly"]
    require(test["path_slacks"]==1512 and test["paired_slacks"]==1550
            and a["perpendicular"] and a["comparison"] and a["leading_shell"] and a["census"]==57
            and a["pair_signs"]==18 and set(full["perpendicular_residual"])=={"u","v"}
            and test["bounds"]["jensen_cells"]==512, "Network and chamber replay")
    require(Fraction(a["identity_upper"]) < -Fraction(1,32)
            and Fraction(a["corrected_identity_upper"]) < -Fraction(1,200)
            and Fraction(a["swap_upper"]) < -Fraction(1,30000)
            and Fraction(a["corrected_swap_lower"]) > Fraction(7,1000), "Perpendicular signs")
    return [p for p in sorted(base.iterdir()) if p.suffix in (".py",".md",".json")] + [
        REV/("2026-12-13-crossing-"+part+ext) for part in ("four","assembly")
        for ext in (".md",".json",".py")]


def verify_counterterm_weights():
    base = ROOT/"explore/sugra-11d-qme/curvature-coupling"
    positive = read(base/"weight-two/ranks.json")
    other = read(REV/"2026-12-13-odd-current.json")
    require(positive["current"][5:]==[24,164,358] and positive["scalar"][5:]==[7,74,280]
            and [x["dimension"] for x in other]==[7,24,164], "Positive jet dimensions")
    for prime,rows in [(251,positive["251"]),(1009,positive["1009"]),(1229,other)]:
        require([r["rank"] for r in rows]==[7,24,140] and all(r["minor"]%prime for r in rows),
                "Relative minors at "+str(prime))
    neutral = read(REV/"2026-12-13-even-current.json")
    require(neutral["dimensions_2_through_6"]==[0,1,0,2,3]
            and [x["determinant"] for x in neutral["tests"]]==[779328,81797096397005383680],
            "Zero character")
    four = read(base/"even-weights/four.json")
    six = read(base/"even-weights/six.json")["test"]
    require(four["tests"]==1600 and all(list(map(sum,four["rows"][str(r)][1]))==list(r)
            for r in ((0,2),(-1,-1))) and six["even_det"]==893463
            and six["odd_det_at_0_1_2_3"]==[-286005510720576*(j-2)**3 for j in range(4)],
            "Two-potential and all-power vector tests")
    return [p for d in ("weight-two","even-weights") for p in sorted((base/d).iterdir())
            if p.suffix in (".py",".md",".json",".cpp")] + [
        REV/("2026-12-13-"+part+"-current"+ext) for part in ("odd","even")
        for ext in (".md",".json",".py")] + [REV/"2026-12-13-odd-current.cpp"]


def verify_repeated():
    base = ROOT/"explore/five-d-cs-costello/order-six"
    prev = read(base/"links/cuts.json")
    complete = read(base/"links/repeated.json")
    replay = read(REV/"2026-12-13-repeated-cores.json")
    require(complete["sparse_sha256"]==prev["remaining_sha256"] and complete["total_simple_four_six"]==112
            and len(complete["details"])==32 and complete["zero_colour"]==[447,2254]
            and complete["assignments"]==replay["assignments"]==768 and replay["original_charts"]==64
            and replay["orientation_choices"]==524288 and replay["source_monomials"]==187
            and complete["signed_automorphism_checks"]==2064 and complete["new_right_settings"]==24146,
            "Repeated-mark orientations")
    require(complete["after_64"]==replay["normalized"]
            and complete["removed_sparse"]==dict(coefficients=274,representatives=126)
            and complete["pending_including_mixed"]==dict(graphs=4024,representatives=37126)
            and not complete["full_i6_computed"], "Simple cut census")
    for k,values in complete["after_64"].items():
        require([str(Fraction(a)+Fraction(b)) for a,b in zip(prev["finite_channels"][k],values,strict=True)]
                ==complete["finite_channels"][k] and replay["all_finite_through_repeated_times_ten_to_23"][k][1]<0,
                "Rank channel "+k)
    b = replay["bounds_times_ten_to_23"]
    require(b["0"][1]<0 and b["2"][0]>0 and b["4"][0]>0 and b["6"][1]<0 and
            all(s*sum(v[int(s<0)]*n**int(k) for k,v in b.items())>0
                for n,s in ((1,-1),(2,1),(16,1),(17,-1))), "Two changes of sign")
    folder = base/"logarithmic"
    data = read(folder/"sample.json")
    grid = read(folder/"grid.json")
    test = read(REV/"2026-12-13-logarithmic.json")
    raw, bounds = test["central"],test["bounds"]
    require(data["source_sha256"]==complete["remaining_sha256"]
            and data["counts"]==raw["counts"]==dict(coefficients=95087,placements=37126,nonzero=34797)
            and raw["graphs"]==data["graphs"]==4024 and raw["radicals"]==len(data["radicals"])==1583
            and raw["raw_sha256"]==data["raw_sha256"] and raw["mass"]==data["mass"], "Log grid")
    require(grid["unit_sample"]==bounds["unit_sample"] and grid["scaled_by"]==bounds["scale"]==10**24
            and grid["analytic_errors_below_inverse_powers_of_two"]==bounds["thresholds"]
            and bounds["thresholds"]["64"]["n"]==131
            and all(r["full"][0]<0<r["full"][1] for r in grid["unit_sample"].values()), "Error intervals")
    return [p for p in sorted(folder.iterdir()) if p.suffix in (".py",".md",".json")] + [
        base/"README.md"] + [p.with_suffix(ext) for p in (base/"links/repeated",
        REV/"2026-12-13-repeated-cores",REV/"2026-12-13-logarithmic") for ext in (".md",".json",".py")]


def verify_swap():
    base = ROOT/"explore/line-defects/4d-cs-crossing/fourth/k4"
    s = read(base/"swap.json")
    u = read(REV/"2026-12-13-swap-fusion.json")
    require(s["field_terms"]==sum(x[0] for x in u["components_terms_twice_margins_decay"])==858
            and s["cleared_terms"]==u["num_terms"]==2101 and u["field_sha256"]==digest(base/"swap-field.json")
            and all(r["twice_margin"]>0 for r in s["face_checks"])
            and all(min(y)>0 and z>0 for _,y,z in u["components_terms_twice_margins_decay"])
            and u["face_jacobians"]==["x","t","v"] and s["evaluation"]["u"]=="0"
            and u["swap"]=="N**3/64 + N/48 - 7/(24*N) - 1/(6*N**3)", "Swap evaluation")
    for n in range(2,12):
        require(3*n**6+4*n**4-56*n**2-32==(n*n-4)*(3*n**4+16*n*n+8),
                "Factored rank polynomial")
    vol = read(ROOT/"explore/sugra-11d-qme/curvature-coupling/even-weights/volume.json")["relative"]
    replay = read(REV/"2026-12-13-volume.json")
    require([vol["target_dimension"],vol["exterior_four_target"],*vol["incoming_dimensions"]]
            ==[4023,637,21022,8533] and replay["residues"]==[[4023,637,21022,8533]]*3,
            "Relative volume profile")
    return [base/"swap-field.json"] + [p.with_suffix(ext) for p in (
        base/"swap",REV/"2026-12-13-swap-fusion",REV/"2026-12-13-volume")
        for ext in (".md",".json",".py")]


def verify_identity():
    base = ROOT/"explore/line-defects/4d-cs-crossing/fourth/k4"
    receipt = read(base/"identity.json")
    check = read(REV/"2026-12-13-identity-fusion.json")
    other = read(REV/"2026-12-13-crossing-k4.json")
    for name,field,key,terms,count in [("opposite","identity-field","six",943,2241),
                                        ("t","t-field","five",159,315)]:
        row = receipt[name]
        require(check[key]["field_sha256"]==digest(base/(field+".json"))
                and row["field_size"]==sum(map(len,read(base/(field+".json"))["terms"]))==terms
                and all(t["minimum_twice_excess"]>0 for t in row["support"])
                and min(check[key]["bulk_twice_margins"])>0
                and row["cleared_size"]==check[key]["cleared_terms"]==count,
                "Perpendicular divergence")
    require(receipt["combined"]==other["opposite"]==check["values"]["L_plus_16pi2E_over3"]
            and all(other[k]==check["values"][k] for k in ("ty","tz","t"))
            and all(str(r[k])=="0" for r in (receipt,other) for k in ("u","v"))
            and [receipt["perpendicular"][c] for c in ("P","I")]==check["values"]["matrix"]
            and check["values"]["matrix"][0]==read(REV/"2026-12-13-swap-fusion.json")["swap"]
            and check["values"]["matrix"][1]=="-3*N**2/64 + 13/96 + 7/(24*N**2) + 1/(24*N**4)",
            "Full fourth-order right-angle matrix")
    return [base/(s+"-field.json") for s in ("identity","t")] + [
        p.with_suffix(ext) for p in (base/"identity",base/"t",base/"xv",
            REV/"2026-12-13-identity-fusion",REV/"2026-12-13-crossing-k4")
        for ext in (".md",".py",".json")]


def verify_angular_tables():
    base = ROOT/"explore/circuit-general/bulk3-angular"
    route = read(base/"routes.json")["routes"]
    evidence = []
    indices = set()
    signs = {}
    for name,count,scalar,plane,det in [("path",117,13726101,1551702,279700),
                                        ("more",51,6194358,828810,81000)]:
        src = base/(name+"_bare")
        proof = REV/("2026-12-13-"+name+"-bare")
        table = read(src.with_suffix(".json"))
        check = read(proof.with_suffix(".json"))
        rows = {str(r["index"]):r for r in table["rows"]}
        require(len(rows)==len(table["rows"])==count and not indices.intersection(rows)
                and sum(r["scalar_terms"] for r in rows.values())==check["counts"]["scalar_terms"]==scalar
                and sum(r["plane_rows"] for r in rows.values())==check["counts"]["plane_terms"]==plane
                and check["counts"]["determinants"]==det and table["check"]["row_rank"]==5
                and all(Fraction(t["pair"]["determinant"]) for t in table["families"].values())
                and all(r["diagonal_terms"]==0 for r in rows.values())
                and {i:r["channels"] for i,r in rows.items()}==check["channels"],
                "Angular bare table")
        indices.update(rows)
        signs.update(zip(rows, table["check"]["signs"], strict=True))
        evidence.extend(src.with_suffix(ext) for ext in (".md",".csv",".json"))
        evidence.extend(proof.with_suffix(ext) for ext in (".md",".py",".json"))
        if name=="path":
            end = base/"path-end"
            require(check["minimum_convergence_margin"]>0 and len(check["periods"]["controls"])==9
                    and check["periods"]["fixed_support"]["determinant"]
                    ==table["families"]["V8_1"]["pair"]["determinant"], "Path rank")
            euler = read(end/"euler.json")
            for j,n in enumerate(("certificate","reversed")):
                s = read(end/(n+".json"))
                require(s["scalar_sha256"]==rows["163"]["scalar_sha256"]
                        and s["plane_sha256"]==euler[j]["plane_sha256"]
                        and s["reversed"]==bool(j) and euler[j]["channels"]==rows["163"]["channels"],
                        "Dual endpoint integration")
            evidence.extend(p for p in sorted(end.iterdir()) if p.suffix in (".py",".md",".json"))
        else:
            require(check["minimum_margin"]>0 and check["counts"]["euler_orders"]==346
                    and check["counts"]["euler_coefficients"]==18833, "Euler checks")
    direct = {"236","286","288","307"}
    require(len(indices)==168 and not direct.intersection(indices)
            and indices|direct=={str(i) for i,r in route.items() if r["bare_gap"]},
            "Angular census")
    order = read(base/"angular_values.json")
    cells = order["increasing_magnitude"]
    require({str(i) for i,s,a in cells}==indices|direct and len(cells)==172
            and all(signs.get(str(i),s)==s for i,s,a in cells)
            and sorted(order["zeros"])==sorted(int(i) for i,r in route.items() if not r["bare_gap"])
            and sum(s==1 for i,s,a in cells)==92 and sum(s==-1 for i,s,a in cells)==80
            and order["denominator"]==str(2**180), "Angular signs")
    gaps = sorted((int(b)-int(a)-1,i,j) for (i,_,a),(j,_,b) in zip(cells,cells[1:]))
    require(list(gaps[0])==order["minimum_gap"]==[795008016614432193981349311247778199113,184,288]
            and gaps[1][0]>gaps[0][0]+2, "Nearest pair")
    support = read(REV/"2026-12-13-more-bare.support.json")
    for n,result in support["upper"].items():
        require(len(result["slots"])==int(n) and len(result["tests"])==3
                and all(sorted(j for row in test for j in row["frames"])==list(range(68))
                        and all(row["rank"]==5 and Fraction(row["determinant"]) for row in test)
                        for test in result["tests"].values()), "Common slots")
    return evidence + [base/x for x in ("path_bare.py","path_minor.py","path_table.py",
            "angular_values.py","angular_values.json")] + [
            REV/("2026-12-13-more-bare.support"+ext) for ext in (".md",".json")]


def verify_wagner_320():
    base = ROOT/"explore/circuit-general/bulk3-angular/wagner"
    a = read(base/"320.json")
    b, = read(REV/"2026-12-13-wagner-bare.json")["rows"]
    require(a["index"]==b["index"]==320 and a["scalar_sha256"]==b["original"]["digest"]
            and a["scalar_terms"]==b["original"]["terms"]==6377
            and b["original"]["calls"]==1000 and b["original"]["minimum"]>0
            and a["sectors"]==b["terminals"]["counts"] and b["terminals"]["triple_margin"]>0
            and sum(a["sectors"].values())==a["terminal_terms"]==509009
            and a["endpoint_terms"]==b["terminals"]["pairs"]==223832
            and a["plane_rows"]==b["endpoints"]["rows"]+b["products"]["rows"]==25260
            and a["channels"]==b["channels"], "Wagner bare integral")
    for channel,amount in a["channels"].items():
        require(sum(Fraction(b[k]["channels"].get(channel,0)) for k in
                    ("endpoints","products","two_point"))==Fraction(amount), "Wagner integration")
    return [base/s for s in ("320.json","order.json","terminal.py","blocks.py","calculate.py",
            "scalar.py","README.md","endpoint_contact.py","endpoint_contact.json","endpoint_ext.md",
            "endpoint_ext.py","endpoint_test.py","endpoint_test.json")] + [
            REV/("2026-12-13-wagner-bare"+ext) for ext in (".md",".py",".json")]


def verify_variation():
    base = ROOT/"explore/line-defects/4d-cs-crossing/fourth/variation"
    angle = read(base/"variation.json")
    signs = read(base/"signs.json")
    heat = read(REV/"2026-12-13-angular-regularization.json")
    replay = read(REV/"2026-12-13-angle-variation.json")
    require(signs["sewing_cases"]==1130 and signs["tree_links"]==5
            and angle["ward_shapes"]=={"chain":3,"adjacent":12,"opposite":6}
            and angle["bulk_by_vertices"]=={"2":1,"4":3,"6":360}
            and angle["cubic_jet_equations"][1]==angle["cubic_jet_equations"][2]!="0"
            and len(angle["framed_P_I"])==5 and replay["link_markings"]=={"3":6,"4":12},
            "Angular contacts")
    masks = [r for b in heat for r in b["records"]]
    require([b["ordered"] for b in heat]==[1,2,8,57]
            and sum(r["masks"] for r in masks)==894 and sum(r["uv_tests"] for r in masks)==473
            and all(min(r["min_uv"] or 1,r["min_ir"])>=1 for r in masks), "Heat sectors")
    proof = read(base/"rank.json")
    for key,rows in proof["increasing_powers"].items():
        require(len(rows)==4 and all(t["from_three"][0] and
                all(c*t["from_three"][0]>=0 for c in t["from_three"]) for t in rows), "Rank signs")
        for values in ([t["at_two"] for t in rows],[t["from_three"][0] for t in rows]):
            require(sum(a*b<0 for a,b in zip(values,values[1:]))==1,"Single simple zero")
    return [base/"README.md",base/"limits.md"] + [p.with_suffix(ext) for p in
        (base/"variation",base/"rank",base/"signs",REV/"2026-12-13-angle-variation",
         REV/"2026-12-13-angular-regularization") for ext in (".md",".json",".py")
        if p.name!="variation" or ext!=".md"]


def verify_bending():
    base = ROOT/"explore/line-defects/4d-cs-crossing"
    h = read(base/"fourth/variation/higher.json")
    a = read(base/"bending/crossing.json")
    heat = read(REV/"2026-12-13-bend-limits.json")
    s = read(REV/"2026-12-13-bend-signs.json")
    b = read(REV/"2026-12-13-bending-scalar.json")
    require(h["transport_through"]==25 and set(map(int,h["cocycles"]))==set(range(2,21,2))
            and h["bulk_orbit_sizes"]=={"1":[3],"2":[180,180]}
            and set(h["higher_loop_samples"])=={"4","6"}, "Higher link calculations")
    require([sum(t["subsets"] for t in heat[k]) for k in ("rounded","three")]==[1750,7382]
            and sum(t["curved_UV"] for t in heat["rounded"])==72
            and all(t["min_IR"]>=1 for v in heat.values() for t in v), "Bend sectors")
    require(a["order"]==12 and a["return_coefficients_checked"]==52
            and s["identity_coefficients"]==a["scalar"] and s["jet_orders"]==14
            and s["matrix_units"]=={"2":16,"3":81,"4":256}
            and b["degree_in_inverse_spectral_variable"]==b["rank_two_perpendicular_parity_checks"]==160
            and b["crossing_graph_record_match"] and b["framed_graph_rows"]==5
            and b["fifth_angular_channels"]==2 and set(a["perpendicular_P_I"])=={"5","6"},
            "Bend identities and scalar")
    return [base/"bending/README.md",base/"bending/crossing.json",base/"bending/crossing.py"] + [
        p.with_suffix(ext) for p in (base/"fourth/variation/higher",REV/"2026-12-13-bend-limits",
            REV/"2026-12-13-bend-signs",REV/"2026-12-13-bending-scalar")
        for ext in (".md",".py",".json")]


def verify_double_stars():
    base = ROOT/"explore/circuit-general/bulk3-angular/wagner"
    larger = read(REV/"2026-12-13-wagner-cascade.json")
    smaller = read(REV/"2026-12-13-double-star.json")
    targets = {a["index"]:a for a in smaller["rows"]+[larger["row"]]}
    require(larger["spectator"]["equations"]==286 and larger["spectator"]["least_margin"]>0
            and len(larger["master"]["fourier"]["relations"])==8, "Fourier and spectator checks")
    for i,terms,pairs in ((253,775882,333252),(261,57794,17180),(337,2212626,508540)):
        a,b = read(base/f"{i}.json"),targets[i]
        stream = larger["stream"] if i==337 else b["terminal_sha256"]
        require(a["index"]==i and a["terminal_sha256"]==stream
                and a["terminal_terms"]==terms==b["terminals"]["terms"]
                and a["scalar_sha256"]==b["original"]["digest"]
                and a["endpoint_terms"]==pairs==b["terminals"]["pairs"]
                and a["sectors"]==b["terminals"]["counts"] and b["terminals"]["triple_margin"]>0
                and a["channels"]==b["channels"], "Two-star integration")
        if i==337:
            require([r["residual"] for r in a["cascade"]]==[65,6,0],"Lowering sequence")
        else:
            require(b["symmetry"]["fixed_source"]=={253:9,261:10}[i], "Source involution")
    return [base/s for s in ("253.json","261.json","337.json","pair.md","cascade.py","cascade.md",
            "spectator_test.py","spectator_test.json","summed.py","symmetric.md","symmetric.py")] + [
            REV/("2026-12-13-"+name+ext) for name in ("double-star","wagner-cascade")
            for ext in (".md",".py",".json")]


def verify_constant_rank():
    base = ROOT/"explore/five-d-cs-costello/order-six/zero-rank"
    x = read(base/"zero.json")
    y = read(REV/"2026-12-13-zero-rank.json")
    require(x["colors"]==y["color_checks"] and x["colors"]["labelled_checks"]==178128
            and min(x["colors"]["minimum_surviving_power"].values())==1
            and 2*y["coefficient_bound"]<y["base"], "Fixed color cancellations")
    from math import factorial
    values = [str(Fraction((-1)**(j//2), factorial(j))) for j in range(13)]
    require(x["tree"]["normalized_through_six"]==values[:7] and y["signed_tree"]==values
            and x["tree"]["recurrence_through"]>=100, "Constant rank tree equation")
    a,b = x["consequences"], y["archive"]
    require(a["normalized_pending"]==b["pending"] and a["entire_bare_before_dividing_by_64"]==b["cyclic_bare"]
            and a["graphs_and_assignments"]==dict(graphs=4024,representatives=37126)
            and b["floor_pending_times_10_to_20"]==12729359376076181
            and [Fraction(v)+Fraction(w) for v,w in zip(a["finite"],b["pending"],strict=True)]
                ==[Fraction(-1,720),0,0], "Cyclic subtraction")
    return [base/f for f in ("README.md","zero.py","zero.json")]+[base.parent/"README.md"]+[
        REV/("2026-12-13-zero-rank"+ext) for ext in (".md",".json",".py")]


def verify_persistence():
    base = ROOT/"explore/twisted-holography-N4/finiteN_k2/quantum-brane/persistence"
    a,b = read(base/"index.json"),read(REV/"2026-12-13-persistence.json")
    require(a["levels"][16:]==b["levels"] and list(map(sum,zip(*a["levels"])))[1:]
            ==[1995,606,1389,266387,726999] and b["families"]==1995 and b["positive"]==1389
            and b["orbits"]==len(a["charges"])==297, "Quantum charge counts and lower bounds")
    require(b["threshold"]==a["threshold"] and [7,2,664] in b["threshold"]
            and [[4,4,4,0,0],1,384,3708,153012,159,12251,225997] in a["charges"],
            "Threshold ambiguity")
    require([v["determinant"] for v in a["checks"]]==[v["determinant"] for v in b["minors"]]
            ==[-3,-6,-54] and b["hall"]["tested_nonempty_subsets"]==3218, "Exceptional ranks")
    u, = a["representatives"]
    require(u["cycles"]==b["shifted"]["cycles"] and b["shifted"]["determinants"]==[3240000,10800]
            and b["shifted"]["image_positions"]==46 and len(b["axis_counts"])==5, "Two kernel lifts")
    return [base/f for f in ("README.md","axes.md","index.py","index.json")]+[base.parent/"README.md"]+[
        REV/("2026-12-13-persistence"+ext) for ext in (".md",".json",".py")]


def verify_fixed_slots():
    base = ROOT/"explore/circuit-general/bulk3-angular/wagner"
    a = read(base/"fixed_slots.json")
    b = read(REV/"2026-12-13-fixed-slots.json")
    require(a["slots"]==b["oriented_slots"]==[8,10,12,13,14,15]
            and a["columns"]==b["columns"] and len(a["families"])==4
            and len(a["obstruction"]["survivors"])==12 and b["profiles"]["5"]["both_last_with_five"]==0
            and b["profiles"]["6"]["fixed_witness_supports"]==[a["slots"]], "Fixed support")
    for key,r in a["families"].items():
        y = b["coefficients"][key]
        require(r["indices"]==y["indices"] and r["inverse"]==y["inverse"]
                and r["determinant"]==y["det"] and Fraction(y["det"])
                and all(v[:3]==b["currents"][i] for i,v in r["flux"].items()), "Flux and inverse")
    shapes = read(REV/"2026-12-13-wagner-eight-shapes.json")
    mixed = read(REV/"2026-12-13-fixed-slots.partition.json")
    require(shapes["eleven_edge_shapes"]=={"V8_2":8,"V8_4":31}
            and shapes["scalar_terms"]==42919 and shapes["triples"]==1502165
            and sum(v["cuts"] for v in mixed.values())==1408512, "Partition checks")
    x = read(REV/"2026-12-13-wagner-eight.json")
    y = read(REV/"2026-12-13-double-star.json")
    require(x["bounds"]["distinct_magnitudes"]==8 and y["bounds"]["distinct_magnitudes"]==8
            and y["inverse_spectator"]["identities"]==16, "Magnitude and spectator checks")
    targets = {r["index"]:r for r in x["rows"]+y["rows"]}
    ids = (266,275,276,277,278,321,325,326,327,328,339,371,382)
    require(set(ids)<=targets.keys(), "Thirteen new kernels")
    for i in ids:
        p,q = read(base/f"{i}.json"),targets[i]
        require(p["index"]==i and p["channels"]==q["channels"]
                and p["scalar_sha256"]==q["original"]["digest"]
                and p["terminal_terms"]==q["terminals"]["terms"]
                and p["sectors"]==q["terminals"]["counts"] and q["terminals"]["triple_margin"]>0
                and p["endpoint_terms"]==q["terminals"]["pairs"]
                and p["products_sha256"]==q["products"]["digest"]
                and p["endpoint_plane_sha256"]==q["endpoints"]["digest"], "Wagner and double stars")
        if i==278:
            require({k:str(-Fraction(v)/2) for k,v in p["channels"].items()}==
                    q["symmetry"]["slots_1_and_4_first_coordinate"], "Two exact moments")
    return [base/f"{i}.json" for i in ids]+[base/s for s in ("inverse.md","partition.md","partition.py",
            "fixed_slots.md","fixed_slots.json","fixed_slots.py","README.md","calculate.py","cascade.py")]+[
            REV/("2026-12-13-"+name+ext) for name in ("wagner-eight","fixed-slots")
            for ext in (".md",".py",".json")]+[REV/"2026-12-13-fixed-slots.partition.json"]+[
            REV/("2026-12-13-wagner-eight-shapes"+ext) for ext in (".py",".json")]


def verify_central_product():
    base = ROOT/"explore/sugra-11d-qme/curvature-coupling/even-weights"
    support = base/"support"
    x,y = read(support/"result.json"),read(REV/"2026-12-13-origin-support.json")
    z = read(base/"cone.json")
    require(z["integer_pairing_of_bracket"]==30 and z["support_coefficients"][-1]==26026
            and y["candidate_profiles"]==139 and len(x["profiles"])==y["positive_profiles"]==75
            and (x["prime"],y["prime"])==(104729,1000003), "Cone and support profiles")
    require(all(d["dimension"]==d["incoming"]+d["outgoing"] for d in x["degrees"])
            and sum(d["dimension"] for d in x["degrees"])==y["sum_dimensions"]==1448
            and sum(r[1] for r in y["ranks"])==724 and sum(sum(r[2:]) for r in y["ranks"])==723
            and y["residual_b_degree_dimension"]==[[3,-2,1],[4,-3,1]], "Support exactness")
    ranks = {d["q"]:d["incoming"] for d in x["degrees"]}
    require(all(ranks[q]==v for q,v,*rest in y["ranks"]), "Support differential replay")
    return [base/f for f in ("cone.md","cone.py","cone.json","physical.md","README.md")]+[
        support/f for f in ("README.md","check.py","rank.cpp","result.json")]+[
        REV/"2026-12-13-cone.md"]+[REV/("2026-12-13-origin-support"+ext) for ext in (".md",".json",".py")]


def verify_mass_eight():
    base = ROOT/"explore/sugra-11d-qme/curvature-coupling/even-weights"
    x,y = read(base/"engineering.json"),read(REV/"2026-12-13-engineering.json")
    require([(r["exterior"],len(r["profiles"])) for r in x["absolute"]]==
            [(r["exterior"],r["count"]) for r in y["rows"]]
            and [t["count"] for t in y["rows"]]==[6,5,8,13,18], "Mass and charge comparison")
    t = y["jets"]
    require(t["product_boundary"]==360 and t["fifth"]==-15
            and t["cycles"]["1230"]==[64,0] and t["cycles"]["1032"]==[0,128]
            and x["witnesses"]==dict(alternating_fifth=30,quadratic_trace=-2),
            "Translation and trace transgression")
    return [base.parent/"README.md"]+[base/("engineering"+ext) for ext in (".md",".json",".py")]+[
        REV/("2026-12-13-engineering"+ext) for ext in (".md",".json",".py")]


def verify_additional_stars():
    base = ROOT/"explore/circuit-general/bulk3-angular/wagner"
    v = read(REV/"2026-12-13-wagner-more.json")
    w = read(REV/"2026-12-13-double-star.json")
    require([q["index"] for q in w["rows"]]==[253,261,266,273,275,276,277,278]
            and sum(q["original"]["terms"] for q in w["rows"])==373563
            and sum(q["terminals"]["terms"] for q in w["rows"])==13979382, "All V8_2 double stars")
    require([q["index"] for q in v["rows"]]==[323,324,329,331,332,333,338,340,341,342,343,351,356,358,359,369,381,384,387,402]
            and v["bounds"]["distinct_magnitudes"]==20, "Further Wagner graphs")
    files = []
    for q in v["rows"]+[w["rows"][3]]:
        i = q["index"]
        files.append(base/f"{i}.json")
        p = read(files[-1])
        require(i==p["index"] and p["scalar_sha256"]==q["original"]["digest"]
                and p["terminal_terms"]==q["terminals"]["terms"] and q["terminals"]["triple_margin"]>0
                and p["endpoint_terms"]==q["terminals"]["pairs"] and p["sectors"]==q["terminals"]["counts"]
                and p["products_sha256"]==q["products"]["digest"]
                and p["endpoint_plane_sha256"]==q["endpoints"]["digest"]
                and p["channels"]==q["channels"] and p["cascade"][-1]["residual"]==0, "Further integrals")
    return files+[base/"more.md",REV/"2026-12-13-wagner-more.json"]


def verify_negative_rows():
    base = ROOT/"explore/twisted-holography-N4/finiteN_k2/determinant-sector/negative-rows"
    x,y = read(base/"checks.json"),read(REV/"2026-12-13-negative-rows.json")
    mix = read(REV/"2026-12-13-murthy.json")
    from math import comb
    require(x["rows"]["ideal_copies_at_each_k"]==[comb(15,k) for k in range(1,17)]
            and y["rectangle_arrows"]==502 and y["cutoffs"]==120 and y["free_pairs"]==24042
            and y["evaluations"]==156, "Rectangular truncations and free character")
    z = x["index"][-1]
    require(len(mix)==8 and len(x["index"])==10 and (z["rank"],z["strand"],z["start"])==(2,3,30)
            and z["contour_through"]==33 and z["coefficients"]==[-2288,13728,-55101,169356]
            and all(t["first"]==2*t["k"]*(t["N"]+t["k"]) and t["through"]==t["first"]+3
                    for t in mix), "Partial contour and mixed specializations")
    return [base/f for f in ("README.md","murthy.md","verify.py","checks.json")]+[base.parent/"README.md"]+[
        REV/("2026-12-13-"+name+ext) for name in ("negative-rows","murthy")
        for ext in (".md",".json",".py")]


def verify_curvature_pairing():
    base = ROOT/"explore/sugra-11d-qme/curvature-coupling"
    x = read(base/"walker/calibration.json")
    require(read(base/"walker/curvature.json")["comparisons"]==200
            and x["cubic"]["signs"]==90*120*6 and x["cubic"]["negative_positive"]==[5400,5400],
            "Levi-Civita curvature and physical cubic")
    a,b,c = (read(base/"second-order/five.json"),read(REV/"2026-12-13-curvature-square.json"),
             read(REV/"2026-12-13-weight-five.json"))
    require(len(a["support"])==b["support_profiles"]==c["integral"]["profiles"]==28
            and [r for r in a["support"] if r[-1]]==b["nonzero_support"]==c["integral"]["columns"]
            and [abs(k) for k in a["support_tests"]]==[abs(k) for k in c["arrows"]]==[1,1,2,60]
            and all(t[1]==p[2]+t[2] for p,t in zip(b["planar"][1:]+[[0,0,0]],b["planar"])),
            "Principal five support and planar exactness")
    d,e = read(base/"third-order/result.json"),read(REV/"2026-12-13-curvature-cube.json")
    t = d["checks"]
    require(t["all_columns"]==e["columns"]==368 and t["combined_rank"]==147
            and [o["rank"] for o in t["output_tests"]]==[358,74] and d["denominator"]==520
            and t["differential_rank"]==len(d["primitive"])==e["differential_minor_size"]==140
            and e["minor_mod_65537"]==18013 and e["dual_identities"]==1472, "Third-order interpolation")
    require([v["assignments"] for v in d["cycles"]]==e["samples"]==[60,77], "Both fixtures")
    for i,v in enumerate(d["cycles"]):
        raw = [Fraction(k,v["table_denominator"]) for k in v["weighted"]]
        require(len(v["terms"])==v["assignments"]
                and raw==list(map(Fraction,e["raw_insertions"][2*i:2*i+2]))
                and 7*factorial(3)*factorial(6)*2*sum(raw)==v["third_order_value"]==int(e["normalized"][i]),
                "Independent mixed insertion sums")
    phase = x["calibration"]["required_unit_coefficients"]
    unit = d["cycles"][0]["third_order_value"]
    require(unit==phase["oscillatory"]==-phase["real_exponential"]==252*24**3
            and Fraction(unit,1024*24**3)==Fraction(63,256)
            and e["oscillatory_total"]=="0" and e["real_exponential_total"]=="-63/128",
            "Conditional graph comparison")
    return [base/"README.md"]+[base/k/f for k,files in (
        ("walker",("README.md","calibration.md","calibration.py","calibration.json","curvature.py","curvature.json")),
        ("second-order",("README.md","five.py","five.json")),
        ("third-order",("README.md","assembly.cpp","solve.py","result.json"))) for f in files]+[
        REV/("2026-12-13-"+name+".md") for name in ("walker","walker-phase")]+[
        REV/("2026-12-13-"+name+ext) for name in ("curvature-square","weight-five","curvature-cube")
        for ext in (".md",".json",".py")]+[REV/"2026-12-13-curvature-cube.cpp"]


def verify_density_recursion():
    base = ROOT/"explore/sugra-11d-qme/curvature-coupling/even-weights/tadpole"
    x = read(base/"result.json")
    require(x["translation"]["syzygy_boundary_terms"]==[12]*5 and
            x["translation"]["kappa_squared_terms"]==15 and
            x["tree"]["diagonal_monomials"]==6188 and x["formal"]["degree_checks"]==48432
            and x["formal"]["splits"]==560, "Tadpole recursion and sphere integrals")
    return [base/f for f in ("README.md","finite.md","angular.md","check.py","result.json")]+[
        REV/"2026-12-13-tadpole.md",REV/"2026-12-13-tadpole-heat.md"]


def verify_ordered_links():
    base = ROOT/"explore/line-defects/4d-cs-crossing"
    p,q = read(base/"powers/powers.json"),read(REV/"2026-12-13-crossing-powers.json")
    require(p["exact_integer_return_entries"]==8251656 and q["ward_entries"]==991626
            and q["return_entries"]==6644158 and q["subset_spectrum"]["degree_pairs"]==81,
            "Power crossings and return polynomials")
    c = base/"chambers"
    f,h = read(c/"path5.json"),read(REV/"2026-12-13-chamber-order-five.json")
    require(f["charts"]==h["charts"]==6720**2*126 and f["energy_levels"]==h["energy_levels"]==183
            and f["sha256"]==h["answer_sha256"] and Fraction(f["value"])*10**40//1==
            f["floor_times_10_to_40"]==h["floor_times_10_to_40"]==-4777323612725835621019548,
            "First term on the complete fifth-order chart set")
    a = read(REV/"2026-12-13-ordered-jets.json")
    require(a["mellin_checks"]==510 and a["taylor_checks"]==340
            and read(c/"pair.json")["triangle_monomials"]==21, "Ordered two-vertex words")
    t,u = read(c/"links.json"),read(REV/"2026-12-13-ward-links.json")
    rows = t["census"]["by_order_and_bulk_count"]["4"]
    checks = u["census"]["4"]
    require(sum(x[0] for x in rows.values())==sum(x[2] for x in checks["counts"])==681
            and sum(x[2] for x in rows.values())==sum(n for m,s,n in checks["counts"] if m==2)==81
            and checks["two_slot_choices"]==17458 and u["moments"]["monoms"]==286
            and u["words"]["word_count"]==840 and t["gauges"]["compared_nonzero_coefficients"]==32280,
            "Two-slot theorem and ordered link integrals")
    return [base/"README.md",base/"powers/README.md",c/"README.md",c/"pair.md",c/"links.md",c/"chamber.py"]+[
        base/"powers"/(file+ext) for file in ("ward","powers") for ext in (".py",".json")]+[
        c/(file+ext) for file in ("pair","path5","checks","links") for ext in (".py",".json")]+[
        REV/("2026-12-13-"+file+ext) for file in ("ordered-jets","ward-links","chamber-order-five","crossing-powers")
        for ext in (".md",".json",".py")]


def verify_compact_comparison():
    base = ROOT/"explore/sugra-11d-qme/curvature-coupling"
    a,b = read(base/"weight-ten/ten.json"),read(REV/"2026-12-13-weight-ten.json")
    require(a["prime"]==104729 and b["prime"]==1000033
            and sum(v[1] for v in a["planar"])==944
            and all(t[1]==p[2]+t[2] for p,t in zip(a["planar"][1:]+[[0,0,0]],a["planar"]))
            and b["origin"]["surviving_dimensions"]=={"3":6,"4":120,"5":1448}
            and b["origin"]["koszul_rank_sum"]==479, "Absolute weight ten")
    for r in a["rows"]:
        d = str(r["translations"])
        require([v for v in r["counts"] if v[1]]==[[j,n,k] for j,n,_,k in b["incoming"][d]]
                and sum(v[1] for v in r["counts"])==2*sum(v[2] for v in r["counts"])==
                b["origin"]["surviving_dimensions"][d], "Primitive ambiguity")
    x,y = read(base/"walker/compact.json"),read(REV/"2026-12-13-compact-calibration.json")
    require(x["surface"]==y["surface"]==12 and x["product"]==y["product"]==144
            and x["compact_charge"]==24**2 and x["shift_tests"]==1250
            and x["ordered_bilinears"]==11+11**2 and not any(y["holonomy_invariants"].values()),
            "Physical calibration on parallel three-forms")
    z = read(base/"walker/boundaries.json")
    weights = list(map(Fraction,z["scale_weights"]))
    require(z["count"]=={"all":100,"mixed":48} and len(z["balanced_mixed"])==9
            and all(0 in row["fixed"] for row in z["balanced_mixed"])
            and [sum(u*r**n for u,r in zip(weights,[Fraction(1),Fraction(2),Fraction(1,2)]))
                 for n in (-8,0,8)]==[0,1,0], "Three product metrics")
    return [base/"weight-ten"/s for s in ("ten.py","ten.json","README.md")]+[
        base/"walker"/(s+e) for s in ("compact","boundaries") for e in (".md",".py",".json")]+[
        REV/("2026-12-13-"+s+e) for s in ("compact-calibration","weight-ten")
        for e in (".md",".py",".json")]+[REV/"2026-12-13-compact-boundary.md"]


def verify_signed_wagner():
    base = ROOT/"explore/circuit-general/bulk3-angular/wagner"
    p = read(base/"401.json")
    q = read(REV/"2026-12-13-wagner-signed.json")["row"]
    r = q["terminal"]
    require(q["original"]["calls"]==500 and q["original"]["digest"]==p["scalar_sha256"]
            and p["scalar_terms"]==q["original"]["terms"]==318226 and r["stream"]==p["terminal_sha256"]
            and p["terminal_terms"]==r["terms"]==6516590 and r["lower_pair"]==-1 and r["triple_margin"]==1
            and p["sectors"]==r["counts"] and p["sectors"]["moment"]==2586, "Signed anchor terminals")
    require(p["endpoint_terms"]==r["endpoints"]["count"]==1867216
            and p["endpoint_sha256"]==r["endpoints"]["digest"]
            and p["endpoint_plane_sha256"]==q["endpoints"]["digest"]
            and p["products_sha256"]==q["products"]["digest"]
            and p["two_point"]==q["direct"]["channels"] and q["direct"]["canonical"]==343
            and p["plane_rows"]==q["endpoints"]["rows"]+q["products"]["rows"]==49366
            and p["channels"]==q["channels"], "Signed anchor integral")
    signed = []
    for index,terms,total,pairs,direct,rows,minimum in (
            (366,103169,6725290,1730505,218,47436,0),
            (361,116279,13041805,3010221,170,47240,0),
            (362,129233,6974193,1264444,0,35985,1)):
        p = read(base/f"{index}.json")
        proof = REV/f"2026-12-13-wagner-{index}.json"
        signed += [proof,base/f"{index}.json"]
        q = read(proof)["row"]
        r = q["terminal"]
        require(q["original"]["calls"]==500 and q["original"]["digest"]==p["scalar_sha256"]
                and p["scalar_terms"]==q["original"]["terms"]==terms and r["stream"]==p["terminal_sha256"]
                and p["terminal_terms"]==r["terms"]==total and r["lower_pair"]==minimum and r["triple_margin"]==1
                and p["sectors"]==r["counts"] and p["endpoint_terms"]==r["endpoints"]["count"]==pairs
                and p["endpoint_sha256"]==r["endpoints"]["digest"]
                and p["endpoint_plane_sha256"]==q["endpoints"]["digest"]
                and p["products_sha256"]==q["products"]["digest"]
                and p["two_point"]==q["direct"]["channels"] and q["direct"]["canonical"]==direct
                and p["plane_rows"]==q["endpoints"]["rows"]+q["products"]["rows"]==rows
                and p["channels"]==q["channels"] and read(proof)["bounds"]["cells"][0][0]>0,
                f"Spectator reduction at {index}")
    return signed+[base/f for f in ("401.json","signed.py","signed_check.json","signed_check.py","signed.md")]+[
        REV/("2026-12-13-wagner-signed"+e) for e in (".md",".py",".json")]


def verify_classical_twist():
    base = ROOT/"explore/sugra-11d-qme/curvature-coupling"
    z,u,c = (read(base/"linear"/(name+".json")) for name in ("zero","symbol","trees"))
    a = read(REV/"2026-12-13-spinor-block.json")
    require(z["ranks_J_B_L_M"]==[16,121,6,35] and z["open_entries"]==a["nonzero"]==116
            and a["entries"]==352**2 and sum(a["ranks"])==35
            and z["surviving"]==a["cohomology"]==1386-2*(2*(16+121)+35)
            and z["distinct_labels"]==a["labels"]==480, "Physical algebraic differential")
    require(u["kinetic"]==[["beta",3,120],["gamma",-3,120]]
            and len(u["symbol_types"])==7 and len(u["pairing_types"])==3
            and c["component_types"]==[[0,3,0,5,1,2],[2,1,0,5,1,1]]
            and all(c[i]["contractions"]==c[i]["relations_rank"]+1==n and c[i]["wave"]==1
                    for i,n in (("mixed",6),("potential",9)))
            and Fraction(c["oscillatory_ratio"])*3483648==Fraction(63,256),
            "Cyclic linear transfer and two independent cubics")
    p,t,g = (read(base/"walker"/(name+".json")) for name in ("cubic","local","gauge"))
    require(sum(p["dimensions"].values())==1386 and p["polarizations"]==[1]*6
            and all(not v[1] for v in p["linear_and_equations"].values())
            and t["derivatives"]["rank"]==4 and t["derivatives"]["kernel"]==36
            and [s["parity"] for s in g["signs"]]==[1,-1]
            and all(s["metric_rank"]==26 and s["tensor_equations"]==8800 for s in g["signs"]),
            "Local homotopy, metric and three-form comparisons")
    return [base/"README.md"]+[base/sub/(name+ext) for sub,names in
            (("linear",("zero","symbol","trees")),("walker",("local","gauge","cubic")))
            for name in names for ext in (".py",".json",".md")]+[
        REV/("2026-12-13-spinor-block"+ext) for ext in (".py",".json",".md")]+[
        REV/("2026-12-13-"+name+".md") for name in
        ("cyclic-symbol","tree-rigidity","compact-cubic","local-transfer","flat-variation")]


def verify_relative_fifteen():
    t = ROOT/"explore/sugra-11d-qme/curvature-coupling/third-order"
    base = t/"uniqueness"
    b,x,s,v = [read(base/(name+".json")) for name in ("bounds","integrated","six","top")]
    require([sum(b[k]["euler_by_column"].values()) for k in ("M15","B20")]==[0,-1]
            and b["B20"]["degrees"]["5"]==36774 and [e["rank"] for e in v]==[21,20],
            "Weight fifteen relative counts")
    dims = {(r["n"],r["w"]): r["quotient"] for r in x["rows"]}
    require([e["rank"] for e in s["rows"]]==[39,116,29] and dims[6,3]==113
            and dims[7,7]==235, "Six-slot ranks and pure form dimension")
    c = base/"relative12"
    rows = [json.loads(line) for line in (c/"result.jsonl").read_text().splitlines()]
    require([a["outgoing"] for a in rows]==[1255,6793,4530]
            and all(dims[7,a["forms"]]==a["dimension"]==a["outgoing"]+a["incoming"]
                    and a["incoming"]==dims[6,a["forms"]] for a in rows)
            and sum(dims[7,w] for w in (1,3,5,7))==12994, "Ordinary degree twelve vanishing")
    m = read(base/"penultimate.json")
    review = read(REV/"2026-12-13-penultimate.json")
    require(review["character_dimensions"]==[[773,219,21],[1297,240,20]], "Penultimate dimensions")
    for j,(name,degree,residue) in enumerate([("M15",4,2519),("B20",9,103694)]):
        p = m[j]
        proof = review["checks"][j]
        dims = [mult for r,k,costs,mult in b[name]["profiles"]
                if k==0 and r in (degree-1,degree,degree+1) and max(costs)<=2]
        require(sorted(dims)==sorted(review["character_dimensions"][j]) and p["minor"]==residue
                and p["outgoing"]==v[j]["rank"] and p["prime"]==review["prime"]==104729
                and p["dimension"]==b[name]["degrees"][str(degree)]==p["incoming"]+p["outgoing"]
                and p["incoming"]==proof["checked_jets"]==proof["checked_words"]
                and proof["sampled_minor"]==[81608,16891][j], "Penultimate kernels")
    return [base/f for f in ("minor5.txt","minor7.txt","penultimate.md","penultimate.py",
                              "penultimate.cpp","penultimate.json")]+[
        REV/("2026-12-13-penultimate"+ext) for ext in (".py",".md",".json")]+[
        t/"README.md",base/"README.md",base/"planar.py"]+[
        base/(name+ext) for name in ("bounds","integrated","six","top") for ext in (".json",".py")]+[
        base/(name+ext) for name in ("six","top") for ext in (".md",".cpp")]+[
        c/name for name in ("README.md","forms.md","columns.json","seven.cpp","rank.py","result.jsonl")]


def verify_ordered_reductions():
    base = ROOT/"explore/line-defects/4d-cs-crossing/chambers"
    p,d,c,g = [read(base/(name+".json")) for name in ("path_ward","degree","color_rank","gaussian")]
    r,s,t = [read(REV/("2026-12-13-"+name+".json")) for name in ("Ward-path","Wilson-degrees","Ward-Gaussian")]
    require(p["counts"]["strict_sign"]==5460 and p["counts"]["weighted_terms"]==3648
            and r["determinants"]["6"]==[720,33572448] and r["wick"]["3"]["counts"]["1"]==266,
            "Wilson path derivative sums and chamber signs")
    require(d["fourth"]["rank"]==5 and d["fourth"]["graphs"]==681
            and all(n==h**2//4 and abs(int(v))==int(s["sample_absolute_determinants"][str(h)])>0
                    for h,n,v in d["nodes_order_size_determinant"])
            and s["natural_trace_tests"]==486 and s["paths"]["7"]["independent_colors"]==10
            and c["noncommutative_operator_tests"]==1120 and all(c["product_then_full_rank"][str(k)]==
                    [k*k-1,k*k+1] for k in range(2,9)), "All-order color rank and determining nodes")
    u,v=g["counts"],t["counts"]
    require(all(u[i]==v[i]==n for i,n in (("shapes",50),("all_orders",534),("adjacent",54),
                    ("parallel",3),("square",36))) and u["representatives"]==v["orbits"]==456
            and u["nonempty_chamber_data"]==v["surviving_geometric"]==363
            and u["alternating_with_sample"]==v["surviving_color"]==335
            and v["nonzero_span_minors"]==38224 and v["full_span_polynomial_coefficients"]==689,
            "Wilson Gaussian signs and square cancellations")
    return [base/(name+".md") for name in ("README","path-ward","degree","color-rank","gaussian")]+[
        base/(name+ext) for name in ("path_ward","degree","color_rank","gaussian") for ext in (".py",".json")]+[
        REV/("2026-12-13-"+name+ext) for name in ("Ward-path","Wilson-degrees","Ward-Gaussian")
        for ext in (".py",".md",".json")]


def verify_physical_eight():
    base = ROOT/"explore/sugra-11d-qme/curvature-coupling/superspace"
    d,t,l = [read(base/(name+".json")) for name in ("invariant","body","lift")]
    a,b = [read(REV/("2026-12-13-"+name+".json")) for name in ("spinor-orbit","stationary-lift")]
    require(d["groebner"]["pairs"]==118 and d["chart"]["affine_orbit"]==23
            and d["groebner"]["degrees"]==[[2,11],[3,7],[4,5],[5,2]]
            and sum(v for k,v in a["algebra"]["head_counts"])==119
            and a["stabilizer"]["curvature_rank"]==d["anomaly"]["image_rank"]==14
            and d["anomaly"]["tr4_terms"]==219 and d["anomaly"]["difference_terms"]==0,
            "First physical correction and the spinor ideal")
    require(t["curvature"]["entries"]==11*11*d["anomaly"]["flux_basis"]==39930
            and t["curvature"]["both_nonempty"]==1680 and t["clifford"]["lower_volume"]==1
            and len(t["clifford"]["fierz_support"])==11 and t["normalization"]["cubic"]=="-1/6"
            and t["normalization"]["beta"]==["-1/192","1/768"], "Component descent")
    require(len(l["prolongations"])==b["prolongation_rows"]==9 and
            l["prolongations"][-1]==[8,2674100,14780480,6235515] and
            all((x["metric"],x["gravitino"],x["form"])==([55,11],[320,32],[120,45,10,1])
                for x in l["symbols"]+b["null_frame_symbols"][1:])
            and b["grading"]["witness_mass2_ghost_resolution"]==[[16,0,0],[16,0,32],[16,0,10]]
            and b["shift"]["ten_vacua_nonzero_coefficient"]==-1352605460594688000,
            "Physical antifield resolution and finite spinor shift")
    require(Fraction(3483648,24**3 * 4 * 256)==Fraction(63,256), "Oscillatory calibration")
    return [base/"README.md"]+[base/(name+ext) for name in ("invariant","body","lift")
            for ext in (".py",".json",".md")]+[
        REV/("2026-12-13-"+name+ext) for name in ("spinor-orbit","stationary-lift")
        for ext in (".md",".py",".json")]+[
        REV/("2026-12-13-"+name+".md") for name in ("stationary-body","first-curvature")]


def verify_five_spokes():
    base = ROOT/"explore/taxonomy/10d-order-four"
    p = read(base/"four.json")
    q = read(REV/"2026-12-13-five-spokes.json")
    d = p["dense"]
    require(p["operators"]["plans"]=={"general":132,"tight":123}
            and p["signs"]=={"test_permutations":2128,"contracted_pairs":5084}
            and p["periodic"]["exact_rational_checks"]==861 and q["hit_signs"]==27474
            and q["uniform"]==81 and len(d["sources"])==14 and d["sources"]==q["sources"],
            "Path signs and word order")
    require(d["bare"]==q["ordinary"]["directed"]=="16438431257/15362887680000000"
            and d["first"]==q["ordinary"]["inputs"] and sum(map(len,d["first"]))==25
            and len(d["heavy"])==13 and d["heavy"]==q["heavy"]
            and sum(map(Fraction,d["heavy"]))==Fraction(-1700922566543,2633637888000000)
            and d["curvature"]==q["heavy_sum"]==str(sum(map(Fraction,d["heavy"]))),
            "Dense ordered colour contraction")
    return [base/f for f in ("README.md","ward.md","path.py","four.py","four.json")]+[
        REV/("2026-12-13-five-spokes"+e) for e in (".md",".py",".json")]


def verify_k5_three():
    base = ROOT/"explore/circuit-general/six-loop-three-dimensions/general"
    review = read(REV/"2026-12-13-k5-three.json")
    test = review["tests"]
    require(test["comparisons"]==972 and test["cases"]==54 and test["nonzero"]==809
            and test["no_parents"]==[15,17,45,46], "K5 original edges")
    for j,name in enumerate(("rank","dipole")):
        r = read(base/(name+".json"))
        require(r["prime"]==1000003 and r["channels"]==["1","z3","z5"] and r["nodes"]==683834
                and r["supported"]==518124 and r["labelled"]==sum(t["orbit"] for t in r["cases"])==4680
                and len(r["cases"])==r["ordered_lengths"]==54
                and r["no_cotree_parent"]==test["no_parents"], "K5 family size")
        determinants = []
        for t in r["cases"]:
            (a,b,c),(d,e,f),(g,h,i) = t["coefficients_mod_p"]
            det = (a*(e*i-f*h)+b*(f*g-d*i)+c*(d*h-e*g))%r["prime"]
            require(det==t["determinant"] and det!=0, "K5 channel rank")
            determinants.append(det)
        require(test["rank_tests"][j]==dict(checked=54,minimum=min(determinants),
                maximum=max(determinants)), "K5 independent rank")
        if j==0:
            for record in review["exceptional"]["records"]:
                t = r["cases"][record["index"]]
                require(record["lengths"]==t["lengths"] and record["rows"]==[
                    [n]+v for n,v in zip(t["polynomial_nonzero_counts"],t["coefficients_mod_p"])],
                    "K5 exceptional type")
    return [base/f for f in ("README.md","rank.cpp","rank.py","rank.json","dipole.json")]+[
        REV/("2026-12-13-k5-three"+e) for e in (".md",".py",".cpp",".json")]


def verify_tensor_six():
    base = ROOT/"explore/five-d-cs-costello/order-six/tensor"
    p,q,r = (read(base/(x+".json")) for x in ("components","rank","even"))
    a,b = (read(REV/("2026-12-13-"+x+".json")) for x in ("tensor","tensor-odd"))
    require(p["independent_determined_coordinates"]==20 and p["add_unknown_to_column_zero"]==[2,4,6]
            and len(p["rows"])==7 and all(len(v)==4 for v in p["rows"])
            and a["coefficient_tests"]==3528 and a["signs"]["positive_count"]==23
            and Fraction(a["signs"]["smallest_lower_bound"])>0, "Combined sixth-order coordinates")
    w = q["witness"]
    require([w["prime"],w["color_momentum_rank"],w["determinant"]]==[1000000007,23,612815597]
            and len(w["graphs"])==23 and a["wick"]==dict(prime=1000003,rank=23,minor=307281,assignments=1104)
            and [[q["colors"][k]["records"]]+q["colors"][k]["ranks"]
                 for k in ("six","four_square","four_pair","four")]==a["dimensions"], "Sixth-order rank")
    require(r["bounds_h_even_odd"][:3]==b["permutations"]["first_three"]==[[1,2,1],[2,8,4],[3,23,12]]
            and sum(x[1] for x in r["theta_by_odd_count"])==128 and b["fifth_word_comparisons"]==1260
            and b["support_after_stripping_one_odd_factor"]==[[[],210],[[2],230],[[2,4],24],[[4],36]],
            "Marked fifth-order reconstruction")
    return [base/"README.md",base.parent/"README.md",base/"even.md"]+[
        base/(name+e) for name in ("rank","components","even") for e in (".py",".json")]+[
        REV/("2026-12-13-"+name+e) for name in ("tensor","tensor-odd") for e in (".md",".py",".json")]


def verify_annular():
    base = ROOT/"explore/twisted-holography-N4/annular-ward"
    w,q = (read(base/(name+".json")) for name in ("ward","quadratic"))
    a,b = (read(REV/("2026-12-13-annular-"+name+".json")) for name in ("heat","quadratic"))
    require(w["relative_units"]["raised_spinor"]==a["fibre"]["raised_coefficient"]=="1/64"
            and w["heat_bridges"]==343 and w["seam"]["geometric_graphs"]==25
            and a["normal"]["seams"]==49 and a["tangent"]["three_faces"]=="-1/8"
            and a["tangent"]["equal_upper_not_required"], "Marked annulus heat")
    rows = b["pinned_superfield"]["rows"]
    require(len(rows)==25 and sum(bool(v) for v in rows.values())==q["triangle"]["nonzero_marks"]==13
            and b["pinned_superfield"]["rank"]==8 and b["resolved_normal"]["laurent_equalities"]==4096
            and q["lift"]==dict(koszul_basis=64,odd_commutator_checks=384)
            and q["translation"]["mark_checks"]==75 and q["triangle"]["ordered_terms"]==420,
            "Annular quadratic sources")
    return [base/f for f in ("README.md","contact.md","ward.py","ward.json",
                             "quadratic.md","quadratic.py","quadratic.json")]+[
        REV/("2026-12-13-annular-"+name+e) for name in ("heat","quadratic")
        for e in (".md",".py",".json")]


def verify_punctured_annulus():
    base = ROOT/"explore/twisted-holography-N4/annular-ward"
    x = read(base/"backreaction.json")
    y = read(REV/"2026-12-13-annular-source.json")
    require(x["link"]==dict(unit_residue=1,multipole_pairings=4096)
            and x["brackets"]==dict(pairs=5184,nonzero=4217,tangent_top=1350,with_normal_derivative=4167,
                                    translations=15552)
            and all(x["trace"][str(i)]["pairs"]==i**4 for i in range(2,7)), "Punctured charge")
    require(y["normal"]==dict(cech_minors=9,real_frame="8*I",radial_shells=9)
            and y["tangent"]==dict(bilinear_tests=625,coefficient_per_rank="1/64")
            and Fraction(-1)*Fraction(-1,2)*(-1)*Fraction(-1,4)*Fraction(1,2)*2*Fraction(1,8)==Fraction(1,64),
            "Link orientation and normalization")
    return [base/("backreaction"+e) for e in (".md",".json",".py")]+[
        REV/("2026-12-13-annular-source"+e) for e in (".md",".json",".py")]


def verify_horizontal():
    base = ROOT/"explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms"
    x = read(base/"injection.json")
    y = read(REV/"2026-12-13-constant-forms.json")
    require(x["prime"]==104729 and y["prime"]==1000003
            and [t["rank"] for t in x["systems"]]==y["small_ranks"]+[y["sixth_rank"]]==[32,1024,5120,24448]
            and x["equality_rank"]==y["conserving_rank"]==384 and y["determinant"]==333421
            and y["joint"]==x["combined_columns"]==x["combined_rank"]==73728, "Horizontal sectors")
    return [base/f for f in ("README.md","injection.json","injection.py")]+[
        REV/("2026-12-13-constant-forms"+e) for e in (".md",".json",".py")]


def verify_half_plane():
    base = ROOT/"explore/circuit-general/topological/boundary-four"
    x = read(base/"weights.json")
    review = read(REV/"2026-12-13-half-plane.json")
    for i,(total,nz,reps,integrated,denominator) in enumerate((
            (2,2,1,1,2),(36,28,4,2,24),(1728,536,26,14,48),(160000,89136,256,145,23040)),1):
        p,q = x["orders"][str(i)],review["orders"][str(i)]
        for key,n in zip(("ordered","nonzero_ordered","orbits","raw_denominator"),
                         (total,nz,reps,denominator)):
            require(p[key]==q[key]==n,"Boundary graph counts")
        require(q["graphs"]==p["counts"]["integral"]==integrated
                and sum(p["counts"].values())==reps
                and i**i*(i+1)**i==total and p["omission_defects"]>0, "Harmonic boundary product")
    require(q["determinant_checks"]==7635840 and q["simplices"]==11070
            and p["integral_nonzero"]==121 and p["associator_equal_terms"]==2802
            and x["weights"]["01012323"]["raw"]=="17/1440"
            and x["weights"]["03143523"]["raw"]=="-17/23040", "Fourth-order boundary calculation")
    return [base.parent/"REPORT.md"]+[base/f for f in (
        "README.md","angular.py","certify.py","check.py","prepare.py","product.py","simplex.cpp",
        "volumes.md","volumes.txt","weights.json")]+[
        REV/("2026-12-13-half-plane"+ext) for ext in (".md",".py",".json")]


def verify_third_paper():
    base = ROOT/"papers/III_holography"
    folder = base/"verification"
    files = [folder/(s+".json") for s in ("build","render-check","link-rebuild")]
    build,layout,links = map(read,files)
    for n,pages,under,words in (("main",44,4,23770),("supplement",50,3,28355)):
        pdf = base/(n+".pdf")
        files += [pdf, base/(n+".tex"), base/(n+".bbl")]
        require(build[n]["pages"] == layout["pages"][n] == pages
                and build[n]["underfull"] == under
                and all(build[n][key] == 0 for key in ("unknown_repository_key","overfull",
                        "errors","multiply_defined","undefined","unresolved_supplement"))
                and digest(pdf) == layout["pdf_sha256"][pdf.name]
                and layout["layout_check"][n] == dict(extracted_words=words,
                    outside_media_box=[],unresolved_or_missing=[]), "Third paper layout")
    require(links["pinned_source_commit"]=="c7cccfbe09873fe41f22065c0f54441239bae3a7"
            and links["unique_targets"]==len(set(links["targets"]))==98
            and links["link_counts"]==dict(main=83,supplement=52)
            and all((ROOT/s).is_file() for s in links["targets"]), "Third paper targets")
    for title,names in (("main",("coherent_lift","quantum_brane","physical_curvature")),
                        ("supplement",("coherent_lift_supplement","quantum_brane_supplement",
                            "stationary_supplement","metric_transfer_supplement","cycle_supplement"))):
        tex=(base/(title+".tex")).read_text()
        for name in names:
            require(tex.count(r"\input{sections/"+name+"}")==1, name)
            files.append(base/"sections"/(name+".tex"))
    return files+[base/p for p in ("story.json","build.sh","verification/revision.py","README.md",
        "references.bib","repo_links.tex","sections/general_flavour_cohomology.tex")]+[
        REV/("2026-12-13-paper3-"+s+".md") for s in ("sections","transfer")]


def verify_half_plane_five():
    base = ROOT/"explore/circuit-general/topological/boundary-four/fifth"
    x=read(base/"weights.json")
    blocks=read(base/"blocks.json")["5"]
    y=read(REV/"2026-12-13-half-plane-five.json")
    v=x["order_5"]
    w=x["weights"]
    require(len(w)==v["orbits"]==3570 and v["ordered"]==y["orders"]["ordered"]==30**5
            and v["nonzero_ordered"]==y["orders"]["nonzero_ordered"]==8644192
            and v["counts"]["integral"]==sum(z["direct"] for z in blocks)==2185
            and v["integral_nonzero"]==sum(z["nonzero"] for z in blocks)==1062
            and v["associator_equal_terms"]==11860 and v["omission_defects"]==9814
            and v["plane_monomials"]==2112, "Five harmonic insertions")
    from math import gcd
    for i,group in enumerate(y["groups"]):
        entries=[Fraction(row["raw"]) for code,row in w.items()
                 if row["method"]=="integral" and sum(c>="2" for c in code)==4+i]
        unit=Fraction(group["unit"])
        ratios=[z/unit for z in entries]
        require(len(entries)==group["direct"] and sum(map(bool,entries))==group["nonzero"]
                and all(q.denominator==1 for q in ratios)
                and gcd(*(q.numerator for q in ratios))==1 and unit==Fraction(1,46080),
                "Sharp common denominator by aerial loop count")
    r=y["boundary"]
    require(r["simplices"]==156902 and r["survivors"]==72173
            and r["cancelled"]==r["odd_block"]==281
            and sum(a["direct"] for a in blocks if any(n%2 for n in a["ranks"]))==281
            and all(not a["nonzero"] for a in blocks if any(n%2 for n in a["ranks"])),
            "Odd circulation blocks")
    return [base/f for f in ("README.md","blocks.json","blocks.md","blocks.py","check.py",
            "graph.py","integrate.cpp","volumes.txt","weights.json")]+[
            REV/("2026-12-13-half-plane-five"+ext) for ext in (".md",".py",".json")]


def verify_paired_rank():
    base=ROOT/"explore/five-d-cs-costello/order-six"
    panel=read(REV/"2026-12-13-planar-six.json")
    phase=read(base/"planar/phase.json")
    require(phase["ribbon_tests"]==panel["counts"]["planar_orientations"]==136
            and phase["k7_minus_k6"]==["50851/40824000","-130727/1114767360"]
            and len(panel["details"])==69 and panel["counts"]["mixed_rows"]==405
            and Fraction(panel["sharpened"])==Fraction(354929,11059200) < Fraction(1,31),
            "Planar odd orders and harmonic bound")
    pairs=read(REV/"2026-12-13-paired.json")
    solved=read(base/"paired/formula.json")
    double=read(base/"paired-extra/double_lower.json")
    proof=read(base/"paired-extra/shift.json")
    best=read(base/"paired-extra/optimum.json")
    require(solved["pending_constant_times_10_18"]==pairs["substitution"]["interval_10_18"]
            ==[467118164862854,467118164862855] and pairs["rank"]["graphs"]==4024
            and pairs["rank"]["modes"]==best["rows"]==9722
            and pairs["substitution"]["after"]==9528 and pairs["four_loop"]["placements"]==5500
            and pairs["four_loop"]["witnesses"]==double["checks"]["point_checks"]+solved["checks"]["point_checks"]==903
            and double["checks"]["scalar_orbits"]+solved["checks"]["scalar_orbits"]==5105371,
            "Antipodal momenta")
    data=base/"paired-extra/smaller.jsonl"
    lines=[json.loads(line) for line in data.read_text().splitlines()]
    require(proof["smaller"]["sha256"]==digest(data) and len(lines)==8977
            and len({(i,tuple(w)) for i,w,z in lines})==len(lines)
            and len({i for i,w,z in lines})==3969
            and [sum(j in dict(z) for _,_,z in lines) for j in (2,4,6)]==[8931,8201,69]
            and [q["deleted"] for q in best["solutions"]]==[745,744,744,744]
            and proof["optimum"]["contenders"][0][0]==best["rows"]-len(lines)==745,
            "Joint rank subtraction")
    return [base/"README.md"] + [
        base/folder/(name+"."+ext) for folder,items in (
            ("paired",("contacts","formula","independence","quadratic_all")),
            ("paired-extra",("double_four","double_lower","shift","optimum")),
            ("planar",("phase","detector","squares","obstruction","volume")))
        for name in items for ext in ("py","jsonl" if name in ("double_four","quadratic_all") else "json")
    ] + [base/f for f in ("paired/README.md","paired/pending.jsonl","paired/short.jsonl",
        "paired-extra/double.md","paired-extra/optimum.md","paired-extra/shift.md",
        "paired-extra/smaller.jsonl","planar/README.md")]+[
        REV/("2026-12-13-"+n+"."+t) for n in ("paired","planar-six") for t in ("py","json","md")
    ]+[REV/"2026-12-13-paired.cpp"]


def verify_aligned():
    base=ROOT/"explore/five-d-cs-costello/order-six"
    p=read(base/"aligned/evaluate.json")
    q=read(REV/"2026-12-13-aligned.json")
    data=[json.loads(l) for l in (base/"aligned/wheel.jsonl").read_text().splitlines()]
    require([r[0] for r in data]==[r[0] for r in read(base/"six-core/two.json")["383"]["rows"]]
            and len(data)==q["stats"]["cases"]==405 and q["stats"]["summands"]==34956
            and min(map(int,q["twice_margins"]))>0 and sum(q["twice_margins"].values())==5670
            and sum(5 in dict(pair) for _,pair in data)==q["channels"]["1,3,5"]==389,
            "Aligned wheel comparison")
    require(set(p["polynomial"])==set(p["original_values"])=={"383","384","385"}
            and all(len(v)==24 for v in p["original_values"].values())
            and p["shifted_increment"]==q["shifted_increment"] and not p["full_i6_computed"],
            "Aligned momentum and colour tables")
    old=read(base/"paired-extra/shift.json")["finite"]
    for rank,v in p["shifted_increment"].items():
        require(len(v)==3 and [Fraction(x)+Fraction(y) for x,y in zip(old[rank],v)]
                ==list(map(Fraction,p["shifted_finite"][rank])), "Aligned finite part")
    rest=[(i,z) for i,w,z in map(json.loads,(base/"paired-extra/smaller.jsonl").read_text().splitlines())
          if i!=383]
    require(len(rest)==p["remaining"]==8975 and len({i for i,z in rest})==p["remaining_graphs"]==3968
            and sum(6 in dict(z) for i,z in rest)==68, "Remaining assignment counts")
    return [base/"aligned"/f for f in ("README.md","evaluate.py","evaluate.json","wheel.py","wheel.jsonl")
            ]+[REV/("2026-12-13-aligned"+e) for e in (".md",".py",".json")]


def verify_strict_primitive():
    base=ROOT/"explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms"
    columns=read(base/"ward.json")
    dims=read(base/"dimensions.json")["rows"]
    review=read(REV/"2026-12-13-strict-primitive.json")
    sizes=[31,1798,497,6940,585,2949,67,80]
    require([v["dimensions"] for v in dims]==review["characters"]["dimensions"]
            and [v["quotient"] for v in dims]==sizes==[v["rank"] for v in columns["rank_certificates"]],
            "Differentiated primitive dimensions")
    data=columns["positive_current_primitive"]
    require([v["forms"] for v in data]==[1,3,5,7]
            and sum(v["equations"] for v in data)==12762
            and all(len(v["numerators"])==v["rank"]==sizes[v["vectors"]]
                    and sum(map(bool,v["numerators"]))==v["nonzero"] for v in data),
            "Strict primitive")
    tests=review["evaluation"]
    require(len(tests["ward_terms"])==20 and all(len(row)==7 and all(row)
            and sum(row)%tests["ward_prime"]==0 for row in tests["ward_terms"]),
            "Constant action")
    old=read(base.parent/"result.json")["cycles"]
    require(len(tests["cycles"])==2 and tests["cycles"][0]["terms_over_60"]==[-7680,11136]
            and all(1008*sum(v["terms_over_60"])==v["normalized"]==w["third_order_value"]
                    for v,w in zip(tests["cycles"],old)), "Strict primitive against both cycles")
    a=read(base/"reverse.json")
    t=a["6"]["three_systems"]
    b=read(base/"detectors.json")
    require([a[i]["rank"] for i in ("2","4","6")]==[32,1022,24083]
            and t["joint_rank"]==885 and t["tests"]==64 and a["6"]["remaining_rank"]==1056
            and [(r["two_forms"],r["terms"]) for r in b["probes"]]==[(3,120),(5,326)]
            and b["curvature"]==tests["cycles"][0]["normalized"]==3483648,
            "Reverse constant action and higher probes")
    return [base.parent/"README.md",base/"README.md",base/"symbols.cpp",base/"ward.cpp"]+[
        base/(stem+"."+ext) for stem in ("ward","reverse","detectors","dimensions")
        for ext in ("py","json","md") if (stem,ext)!=("dimensions","md")]+[
        REV/("2026-12-13-strict-primitive."+ext) for ext in ("py","cpp","json","md")]


def verify_streamed_periods():
    base=ROOT/"explore/circuit-general/bulk3-angular/wagner"
    files=[base/f for f in ("blocks.py","cascade.py","moments.py","streamed.py",
           "double_check.py","double_check.json","double.md")]+[base.parent/"path_bare.py"]+[
           REV/("2026-12-13-wagner-stream"+e) for e in (".md",".py")]
    files.extend(REV/("2026-12-13-wagner-packing"+e) for e in (".py",".json"))
    packed=read(REV/"2026-12-13-wagner-packing.json")
    require([(u["index"],u["edges"],u["placement"],u["rows"]) for u in packed]
            == [(368,12,0,168188),(383,11,0,77561),(383,11,1,77561)] and
            all(u["rows"]==sum(k[1] for k in u["bins"]) and
                u["source"]==read(base/f"{u['index']}.json")["scalar_sha256"] for u in packed),
            "Both packed widths and placements")
    a=read(base/"double_check.json")
    require(a["angular"]["cases"]==108 and a["minus_two"]["coordinates"]==19272
            and a["minus_two"]["rows"]==56767, "Signed radial moments")
    for index,n,endpoints,total,floor in (
            (392,1760889,9504807,34227726,-110140158454598979),
            (354,1253715,4340151,16900464,-68955874431958346),
            (405,1359627,5551434,21712468,-35370774509739150),
            (396,1817415,4477872,16561977,61359042216329315),
            (368,168188,813029,3672700,-163805863010076216),
            (383,77561,660404,2731075,-72348333381906084),
            (357,293028,510196,3117466,-23632171555821648),
            (322,95490,463783,1838250,11111157491026041),
            (400,317979,403484,2459736,203100962939939319),
            (335,101834,967070,4994396,-3935130565123377),
            (330,275794,2230808,8869314,-344596099041957274),
            (375,480257,2587449,10801254,31076684424002291),
            (370,103604,973437,5027305,2534800792856620),
            (334,107983,1358516,5328927,149259098759465452),
            (336,275931,2321198,10436154,109195044877219712),
            (378,112279,1426058,7438368,104632315453731843),
            (363,239219,4993456,23920693,-220167311316585366),
            (393,321477,5183740,23522139,-37706909785086194),
            (398,1320555,3796848,15735947,419700482742340967),):
        files.extend((base/f"{index}.json",REV/f"2026-12-13-wagner-stream-{index}.json"))
        p=read(files[-2])
        q,=read(files[-1])["rows"]
        v,t=q["source"],q["terminal"]
        require(q["index"]==p["index"]==index and v["calls"]==({363:500,393:500,368:500,383:1000,378:1000,336:2500,334:2500,370:2500,375:2500,330:2500,335:2500,400:500,322:2500,357:500}.get(index,1250))
                and v["minimum"]>0
                and v["digest"]==p["scalar_sha256"] and p["scalar_terms"]==v["terms"]==n
                and t["triple_margin"]>0 and t["least_paired_sum"]>=-2
                and t["counts"]==p["sectors"] and sum(t["counts"].values())==p["terminal_terms"]==total
                and sum(x[1] for x in t["endpoints"]["counts"])==p["endpoint_terms"]==endpoints
                and p["endpoint_terms"]==sum(z["count"] for z in p["endpoint_files"]),
                "Streamed terminal geometry")
        require(p["products_sha256"]==q["products"]["digest"]
                and p["endpoint_plane_sha256"]==q["endpoints"]["digest"]
                and p["plane_sha256"]==q["plane_digest"]
                and p["two_point"]==q["direct"]["channels"] and p["channels"]==q["channels"]
                and q["floor_at_10_28"]==str(floor), "Streamed integrated periods")
    return files


def verify_handle():
    base=ROOT/"explore/twisted-holography-N4/annular-handle"
    p=read(base/"checks.json")
    j=read(base/"reconstruct.json")
    y=read(REV/"2026-12-13-annular-handle.json")
    q=read(REV/"2026-12-13-annular-jets.json")
    require(p["weights"]==["2/3","1/3"] and p["simplex_moments"]==289
            and p["zero_near_ribbon"] and p["ribbon_terms_after_tracelessness"]==960
            and len(p["channels"])==12, "Annular heat ordering")
    for row in p["channels"].values():
        v=row["far"]
        if v:
            require(len(v)==8 and all(v["1 "+t[2:-4]]==6*a for t,a in v.items()
                    if t.startswith("0 ")), "Far trace ratio")
    require(p["channels"]["++--"]["far"]["1 FXYZ"]==-6
            and [r["rank"] for r in y]==[2,3,4]
            and all(r["ratio"]==r["rank"]**2+6 for r in y)
            and sum(r["ordered_entries"] for r in y)==54802, "Colour completeness")
    require(sum(v["ward_triples"] for v in j)==130884 and len(j)==9
            and [r["order"] for r in q]==list(range(1,7))
            and sum(r["undifferentiated"] for r in q)==5643
            and sum(r["translated"] for r in q)==13500
            and sum(r["translated_nonzero"] for r in q)==3072, "Absolute Ward recursion")
    for v,r in zip((x for x in j if x["m"]==0),q):
        require(v["ordered_pairs"]==r["undifferentiated"]
                and v["ordered_nonzero"]==r["undifferentiated_nonzero"],
                "Derivative-free agreement")
    return [base.parent/"annular-ward/README.md"]+[base/s for s in (
        "README.md","check.py","checks.json","ward.md","reconstruct.py","reconstruct.json")]+[
        REV/("2026-12-13-annular-"+s+e) for s in ("handle","jets") for e in (".md",".py",".json")]


def verify_half_plane_cuts():
    base=ROOT/"explore/circuit-general/topological/boundary-four/articulation"
    a=read(base/"result.json")
    b=read(base/"angles.json")
    s=a["checks"]
    require(s["cuts"]==s["swaps"]==715 and s["mixed_tests"]==254 and s["petal_tests"]==120
            and s["nonzero_cuts"]==10 and sum(a["rank_two_pair_magnitudes"].values())==101,
            "Aerial articulation controls")
    require(sum(b["orbit_counts"].values())==27 and b["ordered_angle_tests"]==54
            and b["star_and_chain_tests"]==342 and b["double_insertion_010212"]=="1/288",
            "Lifted angular insertions")
    x=read(base.parent/"weights.json")["weights"]
    y=read(base.parent/"fifth/weights.json")["weights"]
    require(Fraction(x["031223"]["raw"])==Fraction(-1,48)
            and Fraction(y["0314232645"]["raw"])==Fraction(-1,46080), "Reciprocal witnesses")
    return [base/f for f in ("README.md","factor.py","result.json","angles.md","angles.py",
            "angles.json")]+[REV/"2026-12-13-articulation.md"]


def verify_prism_words():
    base=ROOT/"explore/five-d-cs-costello/order-six/aligned-currents"
    a=read(base/"word.json")
    b=read(base/"sharp.json")
    c=read(base/"local.json")
    d=read(REV/"2026-12-13-aligned-currents.json")
    require(c["diagonals"]==d["support"]["diagonals"] and c["powers_before_moments"]==
            d["support"]["powers"]==1499 and sum(c["diagonals"].values())==3142
            and d["cotrees"]["hits"]=={"-1":32,"0":32,"1":10,"2":1}, "Raw prism words")
    require(d["first"]==114 and d["shifted"]["by_dimension"]=={"15":3357,"19":1,"25":2}
            and d["shifted"]["stats"]["summands"]==663033 and a["periods"]==405+3357
            and min(d["shifted"]["subset_minima"].values())>0, "Shifted angular integrals")
    for g in ("383","384","385"):
        rows=a["graphs"][g]
        require(len(rows["edges"])==19 and len(rows["first"])==2 and
                all(len(row)==19 and all(len(v)==3 for v in row) for row in rows["first"])
                and all(b[g][i]["first_rank"]==(2 if g=="385" else 3) for i in ("0","1"))
                and all(Fraction(b[g][i]["determinant"]) for i in ("0","1","both")),
                "Original prism edges and sharpness")
    return [base/f for f in ("README.md","scalar.py","word.py","word.json","local.py",
            "local.json","sharp.py","sharp.json","derivative.py","derivative.json")]+[
            REV/("2026-12-13-aligned-currents"+ext) for ext in (".md",".json",".py")]


def verify_transverse_probe():
    base=ROOT/"explore/twisted-holography-N4/annular-handle/perpendicular"
    a=read(base/"checks.json")
    b=read(base/"tachyon.json")
    c=read(REV/"2026-12-13-annular-perpendicular.json")
    d=read(REV/"2026-12-13-annular-tachyon.json")
    require(a["ordered_residues"]==720 and len(a["operator_tests"])==9 and
            sum(r[2] for r in a["operator_tests"])==4320 and len(c["mass"])==24 and
            len(c["full_tag_ward"])==16 and sum(r["ghost_generators"] for r in
            c["full_tag_ward"])==600 and sum(r["mixed_half"] for r in
            c["full_tag_ward"])==3600, "Mixed trace and matrix-source Ward test")
    t=b["noncommuting"]
    require(b["words"]==9841 and b["monomials"]==165 and b["homotopies"]==1320
            and sum(r["matrix_entries"] for r in d["polarization"])==1485 and
            Fraction(t["determinant"])==Fraction(d["block"]["scaled_by_six"][-1],6**4)
            ==Fraction(2287,18) and int(t["ordered_control"])==d["block"]["fixed_word"][-1]==116,
            "Normal polynomial and symmetrized determinant")
    return [base/f for f in ("README.md","check.py","checks.json","tachyon.md",
            "tachyon.py","tachyon.json")]+[REV/("2026-12-13-annular-"+s+ext) for s in
            ("perpendicular","tachyon") for ext in (".md",".py",".json")]


def verify_four_inputs():
    base=ROOT/"explore/taxonomy/10d-order-four/lower"
    a=read(base/"check.json")
    b=read(REV/"2026-12-13-lower.json")
    require(a["classes"]==b["classes"]==4526 and a["full_determinants"]==78 and
            b["rings"]==[[a["ring"],a["automorphisms"]]]==[[8656,2]] and
            a["surviving"]==8 and a["colour_assignments"]==104,
            "Four-input census and labels")
    require(a["bare_before_antisymmetry"]==b["bare"]==["-1/438939648000000","0","0"]
            and [r["triple"] for r in a["entries"]]==[r["triple"] for r in b["moments"]]
            and len(b["moments"])==5 and len(a["minors"])==10 and a["minors"]==b["minors"]
            and all(Fraction(v) for v in a["minors"].values())
            and Fraction(a["minors"]["123"])==Fraction(1989157,6975291148728401326296268800000000000),
            "Thirteen-edge moment comparison")
    return [base/f for f in ("README.md","check.py","check.json","wheel_word.py")]+[
            REV/("2026-12-13-lower"+ext) for ext in (".md",".py",".json")]


def verify_five_paper():
    base=ROOT/"notes/5d-cs-all-orders"
    v=base/"verification"
    a=read(v/"source-claim-build.json")
    b=read(v/"source-claim-render.json")
    c=read(v/"six-table.json")
    d=read(REV/"2026-12-13-five-cubics.json")
    require(a["pages"]==b["pages"]==len(b["extracted_words"])==33 and
            a["pdf_sha256"]==b["pdf_sha256"]==digest(base/"paper.pdf") and
            not any(a[k] for k in ("errors","overfull","undefined","multiply_defined",
                                   "missing_characters")) and b["internal_links"]==155 and
            len(b["archive_sha256"])==9 and
            all(digest(ROOT/p)==h for p,h in b["archive_sha256"].items()), "Five-dimensional build")
    require(d["support"]["counts"]==dict(modes=532,nonzero=432,before=3570572,collected=418530)
            and d["assembly"]["trees"]==["14","-4"] and
            d["phase"]["rank_4_lower_and_5_upper"]==["151561/7484400","-1819637/47900160"]
            and d["constant"]["order_six"]=="-1/720", "Cyclic coefficient and logarithm")
    s=d["sixth"]
    require(s["typeset_entries"]==c["rational_entries"]==56 and s["theta_entries"]==1548
            and s["trace_tests"]==6 and s["cyclic"]==["64","-88","-152","0"]
            and s["dimension"]==c["independent_coordinates"]-len(c["undetermined_powers"])==20
            and c["table_sha256"]==digest(base/"sections/six_table.tex"), "Sixth-order table")
    return [base/f for f in ("Makefile","README.md","build.sh","paper.pdf","paper.tex",
            "checks/six_table.py","checks/render.py","sections/higher_coefficients.tex",
            "sections/six_table.tex","sections/verification.tex")]+[v/f for f in
            ("source-claim-build.json","source-claim-render.json","six-table.json",
            "latex-build.log")]+[REV/("2026-12-13-five-cubics"+e) for e in (".md",".py",".json")]


def verify_single_ghost():
    base=ROOT/"explore/taxonomy/10d-order-four/lower/single"
    a=read(base/"result.json")
    b=read(REV/"2026-12-13-lower-single.json")
    require(a["parents"]==b["parents"]==50 and a["nonzero"]==b["active"]==32
            and a["terms"]==b["terms"]==1435696 and b["controls"]==96
            and a["total"]==b["total"]==["-319793767/5431878144000","4073/83825280","0"]
            and Fraction(a["total"][0])+Fraction(a["total"][1])*
            (sum(Fraction(1,r**3) for r in range(1,5))+Fraction(1,32))==Fraction(a["upper"])<0,
            "Four-loop square on a single ghost")
    return [base/f for f in ("README.md","compute.py","colour.py","result.json")]+[
            REV/("2026-12-13-lower-single"+ext) for ext in (".md",".py",".json")]


def verify_unmarked():
    base=ROOT/"explore/twisted-holography-N4/annular-handle/unmarked"
    a=read(base/"checks.json")
    b=read(base/"product.json")
    c=read(REV/"2026-12-13-annular-unmarked.json")
    d=read(REV/"2026-12-13-annular-product.json")
    g=[v for k in ("handle","planar") for v in c[k].values()]
    require(sum(v["placements"] for v in g)==16 and all(v["nonzero"]==0 for v in g)
            and [sum(sum(t["insertions"].values()) for t in a[k])
                 for k in ("normal_and_tangent","zero_flux")]==[406205,113815],
            "Homogeneous unmarked vanishing")
    require(len(d["maximal"])==14 and len(d["gaussian"])==6
            and len(d["cycle_determinants"])==9 and len(d["direct"])==6
            and all([0,-4*n,0,-4*n,0]==rest for n,*rest in d["direct"])
            and all([0,-4*int(n),0,-4*int(n),0]==v for n,v in b["matrix_units"].items()),
            "Ordered charged product checks")
    for r in d["maximal"]:
        m=r["m"]
        h=m//4
        if m%4 in (1,2):
            require(r["values"]==[factorial(2*h)//(h+1)*
                    ((-1)**i if m%4==1 else i%2) for i in range(m+1)],"Extremal rim")
    return [base/f for f in ("README.md","check.py","checks.json","product.md",
            "product.py","product.json")]+[REV/("2026-12-13-annular-"+s+ext) for s in
            ("unmarked","product") for ext in (".md",".py",".json")]


def verify_unaligned():
    base=ROOT/"explore/five-d-cs-costello/order-six/unaligned"
    a=read(base/"evaluate.json")
    b=read(REV/"2026-12-13-unaligned.json")
    p=b["periods"]
    require(p["steps"]==8305 and p["periods"]==640 and p["source_columns"]==22 and
            p["source_rank"]==p["scalar_rank"]==4 and p["leaves"]==
            dict(star=5641,m0=1812,d0=2603,mixed=4153),"Unaligned period reductions")
    require(b["shuffle"]["rank"]==162 and len(b["shuffle"]["target"])==128 and
            p["bounds"]["least_positive_lower_times_10^24"]==1240172269729331,
            "Unaligned weight four and interval proof")
    require([[int(k),v] for k,v in p["bounds"]["original_divided_by_64"].items()]
            ==a["original_signs"]==[[0,-1],[2,-1],[4,-1],[6,0]] and a["remaining"]==8973
            and a["remaining_graphs"]==3967 and not a["full_i6_computed"],"Unaligned signs")
    return [base/f for f in ("README.md","assemble.py","evaluate.json","ibp.py",
        "mixed_check.json","mixed_check.py","mzero.json","mzero.md","mzero.py",
        "mzero_triangles.py","one.jsonl","one.md","one.py","one_beta.py","one_bounds.py",
        "periods.jsonl","route.txt","star.json","star.py","weights.py")]+[
        REV/("2026-12-13-unaligned"+ext) for ext in (".md",".json",".py")]


def verify_rational_poles():
    base=ROOT/"explore/circuit-general/rational-pole-closure"
    a=read(base/"checks.json")
    m=read(base/"mixed.json")
    c=read(REV/"2026-12-13-rational-poles.json")
    w=read(base/"wilson/checks.json")
    j=read(base/"wilson/perpendicular/checks.json")["checks"]
    k=read(REV/"2026-12-13-wilson-jets.json")
    require(a["cycle"]["moments"]==165 and
            sum(s["size"] for r in a["double"] for s in r["checked"])==938 and
            [r["stopping_bound"] for r in a["double"]]==[5,6,5,6],"Rational pole tests")
    for i,n,v in (("59",433,8923),("286",640,6418),("383",405,6418)):
        require(m[i]["known"]==n and m[i]["low"]==c[i]["low"] and m[i]["box"]==c[i]["box"]
                and sum(m[i]["box"])==c[i]["volume"]==v,"Mixed cotree volumes")
    h=w["chambers"]
    require(h["four"]+h["five"]+sum(r["checked"] for r in h["connected"])==684 and
            sum(v["moments"] for v in w["moments"])==1728 and
            j["4 labelled chambers with jets"]==3024 and j["line derivative identities"]==3850
            and j["two-line insertion sums"]==889 and
            k==dict(angle_coefficients=31360,half_poles=780,shape_identities=10080),
            "Individual Wilson chambers")
    return [base/f for f in ("README.md","reduce.py","checks.py","checks.json","mixed.py",
            "mixed.json","wilson/README.md","wilson/checks.py","wilson/checks.json",
            "wilson/perpendicular/README.md","wilson/perpendicular/moments.py",
            "wilson/perpendicular/checks.py","wilson/perpendicular/checks.json")]+[
            REV/("2026-12-13-"+name+ext) for name in ("rational-poles","wilson-jets")
            for ext in (".md",".py",".json")]


def verify_first_level():
    base=ROOT/"papers/I_circuits"
    v=base/"verification"
    a=read(v/"first-level.json")
    d=read(REV/"2026-12-13-first-level.json")
    require(a["tests"]==len(a["rows"])==36 and
            a["accepted"]==sum(t["accepted"] for t in a["rows"])==300276 and
            a["classes"]==sum(sum(t["first_numerators"].values()) for t in a["rows"])==2792,
            "Attainable power intervals and cut tests")
    require([sum(t[k] for t in d) for k in ("classes","reroots","dual_gamma_checks","shift_ratios")]
            ==[10202,3110,470,8153] and d[-1]["first_levels"]=={"4":1} and
            d[-1]["alpha"]==[2,3,3,3,3,3,3] and d[-1]["value"]=="1/24","First-level formula")
    build=read(v/"build.json")
    render=read(v/"render-check.json")
    for name,n,l in (("main",50,375),("supplement",13,12)):
        r=render[name]
        require(build[name]==dict(errors=0,overfull=0,undefined=0,multiply_defined=0,pages=n)
                and r["pages"]==len(r["words_by_page"])==n and r["internal_links"]==l
                and r["outside_box"]==r["unresolved"]==0 and r["sha256"]==digest(base/(name+".pdf")),
                "Methods manuscript and coefficient supplement")
    require(digest(base/"generated/all_currents.tex")==digest(ROOT/"notes/methods-paper/generated/all_currents.tex"),
            "Unchanged printed coefficient table")
    return [base/f for f in ("README.md","main.pdf","supplement.pdf","preamble.tex","main.tex",
            "supplement.tex","sections/periods.tex","sections/discussion.tex","sections/implementation.tex",
            "sections/introduction.tex","sections/effective.tex","story.json","generated/all_currents.tex",
            "verification/first-level.json","verification/first-level.py","verification/build.json",
            "verification/render-check.json","verification/render.py")]+[
            REV/("2026-12-13-first-level"+ext) for ext in (".md",".json",".py")]


def verify_bipartite():
    base=ROOT/"explore/five-d-cs-costello/order-six/bipartite"
    a=read(base/"evaluate.json")
    r=a["audit"]
    s=read(base/"spoke.json")
    b=read(base/"bond.json")
    c=read(REV/"2026-12-13-bond.json")
    d=read(REV/"2026-12-13-bipartite-source.json")
    z=d["source"]
    t=d["physical"]
    require(r["targets"]==r["scalar"]["count"]==433 and r["splits"]==z["stars"]==902
            and z["continued"]==r["signed_convolutions"]==264 and
            z["laplacians"]+z["divergences"]==sum(r["negative_bonds"].values())==723 and
            z["leaves"]==r["positive_inputs"]==3405 and r["scalar"]["rank"]==t["scalar"]["rank"]==5
            and r["source_rank"]==t["kinematic"]["rank"]==3 and
            t["least_at_24"]==r["scalar"]["min_lower_scaled_1e24"]==1031341060879477,
            "Bipartite two-arm reductions")
    require([r["labelled_interior"],r["labelled_diagonal"],s["interior"]["labelled"],b["labelled"]]
            ==[643990,107204,1401172,322108] and [r["interior"]["count"],r["diagonal"]["count"],
            s["interior"]["orbits"],b["interior"]["count"]]==[42807,6945,88326,20811]
            and b["labelled"]==c["labelled"] and c["unused_identities"]==10025 and
            c["checks"]["vacant spoke"]==b["stars"]["count"]==8022 and
            c["checks"]["vacant diagonal"]==b["rings"]["count"]==3840 and
            s["audit"]["extra_equations"]==5007 and
            all(Fraction(x) for x in (s["interior"]["determinant"],b["positive_rank"]["det"],
                r["interior"]["minor"],r["diagonal"]["minor"],t["scalar"]["det"])),
            "Four six-point sectors")
    require(a["remaining"]==8971 and a["remaining_graphs"]==3966 and not a["full_i6_computed"]
            and a["original_signs"]==[[0,-1],[2,-1],[4,-1],[6,0]]
            and a["shifted_signs"]==[[2,1],[4,-1],[6,0]]
            and [v["rank"] for v in t["nine"]["ranks"]]==[4,3],
            "Signed two-arm subtotal")
    return [base/f for f in ("README.md","assemble.py","bond.json","bond.md","bond.py","bond.txt",
            "census.py","complete.py","diagonal.txt","direct.py","evaluate.json","interior.txt",
            "periods.jsonl","periods.py","reduce.py","spoke.json","spoke.md","spoke.py","spoke.txt")]+[
            REV/("2026-12-13-"+name+ext) for name in ("bond","bipartite-source")
            for ext in (".md",".py",".json")]+[REV/"2026-12-13-bipartite-k6.md"]


def verify_signed_spoke():
    base=ROOT/"explore/five-d-cs-costello/order-six/bipartite"
    a=read(base/"signed_spoke.json")
    b=read(REV/"2026-12-13-signed-spoke.json")
    require(a["labelled"]==386304 and a["orbits"]==sum(a["angular_edge"].values())==25706
            and a["signed_orbits"]==sum(v for k,v in a["angular_edge"].items() if int(k)<0)==869
            and a["checked_signed_orbits"]==826 and a["additional_equations"]==42771
            and a["signed_equations"]==1290 and Fraction(a["determinant"]) and
            a["floor_minimum_1e30"]==500331949082978623662 and
            b["count"]==sum(len(r) for r in b["pairs"].values())==35,"Two vacant spokes")
    return [base/("signed_spoke"+ext) for ext in (".md",".py",".json")]+[
        REV/("2026-12-13-signed-spoke"+ext) for ext in (".md",".py",".json")]


def verify_fusion_general():
    base=ROOT/"explore/iib-bcov/operator/fusion-general"
    a=read(base/"low.json")
    b=read(base/"star.json")
    c=read(REV/"2026-12-13-fusion-general.json")
    d=read(REV/"2026-12-13-fusion-star.json")
    require([t["waves"] for t in a]==[7,8,9] and [t["unlifted"] for t in a]==[3,2,0]
            and [int(t["gradient"]["minor"]) for t in a]==[288,11943936,-122305904640],
            "Fusion threshold")
    require([r["waves"] for r in c]==[10,12,14,17] and
            [r["trace_rank"] for r in c]==[655,1396,2557,5296],"Independent fusion ranks")
    for r in a+c:
        n=r["waves"]
        require(r["dimension"]==n*(n-1)//2*(4*n-19) and
                r["exterior_rank"]==(4*n-15)*(4*n-16)//2-10 and
                r["dimension"]==r["exterior_rank"]+r["trace_rank"]+r.get("unlifted",0),
                "Fusion rank formula")
    require(d["ranks"]==[105,140,144] and d["evaluations"]==128 and d["prime"]==1019 and
            b["prime"]==1009,"Fusion star induction base")
    for n in (11,12,13):
        q=b["induction"][str(n)]
        r=b["direct"][str(n)]
        require(q["columns"]==q["two_identities"]+10==q["rank"]+6 and
                [s["defect"] for s in r["stars"]]==[0,0,1,3,6] and
                all(s["rank"]+s["prescribed"]*(4*n-19)+s["defect"]==r["full"]
                    for s in r["stars"]),"Star extension obstructions")
    return [base/f for f in ("README.md","low.md","low.json","low.py","star.md","star.json",
            "star.py")]+[REV/("2026-12-13-fusion-"+n+e) for n in ("general","star")
            for e in (".py",".json")]+[REV/"2026-12-13-fusion-general.md"]


def verify_planar_nine():
    base = ROOT/"explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms"
    p = base/"planar-nine"
    def review(name):
        return read(REV/("2026-12-13-"+name+".json"))
    a = read(base/"endpoint.json")
    r = review("planar-nine")
    require(a["missing_nine"]["rank"] == r["endpoint"]["rank"] == 20
            and a["local_anticommutators"] == 1000, "Extreme Ward components")
    x = read(base/"pointwise.json")
    y = review("pointwise")["dense"]
    require(len(x) == 5 and all(v["masks"] == y[s]["1"] == y[s]["0"] == 512
            for s,v in x.items()), "Fixed-current Pfaffian")
    z = read(p/"sewing.json")
    require(len(z) == len(r["cases"]) == 6 and all(
            (j["momenta"],j["transverse"],j["mixed_bracket"],j["assignments"]) ==
            (k["momentum"],k["shape"],k["bracket"],k["assignments"])
            for j,k in zip(z,r["cases"])), "Strict sewing")
    g = read(p/"theta.json")
    h = review("planar-nine-theta")
    require(sum(row["determinants"] for row in h["rows"]) == 4536000
            and g["heat_coefficient"] == "-323/1366386278400"
            and len(g["totals"]) == 2 and all(row["heat"] ==
            h["totals"][str(row["y"])]["heat"] and
            h["totals"][str(row["y"])]["coefficient"] == g["heat_coefficient"]
            for row in g["totals"]), "Planar theta integral")
    m = read(p/"minors.json")
    require(len(review("minors")) == 15 and all(m[t]["transfers"] == 41
            and [v["forms"] for v in m[t]["results"]] == [7,5,3]
            for t in ("pair","cycle")), "Form transfers")
    one = read(p/"one.json")
    other = review("planar-one")
    require(all(one[k] == other[k] for k in one) and one["determinant"] == "657/91520"
            and other["ordered_products"] == 144720, "One-form determinant")
    return ([base/(n+e) for n in ("endpoint","pointwise") for e in (".md",".py",".json")]
            + [base/"pointwise.cpp",p/"README.md",p/"evaluate.cpp",p/"theta.cpp",
               p/"sewing.json",p/"sewing.py",REV/"2026-12-13-planar-nine-theta.cpp"]
            + [p/(n+e) for n in ("theta","minors","one") for e in (".md",".py",".json")]
            + [REV/("2026-12-13-"+n+e) for n in ("planar-nine","planar-nine-theta",
               "minors","planar-one","pointwise") for e in (".md",".py",".json")])


def verify_protected_actions():
    base = ROOT/"explore/twisted-holography-N4/annular-handle/unmarked"
    a = read(base/"protected.json")
    b = read(base/"higher.json")
    c = read(base/"fourier.json")
    d = read(REV/"2026-12-13-protected.json")
    e = read(REV/"2026-12-13-graviton-order.json")
    require(a["currents"] == 81 and a["angular_pairs"] == 64
            and b["higher_pairs"] == 462 and b["higher_hits"] == 0
            and d["laurent_2_to_24"] == 23368
            and d["cyclic_matrix_checks_2_to_24"] == 1058, "Normal symmetry tests")
    require(c["commutators"] == 35344 and c["angular_and_laurent"] == 15440
            and c["radial"] == 1694 and e["witness_rank"] ==
            [8*j+4 for j in range(len(e["witness_rank"]))] and len(e["witness_rank"]) >= 8,
            "Laurent actions and sharp marked products")
    return ([base/(n+e) for n in ("protected","higher","fourier") for e in (".md",".py",".json")]
            + [REV/("2026-12-13-"+n+e) for n in ("protected","graviton-order")
               for e in (".md",".py",".json")])


def verify_wilson_hyperlogs():
    w = ROOT/"explore/circuit-general/rational-pole-closure/wilson"
    a,b,c = (read(w/t/"checks.json") for t in ("cubic","even","hyperlogs"))
    d,e = (read(REV/("2026-12-13-wilson-"+t+".json")) for t in ("angle","hyperlogs"))
    require(a["checks"]["sharp degree checks"] == 720 and
            d["cubic"]["product_density_moments"] == 870 and d["shifts"] == 195
            and d["triangles"] == {"terms":14641,"order_dependent":7090}
            and b["determinant"] == d["quartic"]["determinant"] == "91/442368"
            and d["quartic"]["rows"] == 24, "Cubic and four-exchange angular checks")
    require(e["tangent_words"] == 174760 and e["two_scales"]["polynomial_checks"] == 28779
            and e["quadrant"]["nonconstant_coefficients"] == 4752
            and len(e["collision"]) == 7
            and [record["max_power"] for record in c["overestimate"]] == [2**j for j in range(1,8)],
            "Absolute tangents, quadrant primitives and collision bounds")
    return ([w/n/f for n in ("cubic","even","hyperlogs")
             for f in ("README.md","checks.json","checks.py")]
            + [w/f for f in ("cubic/cubic.py","even/even.py","even/pair.py",
                             "even/sums.py","hyperlogs/quadrant.py")]
            + [REV/("2026-12-13-wilson-"+n+ext) for n in ("angle","hyperlogs")
               for ext in (".md",".py",".json")])


def verify_triangle_recursion():
    t = ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    a, b, c, d, s, l = (read(t/(n+".json")) for n in
            ("numerator","square","periods","periods2","support","low"))
    r = read(REV/"2026-12-13-triangle.json")
    require(a["pivots"] == 69 and a["nonzero_powers"] == 2264
            and c["total"] == ["760321/13608000","-130727/23224320"]
            and b["terms"] == 171227 and b["support"] == d["support"]
            and b["sha256"] == d["input_sha256"] and d["total"] == l["four_square"],
            "Planar lower triangular integrals")
    require([(j["interior"],j["total"],j["nonzero"],len(j["witnesses"])) for j in s]
            == [(2,3,1,1),(4,68,6,6),(6,2530,97,97)]
            and r["samples"] == 516 and r["decorations"] == 24
            and [l["two_"+j] for j in ("one","square","four","pair")] == r["low"]["two"]
            and l["k6_minus_T6_over_six"] == r["low"]["known"]
            and l["floor_10_9_k6_minus_T6_over_six"] == -113799,
            "Planar support and sixth-order remainder")
    return ([t/n for n in ("README.md","tri.py","numerator.cpp","polys.jsonl")]
            + [t/(n+e) for n in ("numerator","square","periods","periods2","support","low")
               for e in (".py",".json")]
            + [t/(n+".md") for n in ("periods","periods2","support","low")]
            + [REV/("2026-12-13-triangle"+e) for e in (".py",".md",".json")])


def verify_simultaneous():
    b=ROOT/"explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/planar-nine"
    x=read(b/"simultaneous.json")
    y=read(REV/"2026-12-13-simultaneous.json")
    z=read(REV/"2026-12-13-double-boundary.json")
    a,c=x["pair"]["total"],x["cycle"]["total"]
    require(a == [-864,-432] and c == [-144,-288]
            and a[0]*c[1]-a[1]*c[0] == y["determinant"] == 186624
            and x["pair"]["placements"] == x["cycle"]["placements"] == 4320
            and y["planar_terms"] == 12 and z["clifford"] == 1000,
            "Simultaneous planar Ward primitives")
    return ([b/("simultaneous"+e) for e in (".md",".py",".json")]
            + [REV/("2026-12-13-"+n+e) for n in ("simultaneous","double-boundary")
               for e in (".md",".py",".json")])


def verify_current195():
    b = ROOT/"explore/circuit-general/bulk3-angular"
    a = read(b/"current_195.json")
    r = read(REV/"2026-12-13-current195.json")
    t = r["tensor"]
    require(a["rank"] == t["rank"] == 46 and a["equations"] == t["equations"] == 153
            and [int(m) for m in a["moment_sha256"]] == t["moments"]
            and len(t["rational_rows"]) == 48 and a["first_checks"]["row_rank"] == 2,
            "Weighted original-current equations")
    require(len(a["integrations"]) == len(r["integrations"]) == 2 and
            all((x["scalar_terms"],x["plane_rows"],x["channels"]) ==
            (y["faces"]["tuples"],y["plane_rows"],y["real_euler"]["channels"])
            for x,y in zip(a["integrations"],r["integrations"]))
            and a["integrations"][1]["scalar_terms"] == 33075,
            "Complete level-nine current integral")
    require(t["tilted_signs"] == {str(i):a["first_checks"]["signs"].count(i)
            for i in (-1,0,1)} == {"-1":12,"0":7,"1":29}, "Tilted signs")
    return ([b/("current_195"+e) for e in (".md",".py",".json")]
            + [REV/("2026-12-13-current195"+e) for e in (".md",".py",".json")])


def verify_uniform_lifts():
    b = ROOT/"explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms"
    x = read(b/"uniform.json")
    require(x["candidates"] == [[7,3,2,9,20],[7,8,7,14,40]] and
            [row["invariants"] for row in x["exterior"]] == [1,0,0,0,0,1]
            and all(int(row["determinant"]) for row in x["alternants"])
            and [row["degree"] for row in x["alternants"]] == [20,40]
            and x["checks"] == {"positive_fiber":99792,"alternating":3002,
                               "axis":16896,"exterior":4}, "Uniform lift weights")
    return [b/n for n in ("tate.md","uniform.md","uniform.py","uniform.json")] + [
            REV/"2026-12-13-constant-tate.md"]


def verify_triangle_envelope():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x=read(b/"envelope.json")
    y=read(REV/"2026-12-13-envelope.json")
    require(x["tests"] == y["placements"] == 17568
            and x["seven"] == y["base"] == 24698 and x["eight"] == y["full"] == 330948
            and x["compatible_orders"] == y["pairs"] == 2930040
            and x["orbits"] == sum(y["orbits"].values()) == 55239,
            "Sweep order types and orbits")
    require(x["means"] == y["moments"] and x["max_gap"] == int(y["max_gap"]) == -28899054
            and x["T6_over_six_bound"] == y["envelope"] == "9351660193/1935360000000"
            and x["k6_top_bracket"] == ["-1/202","1/211"], "Sixth planar envelope")
    return [b/n for n in ("prices.txt","envelope.cpp","envelope.md","envelope.py",
            "envelope.json")] + [REV/("2026-12-13-envelope"+e) for e in (".md",".py",".json")]


def verify_normal_brackets():
    b=ROOT/"explore/twisted-holography-N4/annular-handle/unmarked"
    x=read(b/"translations.json")
    a=x["translations"]
    require(x["central"]["brackets"] == 168**2 and a["adjacent_exchanges"] == 1086
            and a["matrix_tests"] == 54 and a["raw_quartic"] == 24
            and a["shuffles_changing_trace"] == 156, "Normal graviton brackets")
    return [b/("translations"+e) for e in (".md",".py",".json")]


def verify_axis_filter():
    t=ROOT/"explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/planar-nine/full-tests"
    x=read(t/"filter.json")
    y=read(REV/"2026-12-13-full-tests.json")
    rows=[v.split() for v in (t/"axis.tsv").read_text().splitlines()[1:]]
    require(all(list(map(int,r[2:])) == y[r[0]+","+r[1]] for r in rows[:-1])
            and list(map(int,rows[-1][2:])) == y["total"] == [0,0,-8],
            "Independent axis matrix")
    require(x["samples"]==1136 and x["checked"]==5005 and x["retained"]==28
            and x["evaluations"]==[68160,87472], "Filtered relative detector")
    return [t/n for n in ("README.md","axis.tsv","axis.cpp","filter.py","filter.json")] + [
        REV/("2026-12-13-full-tests"+e) for e in (".md",".cpp",".json")]


def verify_ward_tower():
    b = ROOT/"explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms"
    a = read(b/"translation_uniform.json")
    t = read(b/"tower/check.json")
    u = read(REV/"2026-12-13-tower.json")
    require([r[:3] for r in a["remaining"]] == [[7,3,2],[7,8,7]]
            and all(int(x["determinant"]) for x in a["determinants"])
            and a["checks"]["positive_fiber"] == 197568,
            "Translation-relative polynomial lifts")
    require(t["exterior"] == 2048 and t["transgression"] == 5120
            and t["puncture"]["checked"] == 28512 and t["puncture"]["closest"][0] > 0
            and u["stabilizer"] == [1,0,1,0,1,1] and u["brackets"] == [1,5,10,10,5,1]
            and len(u["letters"]) == 8, "Ward cohomology and puncture comparison")
    return ([b/"translation.md"] + [b/("translation_uniform"+e) for e in (".md",".py",".json")]
            + [b/"tower"/n for n in ("README.md","eight.md","translation.md","check.py","check.json")]
            + [REV/("2026-12-13-tower"+e) for e in (".md",".py",".json")])


def verify_current289():
    b = ROOT/"explore/circuit-general/bulk3-angular"
    a = read(b/"current_289.json")
    r = read(REV/"2026-12-13-current289.json")
    t = r["tensor"]
    require(a["rank"] == t["rank"] == 47 and a["equations"] == t["equations"] == 325
            and a["automorphisms"] == t["automorphisms"] == 8
            and [a["checks"]["signs"].count(i) for i in (-1,0,1)]
            == [t["negative"],t["zero"],t["positive"]] == [24,6,18],
            "Current equations on graph 289")
    p = a["marked"]
    require(p["rows_sha256"] == r["archive_sha256"] and
            p["scalar_terms"] == r["marked"] == 1407143 and
            p["plane_rows"] == r["plane_rows"] == 26054 and
            p["channels"] == r["real_euler"]["channels"] and
            p["grouped"] == 242521 and r["minimum"] == 1,
            "Directed current integrals on graph 289")
    m = read(REV/"2026-12-13-current289-rank.json")
    n = read(REV/"2026-12-13-current-squares.json")
    require(m["rank"] == len(m["basis"]) == 17 and m["moment_minor"] == 363886
            and n["upper"]["after_identity"] == 46
            and [(q["index"],q["minor"]) for q in n["lower"]] == [(289,138264),(334,483288)],
            "Exact dimensions of square share polynomials")
    return ([b/("current_289"+e) for e in (".md",".py",".json")]
            + [REV/("2026-12-13-"+f+e) for f in ("current289","current-squares","current289-rank")
               for e in (".md",".py",".json") if e != ".md" or f != "current289-rank"])


def verify_mixed_rings():
    b = ROOT/"explore/five-d-cs-costello/order-six/bipartite"
    r = read(b/"mixed_rings.json")["counts"]
    q = read(b/"mixed_both.json")
    a = read(REV/"2026-12-13-mixed-rings.json")
    require([r[k] for k in ("cases","signed","upper_subtractions","double","weight_four")]
            == [659,14,14,497,462] and len(q["witnesses"]) == 5,
            "Odd-dimensional mixed rings")
    require([q["weight_four"][k] for k in ("words","equations","rank","augmented")]
            == a["matrix"] == [218,674,208,208] and len(a["extra"]) == 8
            and int(q["determinant"]) == int(a["determinant"]) == -7696581394432,
            "Double-parity mixed rings")
    return ([b/(f+e) for f in ("mixed_rings","mixed_both") for e in (".md",".py",".json")]
            + [REV/("2026-12-13-mixed-rings"+e) for e in (".md",".py",".json")])


def verify_ward_seven():
    b = ROOT/"explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms"
    a = read(b/"tower/seven.json")
    r = read(REV/"2026-12-13-tower.json")["seven"]
    u = read(b/"tower/translation.json")
    q = read(b/"differentiated.json")
    require([[m[k] for k in ("D","incoming","dimension","outgoing")] for m in a["cases"]] == r
            and len(r) == 9 and all(i+o == n for _,i,n,o in r),
            "Seven-input planar complex")
    require(u["translation_checks"] == 3000 and u["degree_checks"] == 19602
            and len(u["boundaries"]) == 2 and len(q["shears"]) == 6
            and len(q["rank_two"]) == 2 and len(q["rank_one"]) == 1,
            "Translation comparison and differentiated seeds")
    return ([b/("differentiated"+e) for e in (".md",".py",".json")]
            + [b/"tower"/(f+e) for f in ("seven","translation") for e in (".md",".py",".json")])


def verify_joined_disks():
    b = ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    j = read(b/"join.json")[-1]
    s = read(b/"static.json")[-1]
    m = read(b/"marked.json")
    a = read(b/"ternary.json")
    u = read(REV/"2026-12-13-ternary.json")
    require(j["h"] == s["h"] == 6 and j["disks"] == 2530 and
            sum(j["edges"].values()) == 45540 and sum(row[2] for row in j["fillings"]) == 6639
            and (s["disks"],s["cases"]) == (875,1428), "Joined static disks")
    require([m[k] for k in ("one","S2","S4","S22")] == u["D2"]
            == ["-1/20","-29/1680","-733/180180","-7/5850"], "Marked face moments")
    require(a["six_assignments"] == 240260 and a["tree_orbits"] == 244
            and a["orbits"] == u["rows"]["6"]["count"] == 55239
            and a["gap"] == u["rows"]["6"]["gap"] == 478
            and a["four_mass"] == u["D4_bound"] == "461/7680"
            and a["six_over_six"] == u["D6_over_six_bound"] == "7022017087/5806080000000"
            and [a["lower_floor_1e12"],a["upper_floor_1e12"]] == u["floors"]
            == [-1434913651,1206254602], "Signed bound for leading sixth coefficient")
    return ([b/(name+e) for name in ("static","join","marked","ternary")
             for e in (".md",".py",".json")] + [b/"ternary.cpp",b/"ternary.txt"]
            + [REV/("2026-12-13-ternary"+e) for e in (".md",".py",".cpp",".json")])


def verify_spin_six():
    b = ROOT/"explore/physics/3d-induced-level"
    a = read(b/"fourth.json")
    r = read(REV/"2026-12-13-d4fan.json")
    t = read(REV/"2026-12-13-d4lift.json")
    l = read(b/"level_six.json")
    require(a["spokes"] == [[15,1],[10,3],[6,6],[3,10],[1,15]]
            and r["checked_pairs"] == 800 and r["graphs"] == {"cycle":60,"fan":60}
            and r["bare"] == "1/180", "Signed first fan derivatives")
    require([v["d4"]["c1 c2 c3"] for v in t]
            == [a["specializations"][str(i)] for i in (2,-2,3)] == ["-45/4","-35/4","-1120/9"]
            and all((v["relative_columns"],v["absolute_columns"],v["lift_dimension"],
                     v["closed_corrections"]) == (536,1072,56,41) for v in t),
            "Neutral fourth differential")
    require([len(a[k]["numerators"]) for k in ("incoming","primitive","descent")]
            == [l["fourth"][k] for k in ("incoming","primitive","descent")] == [3,45,50]
            and l["fourth"]["minors"] == [2,14,15,3,15] and l["fourth"]["tested_descent"] == 93,
            "Universal polynomial lift and descent")
    gaps = {"generic":0,"0,1":0,"-1,1":2,"1,1":1,"1,-1,1":1,"1,0,1":2}
    require(len(l["cases"]) == 6 and {u["factor"] for u in l["cases"]} == set(gaps)
            and all([a-b for a,b in zip(u["final"],u["K"])] == [0,0,gaps[u["factor"]],
                     gaps[u["factor"]],0,0] and u["d4"] == int(u["factor"]=="generic")
                     for u in l["cases"]), "Comparison at all charge ratios")
    return ([b/(name+e) for name in ("fourth","level_six") for e in (".md",".json",".py")]
            + [REV/("2026-12-13-"+f+e) for f in ("d4lift","d4fan") for e in (".md",".json",".py")])


def verify_shears():
    b = ROOT/"explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/tower"
    t = read(b/"shear.json")
    require(t["obstruction"][2:] == ["0"]*3 and
            [(w["length"],[r[-1] for r in w["replacements"]]) for w in t["words"]]
            == [(9,[-9,6,-3]),(14,[12,-9,6,-3])], "Third stabilizer operation")
    return [b/f for f in ("translation_seven.md","shear.md","shear.py","shear.json")]


def verify_level_eight():
    b = ROOT/"explore/physics/3d-induced-level"
    s = read(b/"derivatives.json")["spins"]
    p = read(b/"level_eight.json")
    u = read(REV/"2026-12-13-level-six.json")
    a = read(b/"level_six.json")
    require(u["dims"] == [11,109,243,152,21] and
            all(v["final"] == u["rows"][v["factor"]]["last"] for v in a["cases"]),
            "Independent zero-level charge strata")
    require([r["final"] for r in s] == [[0,3,18,1],[0,3,24,5],[0,3,27,20]]
            and all(r["E3_high"] == [[2,4,1]] for r in s)
            and s[-1]["target_ghost_orders"] == [[1,2,5],[1,3,4]],
            "Differentiated fourth arrows")
    require([sum(j["dimensions"].values()) for j in p] == [1160,2412],
            "Complete neutral relative complexes")
    for j,r in zip(p,s[1:]):
        cases = {v["factor"]:v for v in j["cases"]}
        require(j["J"] == r["J"] and cases["generic"]["E3"] == r["E3"]+[0,0]
                and cases["generic"]["K"] == r["final"]+[0,0]
                and {k:v["defect_bounds"][0] for k,v in cases.items()} ==
                {"generic":0,"0,1":0,"-1,1":2,"1,1":1,"1,0,1":2,"1,-1,1":1},
                "All neutral charge comparisons")
    return ([b/(n+e) for n in ("level_eight","derivatives") for e in (".md",".py",".json")]
            + [REV/("2026-12-13-level-six"+e) for e in (".md",".py",".json")])


def verify_sign_chambers():
    b = ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    a = read(b/"chambers.json")
    r = a["sign_reversal"]
    require([len(a["moments"][str(i)]) for i in range(8)] == list(range(1,9))
            and a["moments"]["6"][0] == ["-402623/4725","130727/16128","1"]
            and r["disk"] == 539 and [s["sign"] for s in r["samples"]] == [-1,1],
            "Static chamber jumps and exact sign reversal")
    return [b/("chambers"+e) for e in (".md",".py",".json")]


def verify_special_fourth():
    b = ROOT/"explore/physics/3d-induced-level"
    s = read(b/"special_fourth.json")
    r = read(REV/"2026-12-13-special-fourth.json")
    a = read(b/"pure_ghost.json")
    v = read(REV/"2026-12-13-pure-ghost.json")["moments"]
    require(s["spin6_check"] == [89,2,0] and [m["nilpotency"] for m in s["spins"]]
            == [m["nilpotency"] for m in r] == [[290,7,0],[806,16,6]],
            "Nilpotency on the relevant fourth and sixth inputs")
    for m,n,expected in zip(s["spins"],r,([4,3,3,1],[6,6,3,1])):
        table = {x["factor"]:x for x in m["results"]}
        require(m["J"] == n["spin"] and len(table) == 5 and table["-2,1"]["defect"] == 0 and
                [table[f]["defect"] for f in ("-1,1","1,1","1,0,1","1,-1,1")] == expected and
                all(x["Einf"] == n["fields"][f]["Einf"] and
                    x["defect"] == n["fields"][f]["defect"] and
                    x["d4"] == {"4":int(f=="-2,1"),"5":0,"6":0} and x["d6"] == 0
                    for f,x in table.items()),
                "Exceptional abelian level discrepancies")
    require(len(a["moments"]) == 17 and len(a["cancellations"]) == 12
            and v["maximum_power"] == 128 and v["fan_coefficients"] == 8514
            and v["cycle_moments"] == 129, "All-spin ghost comparison")
    return ([b/(name+e) for name in ("special_fourth","pure_ghost") for e in (".md",".py",".json")]
            + [REV/("2026-12-13-"+name+e) for name in ("special-fourth","pure-ghost")
               for e in (".md",".py",".json")])


def verify_ordered_sign():
    b = ROOT/"explore/physics/3d-induced-level"
    data = read(b/"fan_sign.json")
    audit = read(REV/"2026-12-13-fan-sign.json")
    require(data["symbolic"] == audit["ordered"] and
            sum(audit["recurrence"].values()) == 1470, "Mixed endpoint moments")
    require(data["oriented"][-1] == [16,2,66,1] and
            data["ordered"] == [[n,(-1)**(n//2),str(Fraction(6*2**n,
              factorial(n)*(n+1)**2*(n+2)))] for n in range(4,42,2)],
            "Ordered even-loop Ward coefficients")
    return [p.with_suffix(e) for p in (b/"fan_sign",REV/"2026-12-13-fan-sign")
            for e in (".md",".py",".json")]


def verify_second_paper():
    base = ROOT/"papers/II_supercharges"
    directory = base/"verification"
    layout = read(directory/"render-check.json")
    build = read(directory/"build.json")
    pin = "0700db4b800cb6e9a1613e00f5eab7662e706784"
    paths = [directory/f for f in ("check_render.py","build.json","render-check.json")]
    urls = set()
    for name,pages,internal,cross,words in (("main",49,441,24,28051),("supplement",27,89,48,16915)):
        data = layout[name]
        pdf = base/(name+".pdf")
        paths += [pdf,base/(name+".bbl")]
        require(data["sha256"] == digest(pdf) and pages == build[name]["pages"]
                == data["pages"] == len(data["words_by_page"])
                and min(data["words_by_page"]) > 0 and sum(data["words_by_page"]) == words
                and internal == data["internal_links"] and cross == data["cross_document"]
                and data["outside_box"] == data["unresolved"] == 0
                and not any(v for k,v in build[name].items() if k!="pages"), "Paper II layout")
        urls.update(data["github_targets"])
    files = {u.split("/blob/"+pin+"/")[1].split("#")[0] for u in urls if "/blob/"+pin+"/" in u}
    require(len(urls)==85 and len(files)==83 and all((ROOT/f).is_file() for f in files)
            and pin in (base/"main.tex").read_text(), "Paper II repository references")
    for f,inputs in (("sec3_three",("sec3_charge","sec3_signs","sec3_derivatives",
                                    "sec3_exceptions","sec3_allspin","sec3_cycle")),
                     ("supplement",("supp_ward","supp_ghost","supp_cycle","supp_neutral"))):
        tex = (base/(f+".tex")).read_text()
        for key in inputs:
            require(tex.count(r"\input{"+key+"}")==1, key)
    test = read(REV/"2026-12-13-paper2-derivatives.json")
    require(test["nodes"] == test["degree_bound"]+1 == 53 and
            len(set(test["rows"])) == len(set(test["columns"])) == 52,
            "Raw-jet rank polynomial")
    return (paths + sorted(base.glob("*.tex"))
            + [base/f for f in ("refs.bib","story.json","README.md","build.sh")]
            + [REV/"2026-12-13-paper2-charge.md"]
            + [REV/("2026-12-13-paper2-derivatives"+e) for e in (".md",".py",".json")])


def verify_share_ranks():
    base = ROOT/"explore/circuit-general/bulk3-angular"
    def audit(n):
        return read(REV/("2026-12-13-"+n+".json"))
    a,b,c = (read(base/("share_"+n+".json")) for n in ("rank","exact","complete"))
    g = audit("share-ranks")
    ranks = a["lower"]
    require(a["prime"]==1000003 and g["modular"]["prime"]==65521 and
            a["determinants"]==17358931 and g["modular"]["evaluations"]==17244775 and
            g["rational"]["evaluations"]==1230 and len(ranks)==410 and
            ranks==c["ranks"]==g["modular"]["computed"] and
            sum(ranks)==c["total"]==48752 and max(ranks)==555, "Full share lower bounds")
    upper = audit("share-faces")["upper"]
    labels = ["faces"]*410
    def refine(i, value, kind):
        require(labels[i]=="faces" and value<=upper[i], "Overlapping share bounds")
        upper[i],labels[i] = value,kind
    for i,n in enumerate(audit("current-cuts")["ranks"]):
        refine(i,n,"cut")
    square = audit("current-squares")
    for x in square["lower"]:
        refine(x["index"],square["upper"]["after_identity"],"square")
    for x in audit("current-triangles")["cases"]:
        refine(x["index"],x["expected"],"triangle")
    for x in audit("current-stars")["cases"]:
        refine(x["index"],x["rank"],"star")
    require(sum(upper)==49305 and len(b)==91, "Preliminary upper ranks")
    for x in b:
        refine(x["index"],x["rank"],"minor")
    require(upper==ranks and labels==c["methods"] and
            sum(x["terms"] for x in b)==221477605 and sum(x["groups"] for x in b)==30061612
            and max(x["maximum_mass"] for x in b)==8276 and
            audit("share-exact")["graph"]["rank"]==ranks[116]==65, "All share upper bounds")
    require(len(c["readers"])==410 and
            [sum(r["determinant"]==s for r in c["readers"]) for s in (-1,1)]==[204,206],
            "Four-share inverse minors")
    return ([base/("share_"+n+e) for n in ("exact","space","rank","complete")
             for e in (".py",".json")] + [base/f for f in
             ("share_rank.cpp","share_space.md","share_exact.md","share_trees.json")]
            + [REV/("2026-12-13-"+s+e) for s in ("share-ranks","share-exact","share-faces",
               "current-cuts","current-triangles","current-stars") for e in (".py",".json",".md")]
            + [REV/"2026-12-13-share-ranks.cpp"])


def verify_hermite():
    b = ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    a = read(b/"hermite.json")
    h = read(REV/"2026-12-13-hermite.json")
    require(len(a["samples"])==len(h["interpolations"])==3 and
            len(h["tail_checks"])==len(a["tails"])==3 and
            sum(h["outside_inside_rectangle_tests"])==316, "Planar Hermite tests")
    for x,y in zip(a["samples"], h["interpolations"]):
        require(x["h"]==y["h"] and x["disk"]==y["disk"]
                and len(y["coefficients"])==x["through"]+1 and
                x["leading"]==y["coefficients"][x["h"]//2], "Interpolated coefficients")
    o = read(b/"offsets.json")
    j = read(REV/"2026-12-13-offsets.json")
    require(len(o)==len(j)==6 and sum(x["checks"] for x in j)==228 and all(
            (x["h"],x["graph"],x["signed"])==(y["h"],y["labels"],y["degree"])
            for x,y in zip(o,j)), "Sign and offset splitting")
    m = read(b/"matching.json")
    u = read(REV/"2026-12-13-matching.json")
    require(m["disk_matchings"]==u["local"]["shapes"]==6670 and
            m["forest_terms"]==u["local"]["forests"]==79966 and
            m["orbits"]==u["counts"][1]==55239 and m["prices"]==u["costs"] and
            m["gap"]==u["counts"][3]==1212 and m["mean_square_sum_bound"]==u["mean"]
            and Fraction(15)*Fraction(u["pair_second_ceiling_1e9"],10**9)**3*Fraction(u["mean"])
            < Fraction(u["upper"])**2 == Fraction(409,250)**2 < Fraction(m["matching_upper"])**2,
            "Sum over all matching multiplicities")
    return ([folder/(prefix+name+ext) for folder,prefix in ((b,""),(REV,"2026-12-13-"))
             for name in ("hermite","offsets","matching") for ext in (".md",".py",".json")]
            + [b/"matching.txt",b/"matching.cpp",REV/"2026-12-13-matching.cpp"])


def verify_share_series():
    d = ROOT/"explore/circuit-general/bulk3-angular/share-hilbert"
    h = read(d/"checks.json")
    c = read(REV/"2026-12-13-share-cones.json")
    ranks = read(d.parent/"share_complete.json")["ranks"]
    require(ranks==[item["d"] for item in h["records"]] and h["samples"]==52272
            and h["point_checks"]==837 and h["pairs"]==106973
            and h["extra_leads"]=={"137":1,"289":5,"334":5}, "Homogeneous ideals")
    require(h["numerator"]==c["numerator"]==[48752,-144927,162953,-81696,15326,2]
            and h["series"]==68 and c["affine"]==98833 and c["cones"]==178467
            and c["borders"]==631038 and c["steps"]==1464477, "Polynomial cone decomposition")
    return ([d/f for f in ("README.md","checks.json","archive.py","bases.jsonl.gz",
             "check.py","control.py","generator.py","ideal.py","sample.cpp")]
             + [REV/("2026-12-13-share-cones"+e) for e in (".md",".py",".json")])


def verify_cartan_insertions():
    b = ROOT/"explore/five-d-cs-costello/order-six/cartan"
    m,r = read(b/"cartan.json"),read(REV/"2026-12-13-cartan.json")
    require(r["tree_checks"]==13500 and len(r["decorated"])==4 and
            sum(x["color_checks"] for x in r["decorated"])==14592 and
            all(len(x["orders_2_to_6"])==5 for x in r["decorated"])
            and all(len(m[str(n)]["theta"])==2 for n in range(2,7)) and
            m["6"]["higher_without_unknowns"][0].endswith("+ 179/61776") and
            m["6"]["higher_without_unknowns"][1].endswith("- 179/61776*N"),
            "Cartan derivative of the local equation")
    s = b.parent/"planar/triangle"
    a,u = read(s/"star_bounds.json"),read(REV/"2026-12-13-star-bounds.json")
    require(a["layouts"]==u["sizes"]==[1905,36] and a["prices"]==u["prices"] and
            u["rows"][2]==[a["orbits"],a["gap"]]==[55239,516] and
            a["maxima"]==[v[-1] for v in u["rows"][:2]]==[30459,75] and
            a["three_leaf_mean_square_sum"]==u["mean"]=="972374759/420000",
            "Star supports with all odd multiplicities")
    total = Fraction(read(REV/"2026-12-13-matching.json")["upper"])+sum(map(Fraction,u["tops"]))
    pi_upper = 4*sum(Fraction((-1)**j,(2*j+1)*k**(2*j+1)) for k in (2,3) for j in range(13))
    require(total==Fraction(783439,250000) and pi_upper<Fraction(355,113) and
            Fraction(402623,4725)-Fraction(130727,16128)*Fraction(355,113)**2-total
            == Fraction(20064067111691,9653364000000)>2, "Remaining planar sign threshold")
    return ([b/f for f in ("cartan.py","cartan.json","README.md")]
            + [REV/("2026-12-13-cartan"+e) for e in (".md",".py",".json")]
            + [s/("star_bounds"+e) for e in (".md",".py",".json",".cpp",".txt")]
            + [REV/("2026-12-13-star-bounds"+e) for e in (".md",".py",".json",".cpp")])


def verify_marked_trees():
    b = ROOT/"explore/twisted-holography-N4/annular-handle/perpendicular"
    a = read(b/"all_tags.json")
    require(len(a["trees"])==32 and all(u==v==0 for n,t,u,v in a["trees"] if n>2)
            and 2*sum(t for n,t,u,v in a["trees"] if n>2)==39440266920259296,
            "Rooted mixed tree test")
    require(sum(a["degrees"])==285 and sum(t["excluded"] for t in a["supports"])==3868
            and sum(t["possible"] for t in a["supports"])==3307
            and [s["monomials"] for s in a["characters"]]==[10,31,16,16],
            "Normal character separation")
    require([(x["determinant"],x["ordered_control"]) for x in a["examples"]]
            ==[("2599/8","578"),("-20891/16","-1143")], "Three-matrix tachyon")
    return [b/("all_tags"+e) for e in (".md",".py",".json")]+[REV/"2026-12-13-tachyon-tree.md"]


def verify_abelian_tadpoles():
    b = ROOT/"explore/physics/3d-induced-level"
    s = read(b/"tadpole.json")
    first = read(b/"tadpole_first.json")
    c = read(b/"coulomb.json")
    a = read(REV/"2026-12-13-abelian-tadpole.json")
    x = read(REV/"2026-12-13-coulomb.json")
    w = read(b/"tadpole-moments/moments.json")
    require(s["archived_terms"]==c["archive"]==x["archive"]==55 and len(first["archived"])==9
            and first["radial"]==330 and [t[3] for t in s["scalar"][:10]]==a["scalar"]
            and [v[0] for v in s["scalar"]]==list(range(2,42,2)), "Abelian cycle moments")
    for n,_,_,value in s["scalar"]:
        require(Fraction(value)==Fraction(2**(n-1)*n*factorial(n),
                (n-1)*factorial(2*n)*factorial(n//2)**2), "Bare tadpole scalar")
    require(sum(v[-1] for v in c["checks"])==823 and sum(v[-1] for v in x["angular"])==765
            and sum(sum(v[1:]) for v in w["degrees"])==765 and w["archive"]==[45,15]
            and len(read(REV/"2026-12-13-tadpole-path.json"))==9, "All original marked edges")
    return ([b/(n+e) for n in ("tadpole","tadpole_first","coulomb") for e in (".md",".py",".json")]
            + [b/"tadpole-moments"/f for f in ("README.md","moments.py","moments.json")]
            + [REV/("2026-12-13-"+n+e) for n in ("abelian-tadpole","tadpole-path","coulomb")
               for e in (".md",".py",".json")])


def verify_ghost_ideal():
    b = ROOT/"explore/physics/3d-induced-level"
    m = read(b/"pure_all.json")
    a = read(REV/"2026-12-13-ghost-ideal.json")
    require(sum(x[3] for x in m["raw"])==9656 and sum(x[6] for x in m["raw"])==6613
            and sum(len(x["ideal_ranks"]) for x in m["exterior"])==112
            and m["symbolic"]["second_order_primitives"]==32, "All-ghost primitives")
    require(len(a["characters"])==60 and sum(x[3] for x in a["cochain"])==18927
            and sum(x[3]-x[4] for x in a["cochain"])==12286,
            "Independent ideal and kernel tests")
    return ([b/("pure_all"+e) for e in (".md",".json",".py")]
            + [REV/"2026-12-13-pure-all.md"]
            + [REV/("2026-12-13-ghost-ideal"+e) for e in (".md",".json",".py")])


def verify_level_ten():
    b = ROOT/"explore/physics/3d-induced-level"
    m = read(b/"pure_bound.json")
    r = read(b/"level_all.json")
    t = read(b/"level_ten.json")
    require(len(m)==36 and sum(sum(x["columns"]) for x in m)==16320 and
            len(r["raw"])==22 and all(x["cohomology"]==[0,3,3*((3*x["J"]-5)//2)]
            for x in r["raw"] if x["J"]>=5), "Neutral low-degree comparison")
    require(t["detector"]["polynomial"]=="t*(t - 1)*(t + 1)**2*(t**2 + 1)/2" and
            [(x["J"],x["series"]) for x in t["spins"]]==
            [(9,[0,3,33,46,0]),(10,[0,3,36,82,1])], "All neutral arrows at spins nine and ten")
    return ([b/(n+e) for n in ("pure_bound","level_all","level_ten")
             for e in (".md",".py",".json")]
            + [REV/("2026-12-13-"+n+".md") for n in ("pure-bound","level-ten")])


def verify_six_soft():
    b = ROOT/"explore/five-d-cs-costello/order-six/cartan"
    s,c,r = read(b/"soft.json"), read(b/"soft_check.json"), read(REV/"2026-12-13-cartan-soft.json")
    require(s["original_graphs"]==c["original"]==4420 and s["marked"]==17680 and
            s["trivalent"]==2148==sum(s["omitted"].values())+s["remaining"] and
            s["remaining"]==1303 and s["unknown"]["support"]=={"2":1303,"4":1288,"6":39} and
            c["modulus"]==r["prime"]==1000000007 and
            c["density_evaluations"]==14*c["transports"]==320628 and
            c["compared"]==7*s["trivalent"]==15036 and
            r["counts"]=={"marked":13,"transports":42,"shifted_values":21168},
            "Minimum cuts and original nineteen-edge signed contractions")
    for k,n in (("all",4948),("unknown",2606)):
        h=s[k]["histogram"]
        require(sum(h.values())==s["remaining"] and sum(int(i)*v for i,v in h.items())==s[k]["total"]==n,
                "Trivalent graphwise directional dimensions")
    return ([b/f for f in ("README.md","soft.md","soft.py","soft.json","soft_main.cpp",
                          "soft_check.py","soft_check.json")] +
            [REV/("2026-12-13-cartan-soft"+e) for e in (".md",".py",".json")])


def verify_universal_slots():
    b = ROOT/"explore/circuit-general/bulk3-angular/share-slots"
    s,r = read(b/"slots.json"),read(REV/"2026-12-13-share-slots.json")
    require(s["unit"]==[[0,0],[0,1],[0,2],[1,1],[15,0]] and
            len(s["determinants"])==410 and all(len(row)==2 and all(map(Fraction,row)) for row in s["determinants"])
            and r["solves"]==2050 and r["signed_determinants"]==820 and r["cases"]==len(s["witnesses"])==360
            and [s["witnesses"].count(k) for k in range(3)]==[321,34,5]
            and r["exclusions"]==[319,36,5], "Two universal frames and minimum number of distinct edges")
    return [b/f for f in ("README.md","slots.py","slots.json")]+[
            REV/("2026-12-13-share-slots"+e) for e in (".md",".py",".json")]


def verify_path_and_three():
    b = ROOT/"explore/line-defects/4d-cs-crossing/fourth/k4"
    s,r=read(b/"adjacent.json"),read(REV/"2026-12-13-adjacent.json")
    require(s["floors_42"]==r["floors"] and int(s["floors_42"]["J"])==248674253823465904773841601052091893017419
            and s["identity"]["field"]==851 and s["identity"]["cleared"]==1388
            and all(v["twice_margin"]>=1 for v in s["identity"]["tests"]) and r["affine"]=={"cleared":1425,"faces":6},
            "Ordered Wilson path and paired adjacent scalar")
    d=ROOT/"explore/physics/3d-induced-level"
    a,u=read(d/"pure_three.json"), read(REV/"2026-12-13-pure-three.json")
    require([v["H3"] for v in a["raw"]]==[1,4,10,17,24,30,31,1,4,10] and
            sum(sum(x[0] for x in v["columns_ranks"]) for v in a["raw"])==30910
            and a["ring"]["overlap"]=="w**5*(b + 2)*(2*b + 1)/36" and len(u["cases"])==40,
            "Neutral third relative degree and resonance")
    return ([b/f for f in ("adjacent.py","adjacent.json","adjacent.md","adjacent-field.json")] +
            [d/f for f in ("pure_three.md","pure_three.py","pure_three.json","pure_three_d2.md")] +
            [REV/("2026-12-13-"+k+e) for k in ("adjacent","pure-three") for e in (".md",".py",".json")])


def verify_mixing():
    b=ROOT/"explore/physics/3d-induced-level"
    m,r=read(b/"mixing.json"),read(REV/"2026-12-13-mixing.json")
    require([[v["n"],v["partitions"],v["ordered"]] for v in m["tests"]]==r["ordered"] and
            sum(v["marked"] for v in m["tests"])==3682 and r["weighted"]==6460 and r["denominator"]==6264 and
            len(m["samples"])==r["samples"]==6 and m["samples"][1]["charges_1_2"]=="145/529074" and
            len(m["bridge_2013"])==13 and all(Fraction(a)>0 for a in m["bridge_2013"]),
            "Two simplex laws for the cycle")
    return [b/("mixing"+e) for e in (".md",".py",".json")] + [
            REV/("2026-12-13-mixing"+e) for e in (".md",".py",".json")]


def verify_rank_six_tables():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    a,s=read(b/"four.json"),read(b/"resolve.json")
    r,t=read(REV/"2026-12-13-cartan-four.json"),read(REV/"2026-12-13-cartan-resolve.json")
    z=t["assembly"]
    require(len(a["graphs"])==len(s["graphs"])==len(t["charts"])==50 and
            [x["checks"] for x in r["charts"]]==[134,80] and a["checks"]==4564 and
            a["weighted_scalar_orbits"]==sum(z["parts"].values())==7662088 and
            s["checks"]==sum(x["checks"] for x in t["charts"])==2996 and
            s["scalar_orbits"]==z["scalar_orbits"]==3889420 and z["tests"]==2300,
            "Signed differentiated and symmetric four-loop contributions")
    h=s["integrated_rank"]
    require(len(s["signed_four_loop"])==len(s["bare_six_loop"])==7 and
            s["add_to_bare_column_zero"]=={"2":"c2","4":"c4","6":"c6"} and
            int(s["absolute_determinant"])==1536**4*18432**2*2304**5 and
            h["prime"]==z["minor_prime"]==1000000007 and
            h["first"]["determinant"]==z["first"]==764570552 and
            h["expanded"]["determinant"]==z["large"]==827103215 and
            len(h["top_support"])==6 and z["both"]==44 and z["ranks"]==[23,23] and
            len(z["small"]["ranks"])==31 and
            int(s["fixed_rank"]["probes_345"]["determinant"])==int(z["small"]["det_345"])==-2**186*3**57*5**20*7**7,
            "Separate sixth-order tensors and determining sizes")
    return [d/(prefix+name+e) for name in ("four","resolve") for e in (".md",".py",".json")
            for d,prefix in ((b,""),(REV,"2026-12-13-cartan-"))] + [b/"README.md",b.parent/"README.md"]


def verify_cycle_paper():
    r=read(REV/"2026-12-13-paper2-neutral.json")
    require([v["chi"] for v in r["ranks"]]==[-16,-48] and
            [[v["full"][str(j)] for j in range(3,7)] for v in r["ranks"]]==[[704,99,1,0],[1636,334,12,0]]
            and r["detectors"]["-4"]=="1530" and len(r["detectors"])==8,
            "Paper II raw neutral ranks and charge detector")
    b=ROOT/"papers/II_supercharges"
    for item in read(b/"story.json")[-2:]:
        lines=(b/(item["files"][0]+".tex")).read_text().splitlines()
        require(any(all(s in " ".join(lines[i:i+item["window"]]) for s in item["all"])
                    for i in range(len(lines))),item["id"])
    return [REV/"2026-12-13-paper2-cycle.md"]+[REV/("2026-12-13-paper2-neutral"+e)
            for e in (".md",".py",".json")]


def verify_current190():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    s,r=read(b/"current_190.json"),read(REV/"2026-12-13-current190.json")
    t=r["tensor"]
    require(s["index"]==190 and s["rank"]==t["rank"]==45 and
            s["equations"]==t["equations"]==165 and r["determinants"]==2100 and
            t["sign_count"]==[11,34,3] and t["moments"]==[v["m"] for v in s["dipole_tests"]]==list(range(15))+[40,97] and
            len(s["dipole_tests"])==17 and [v["terms"] for v in r["slots"]]==[341290,494811,164875]
            and all(v["minimum"]>=1 for v in r["slots"]), "Every first current of 190 and the extra dipole")
    require(t["first_rank"]==3 and t["density_rank"]==4 and t["joint"]["nodes"]==512 and
            t["joint"]["monomials"]==210 and len(read(b/"chain_omissions.json"))==54,
            "All joint weights on the routed chain")
    return [b/(n+e) for n in ("current_190","chain_omissions") for e in (".md",".py",".json")] + [
            REV/("2026-12-13-current190"+e) for e in (".md",".py",".json")]


def verify_rank_six_shift():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    k,s,u=read(b/"known.json"),read(b/"shift.json"),read(b/"rank.json")
    v,r=read(REV/"2026-12-13-cartan-shift.json"),read(REV/"2026-12-13-cartan-rank.json")
    z=v["optimizer"]
    require(s["removed"]==v["known"]==k["graphs"]==188 and
            v["centered"]==54144 and v["scalar_probes"]==4324 and
            k["determinant"]==-49152 and k["coefficient_checks"]==184240 and
            k["mixed"]["reference"]==v["digest"] and k["mixed"]["independent"]==[5,5,6] and
            [k["pure_rank"],k["formal_rank"]]==[67,73] and
            [v["integrated_rank"][i]["det"] for i in ("real","rational")]==[627088192,370157707],
            "Independent all-input reconstruction for the 188 integrated six-loop rows")
    h=s["ranks"]["shifted"]
    require(s["graphs"]==1293==1303-len(s["dropped"]) and
            h["total"]==z["cost"]==2490 and h["histogram"]=={"1":127,"2":1135,"3":31} and
            h["support"]==[1293,1293,38] and z["intersections"]==s["proof"]["intersections"]==177 and
            z["retained"]==s["proof"]["surviving"]==1 and z["savings"]==s["proof"]["score"]==[117,17]
            and s["floors_10_14"]==[-80969708182,-40061454448,-11380312933],
            "Sharp trivalent shifts and finite signs")
    require(len(r["spectra"])==7 and len(r["checks"])==7 and
            sorted(u["common_s"])==sorted(r["checks"]["common"]), "Bare Cartan inertia")
    return ([b/(n+e) for n in ("known","shift","rank") for e in (".py",".json",".md")] +
            [REV/("2026-12-13-cartan-"+n+e) for n in ("shift","rank") for e in (".py",".json",".md")])


def verify_finite_endpoint():
    b=ROOT/"explore/twisted-holography-N4/annular-handle/perpendicular"
    s,r=read(b/"finite_tags.json"),read(REV/"2026-12-13-finite-tags.json")
    require(len(s["endpoints"])==r["sizes"]==32 and s["dimensions"]==r["dimensions"][:25] and
            r["normal"][:2]==[[1,0,0,2239488],[0,1,24,-17915904]] and
            s["ghost"]=={"paths":32,"trace":-32,"paired":-768} and r["even"][1]==[4,32,768]
            and r["bounds"]==[[1,4],[2,77],[3,610],[4,2956]] and r["rank_three"]=={"ghost":-44,"normal":6,"paired":-1584}
            and r["triple"]=={"ghost":24,"endpoint":-9,"joint":-216},
            "Finite-rank endpoint exclusions and local Ward ambiguities")
    return [b/("finite_tags"+e) for e in (".md",".py",".json")] + [
            REV/("2026-12-13-finite-tags"+e) for e in (".md",".py",".json")]


def verify_current358():
    b=ROOT/"explore/circuit-general/bulk3-angular/wagner"
    s,r=read(b/"current_358.json"),read(REV/"2026-12-13-current358.json")
    t=r["tensor"]
    require(t["automorphisms"]==s["tensor"]["automorphisms"]==8 and
            t["equations"]==s["tensor"]["equations"]==303 and t["rank"]==s["tensor"]["rank"]==46 and
            t["period_rank"]==2 and [t["signs"].count(i) for i in (1,-1,0)]==[20,23,5] and
            r["cubature"]["solves"]==882 and s["shapes"]==r["shifts"]["shapes"]==103124 and
            r["shifts"]["operations"]==s["shifts"] and r["shifts"]["deleted"]==33063 and r["shifts"]["kept"]==100383
            and s["terminal_terms"]==sum(r["terminal"]["counts"].values())==534228 and s["plane_rows"]==31904,
            "Shift with true deletions at level eight and the full first tensor on graph 358")
    return [b/("current_358"+e) for e in (".md",".py",".json")] + [
            REV/("2026-12-13-current358"+e) for e in (".md",".py",".json")]


def verify_dipole_and_bipolar():
    a=ROOT/"explore/circuit-general/bulk3-angular"
    b=ROOT/"explore/five-d-cs-costello/order-six/paired-extra"
    s,r=read(a/"simultaneous.json"),read(REV/"2026-12-13-dipole-determinant.json")
    require(len(s["charts"])==len(r["graphs"])==22 and r["degree12"]==1820 and
            sum(x["count"] for x in s["series"]["checks"])==r["determinants"]==343 and
            s["series"]["bare"]==r["volume"]=="-1/587865600000" and
            s["series"]["samples"][0][1]=="62/441","Joint dipole moments and triangular inversion")
    j,t=read(b/"bipolar.json"),read(REV/"2026-12-13-bipolar.json")
    require(j["rows"]==9716 and j["digest"]==t["digest"] and
            j["counts"]==t["counts"]==dict(product=190793805,excluded=6499433,improved=5965) and
            [t[k] for k in ("systems","orientations","dilates")]==[1092,63712,445984] and
            [u["slack_floor_micro"] for u in t["dual"]]==[92178,10213],
            "Simultaneous orientation exclusion at sixth order")
    for k,z,limits in zip(("2","4"),t["dual"],([-17512610,17512608],[-2210953,2210953])):
        require(j["answers"][k]["limits_milli"]==z["limits"]==limits and
                j["answers"][k]["radius"]==z["radius"],"Bipolar dual extrema")
    return ([d/(name+e) for d,name in ((a,"simultaneous"),(b,"bipolar"),
             (REV,"2026-12-13-dipole-determinant"),(REV,"2026-12-13-bipolar"))
             for e in (".md",".py",".json")] + [REV/"2026-12-13-bipolar.cpp"])


def verify_dipole_coupling():
    a=ROOT/"explore/circuit-general/bulk3-angular"
    s,r=read(a/"coupling.json"),read(REV/"2026-12-13-weighted-jacobi.json")
    require([t["index"] for t in s["charts"]]==[v["index"] for v in r["exteriors"]] and
            len(s["charts"])==22 and len(s["checks"])==len(r["modes"])==6 and
            sum(v["count"] for v in r["diagonal"])==486 and
            r["diagonal"][0]["diagonal"][1]=="-1/28224" and
            s["graph0"]==r["slope_checks"] and len(s["graph0"])==13 and
            s["graph0"][1]=="-1/735","Exact dipole correlation and weighted Jacobi moments")
    return [b/(name+e) for b,name in ((a,"coupling"),(REV,"2026-12-13-weighted-jacobi"))
            for e in (".md",".py",".json")]


def verify_cartan_star():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    s,t=read(b/"star.json"),read(REV/"2026-12-13-cartan-star.json")
    require(s["outputs_sha256"]==t["rows_sha256"] and s["outer_factor"]==t["dual_factor"]=="512/45045" and
            t["checks"]==sum(t["signs"].values())==694 and sum(s["sizes"].values())==62 and
            s["ungrouped"]["total"]==2366 and s["floors_10_14"]==[-87699798151,-39798353223,-11380312933],
            "Both triangles in the trivalent reduction")
    for n,cost in (("five",125),("six",1167)):
        require(s[n+"_loop"]["histogram"]==t[n] and
                sum(int(k)*v for k,v in t[n].items())==s[n+"_loop"]["total"]==cost,
                "Exact grouped ranks")
    z=t["grouped"]
    require(z["sextic"]==s["grouped_proof"]["sextic"]==17 and
            s["grouped_proof"]["saving"]==z["max_saved"]==47 and
            z["forced"]==135 and len(z["solutions"])==2, "Sharp cost under grouped shifts")
    return [a/(name+e) for a,name in ((b,"star"),(REV,"2026-12-13-cartan-star"))
            for e in (".md",".py",".json")]


def verify_marked_replacements():
    b=ROOT/"explore/circuit-general/six-loop-three-dimensions/general/networks"
    x,y=read(b/"marked.json"),read(b/"factors.json")
    m,f=read(REV/"2026-12-13-networks.json"),read(REV/"2026-12-13-network-factor.json")
    table={tuple(t["lengths"]):t for t in x["cases"]}
    require(x["prime"]==1000003 and x["nodes"]==223724 and x["supported"]==158584 and
            len(table)==len(x["cases"])==m["marked"]==m["determinants"]==437 and
            sum(t["orbit"] for t in table.values())==m["labelled"]==4680 and
            {str(k):sum(L[0]==k for L in table) for k in (1,2,3)}==m["lengths"]=={"1":151,"2":175,"3":111},
            "All designated chains on the complete five-vertex graph")
    for row in table.values():
        (a,c,d),(e,g,h),(i,j,k)=row["residues"]
        require((a*(g*k-h*j)+c*(h*i-e*k)+d*(e*j-g*i))%x["prime"]==row["det"]!=0,
                "Marked rank certificate")
    old=read(b.parent/"dipole.json")
    require(m["previous"]==54 and all(table[tuple(t["lengths"])]["residues"]==t["coefficients_mod_p"]
            for t in old["cases"]) and x["matrices"]==old["source_matrices"] and
            m["minimum"]==min(t["det"] for t in table.values())==2826 and
            m["original"]["tests"]==m["original"]["nonzero"]==3933 and len(m["integration"])==9 and
            all(table[tuple(t["lengths"])][k]==t[k] for t in m["integration"] for k in ("residues","sha256")),
            "Earlier overlap and original cofactor checks")
    require(sum(t["expressions"] for t in y["census"])==f["census"]["expressions"]==20754 and
            len(f["trials"])==30 and sum(t["solves"] for t in f["trials"])==1701 and
            {t["determinant"] for t in f["trials"]}=={1,5,-3} and
            [t["ratio"] for t in y["samples"]]==[t["ratio"] for t in m["networks"]]==
            ["1/18","1/8580","1/30030","1/1922980500","1/518918400"] and
            sum(t["determinants"] for t in m["networks"])==216,
            "Network transfer at arbitrary depth")
    return ([b/name for name in ("README.md","marked.json","marked.py","factors.json","factors.py")]+
            [REV/("2026-12-13-"+name+ext) for name in ("network-factor","networks")
             for ext in (".md",".py",".json")]+[REV/"2026-12-13-networks.cpp"])


def verify_core_and_sweep():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    s,t=read(b/"core.json"),read(REV/"2026-12-13-cartan-core.json")
    require(s["evaluations_sha256"]==t["replay_sha256"] and t["graphs"]==598 and
            s["nodes"]==123 and len(s["cubature"])==32 and s["tests"]==t["tests"]==190 and
            {k:x["rank"] for k,x in s["ranks"].items()}==t["ranks"] and len(t["ranks"])==14 and
            sum(t["ranks"].values())==s["total"]==t["total"]==33,
            "Integrate all three mark fractions on each residual six-loop graph")
    c=b.parent/"paired-extra"
    j,v=read(c/"sweep.json"),read(REV/"2026-12-13-sweep.json")
    n=j["counts"]
    require(j["digest"]==v["digest"] and j["rows"]==v["assignments"]==n["improved"]==9716 and
            n==v["counts"] and n["product"]==190793805 and n["moment_cells"]==171080798 and
            n["moment_excluded_millionths"]==110883581449333 and
            [z["slack_floor_micro"] for z in v["dual"]]==[21277,8865],"Joint flow area inequality")
    for k,z,limits in zip(("2","4"),v["dual"],([-6081043,6081041],[-714959,714958])):
        require(j["answers"][k]["limits_milli"]==z["limits"]==limits and
                j["answers"][k]["radius"]==z["radius"],"Paired sweep certificates")
    return ([d/(name+e) for d,name in ((b,"core"),(c,"sweep"),
             (REV,"2026-12-13-cartan-core"),(REV,"2026-12-13-sweep"))
             for e in (".md",".py",".json")] + [b/"core_main.cpp",c/"sweep.cpp",
             REV/"2026-12-13-cartan-core.cpp",REV/"2026-12-13-sweep.cpp"])


def verify_degree_three_level():
    b=ROOT/"explore/physics/3d-induced-level"
    x,y,z=read(b/"level_three.json"),read(b/"level_three_lift.json"),read(REV/"2026-12-13-level-three.json")
    lower=[t for t in z["ranks"] if not t["section"] and not t["augment"]]
    require([t["generic"] for t in lower]==[t["rank"] for t in y["low"]]+[x["rank"]]==[1,5,14,30,53,82,113] and
            [t["at_minus_two"] for t in lower]==[t["resonant_rank"] for t in y["low"]]+[111] and
            [t["generic"] for t in z["ranks"] if t["augment"]]==[54,y["sharp"]["rank"]]==[54,83],
            "Degree-three quotient ranks and sharp charge-dependent nilpotence")
    require([t["n"] for t in y["lifts"]]==[t["n"] for t in z["dual"]]==[11,12] and
            [len(t["solutions"]) for t in z["dual"]]==[2,6] and
            all(t["samples"]>t["maximum"] for t in y["lifts"]), "Low obstructions and independent polynomial lifts")
    return [a/(n+e) for a,n in ((b,"level_three"),(b,"level_three_lift"),(REV,"2026-12-13-level-three"))
            for e in (".md",".py",".json")]


def verify_five_mark_integrals():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,y=read(b/"fractions5.json"),read(REV/"2026-12-13-cartan-fractions5.json")
    require(sum(x["term_counts"].values())==sum(y["graphs"]["cases"].values())==694 and
            y["graphs"]["zero_corners"]==x["term_counts"]["pair_1"]==44 and
            [len(t["graphs"]) for t in x["cores"]]==[13,8,19,22] and
            sorted(len(t["graphs"]) for t in x["cores"])==y["graphs"]["cores"] and
            [t["rank"] for t in x["cores"]]==[a for a,_,_ in y["determinants"]]==[2,3,2,3] and
            all(lo<=hi and lo*hi>0 for _,lo,hi in y["determinants"]) and
            y["round_corner"]["moments"]==45 and (y["angular"],y["sectors"])==(477,196) and
            x["total"]==10 and x["total"]+read(b/"core.json")["total"]==43,
            "Position integrals, singular corners and rank on each five-loop core")
    return [a/(n+e) for a,n in ((b,"fractions5"),(REV,"2026-12-13-cartan-fractions5"))
            for e in (".md",".py",".json")]


def verify_core_tripod():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,y=read(b/"tripod.json"),read(REV/"2026-12-13-tripod.json")
    require(x["stars"]==y["stars"]==140 and x["residual_tests"]==1120 and
            len(x["cores"])==14 and x["tables"]==y["tables"]==15 and
            x["nodes"]*15==y["moments"]==26130 and
            all(x[k]==y[k] for k in ("star_sha256","moment_sha256","rule_sha256","control_minor"))
            and Fraction(x["control_minor"])<0,"Tripod moments and their reverse evaluation")
    return [a/(n+e) for a,n in ((b,"tripod"),(REV,"2026-12-13-tripod"))
            for e in (".md",".py",".json")]


def verify_orbit_ranks():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,y=read(b/"orbits.json"),read(REV/"2026-12-13-cartan-orbits.json")
    require(x["tests"]==[0,3,5,2,4,6] and x["rank"]==65 and x["known"]==32 and
            x["evaluations"]==13388 and y["placements"]==4144 and len(x["rows"])==14 and
            sum(v["graphs"] for v in x["rows"].values())==599 and
            sum(len(v["matrix"]) for v in y["rows"].values())==24,"Six tests before all shifts")
    for k,v in x["rows"].items():
        z=y["rows"][k]
        require(v["matrix"][:len(z["matrix"])]==z["matrix"] and v["det"]!=0 and
                v["rank"]==z["total"] and v["known"]==z["known"] and
                v["planar"]==(z["max_faces"]==7) and v["rank"]-v["known"]==2+int(v["planar"]),
                "Orbit-summed density rank and direct ribbon check")
    return [a/(n+e) for a,n in ((b,"orbits"),(REV,"2026-12-13-cartan-orbits"))
            for e in (".md",".py",".json")]


def verify_network_all():
    x=read(REV/"2026-12-13-networks-full.json")
    s=read(ROOT/"explore/circuit-general/six-loop-three-dimensions/general/networks/marked.json")
    require(x["prior"]==9 and x["new"]==428 and len(s["cases"])==x["total"]==437 and
            s["supported"]==x["supported"]==158584 and x["channel_entries"]==3933 and
            x["polynomial_entries"]==207903624==437*3*158584 and
            x["full_sha256"]=="e3cb3f289e023fe1cf597c5ea4f05638705d0cc4def06e3dd4d75a6664a69415",
            "Full second marked-network interpolation")
    p,=[r for r in x["bounds"] if (r["added_loops"],r["order"])==(1,1)]
    require(p["all_grid"]==1006590 and sum(t["expressions"] for t in p["by_length"])==7867,
            "Simultaneous integral source bound")
    return [REV/("2026-12-13-networks-full"+e) for e in (".md",".py",".cpp",".json")]


def verify_four_lengths():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,y=read(b/"four_lengths.json"),read(REV/"2026-12-13-four-lengths.json")
    require(x["counts"]==y["counts"]==dict(choices=1680,zero_C_at_origin=42,proportional=0,
            vanishing_arm_slope=94) and x["sha256"]==y["sha256"] and len(x["trees"])==14 and
            y["determinants"]==40320 and y["derivatives"]==10080 and x["example"]==
            dict(terms=78,vector=["-2","-2/3","2","2"],value="5*pi/9-2*sqrt(3)/3"),
            "Four lengths, all incident triples and fourth-edge choices")
    return [a/(n+e) for a,n in ((b,"four_lengths"),(REV,"2026-12-13-four-lengths"))
            for e in (".md",".py",".json")]


def verify_sharp_poles():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    v,w,r=read(b/"post.json"),read(b/"poles.json"),read(REV/"2026-12-13-cartan-poles.json")
    require([v["core"],v["rank"],v["placements"]]==[64,3,7] and len(v["per_graph"])==7 and
            [w["nodes"],r["nodes"]]==[259,123] and w["rank"]==sum(x["rank"] for x in w["cores"].values())==33 and
            len(w["cores"])==len(r["cores"])==14 and
            sum(x["placements"] for x in w["cores"].values())==r["placements"]==598,
            "Tripod tables and rank")
    for k,y in w["cores"].items():
        require(r["cores"][k]=={t:y[t] for t in ("root","at_root")} and
                sum(bool(n) for n in y["at_root"])==y["rank"]==len(y["degrees"]) and
                all(max(d[:3])<=6 and d[3]<=11 for d in y["degrees"]), "Sharp poles and tripod degrees")
    require([6,6,6,11] in w["cores"]["59"]["degrees"], "Degree sharpness")
    x=read(b/"orbits5.json")
    require(x["rank"]==20 and x["known"]==10 and x["digits"]==60 and
            [(r["automorphisms"],r["rank"],r["known"]) for r in x["records"]]==
            [(12,4,2),(48,6,3),(16,4,2),(4,6,3)] and
            min(r["error_below_power"] for r in x["records"])==87,"Five-loop orbit minors")
    return [a/(n+e) for a,n in ((b,"orbits5"),(b,"post"),(b,"poles"),(REV,"2026-12-13-cartan-poles"))
            for e in (".md",".py",".json")]


def verify_degree_three_d4():
    b=ROOT/"explore/physics/3d-induced-level"
    q,u,r,c,g=[read(b/(n+".json")) for n in
               ("level_three_bottom","pure_three_rank","pure_three_resonance","pure_three_four","pure_three_four_lift")]
    a,h=[read(REV/("2026-12-13-pure-three-"+n+".json")) for n in ("rank","four")]
    require(q["factor"]=="b*k*(b + 1)/2" and [t["rank"] for t in q["spins"]]==[1,1,2,3,4] and
            [t["spin"] for t in q["spins"]]==list(range(10,15)),"Level count-zero correction")
    require([z["generic"]["image"] for z in u["uniform"]]==[2,3] and
            [[s["image"] for s in t["tests"]] for t in a["ranks"]]==[[0],[2,3,3],[3,3,3],[3],[3]] and
            r["pairing"]==10 and [s["pairing"] for s in a["resonance"]]==[10]*6,"Second-order ranks")
    require(h["fourth"]["residues"]==c["residues"] and h["gauge"]["quartic_relation"] and
            [t["generic"]["extension"] for t in g]==[0,2] and
            [(t["n"],t["gain"]) for t in h["ghosts"]]==[(5,0)]*5+[(6,2)]*5,
            "Double curls and lifts of all ghost generators")
    return [a/(n+e) for a,n in
            ([(b,t) for t in ("level_three_bottom","pure_three_rank","pure_three_resonance",
                               "pure_three_four","pure_three_four_lift")]+
             [(REV,"2026-12-13-pure-three-"+t) for t in ("rank","four")])
            for e in (".md",".py",".json")]+[REV/"2026-12-13-level-three-bottom.md"]


def verify_support_minimum():
    b=ROOT/"explore/circuit-general/source-support"
    x,y=read(b/"verify.json"),read(REV/"2026-12-13-dipole-support.json")
    require(x["path"]["charts"]==36 and x["ladder"]["charts"]==108 and
            x["zeros"]["triples"]==1970 and x["integrals"]["moments"]==4950 and
            x["integrals"]["examples"][1][-1]=="1/5225472000" and
            x["integrals"]["examples"][2][-1]=="41/5225472000","Source support and marked examples")
    require(sum(t["checks"] for t in y["plane"])==80 and
            y["plane"][-1]["bare"]=="1/10368000" and
            [t["n"] for t in y["space"]]==list(range(2,21)) and
            all(len(t["density"])==3 and all(Fraction(q)*(-1)**(t["n"]-1)>0 for q in t["density"]) for t in y["space"]),
            "Independent signed spatial determinants and planar periods")
    return [b/n for n in ("README.md","verify.py","verify.json")]+[
        REV/("2026-12-13-dipole-support"+e) for e in (".md",".py",".json")]


def verify_adjacent_pairs():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    names=("adjacent","adjacent5","moving","five_lengths","five_control","fold")
    reviews=("cartan-adjacent","cartan-fold","cartan-moving","five-lengths")
    x,f,m,h,c,g=(read(b/(n+".json")) for n in names)
    y,j,k,w=(read(REV/("2026-12-13-"+n+".json")) for n in reviews)
    require(x["identities"]==6 and x["pairs"]==168 and x["rayleigh"]==18 and
            x["genus"]=={"5":18,"1":24,"0":12} and
            (y["determinants"],y["max_genus"],y["max_letter"])==(192,5,1),"Two-terminal transport")
    for a,d in x["cores"].items():
        r=y["cores"][a]
        require(d["transport"]==r["transport"] and d["rational"]==r["elementary"] and
                [[a,c,b0,e] for a,b0,c,e in zip(*d["constant"],*d["linear"])]==r["pencils"][:5],
                "Four-terminal network and word genera")
    require([h["orders"],h["placements"],h["ranks"],h["determinants"],h["identities"]]==
            [84,328,20,2688,17] and h["sha256"]==w["triangles"]["large_digest"] and
            w["triangles"]["determinants"]==3264 and c["triples"]==16 and
            c["unit"]=="2*sqrt(2)*pi*(log(3)-1)/3","Triangle quadrature")
    require(m["laurent"]==k["laurent"] and m["cleared"]==k["cleared"] and
            m["laurent"][:3]==[0,0,20066661] and m["laurent"][-1]==820492939 and
            (m["settings"],k["settings"])==(3626,9324),"Survival of the pole")
    r=j["placements"]
    require(g["six"]["output_hash"]==r["digest"] and g["six"]["counts"]==r["terms"]==[389,57,99]
            and sum(r["ranks"])==33 and [f["terms"],f["rank"],f["dimension"]]==[149,10,6]
            and sum(t["terms"] for t in g["dimensions"].values())==1292,"Five and six-loop split")
    for i,v in enumerate(w["adjacent"]):
        u=f["cores"][str(i)]
        require(u["integrated"][-2:]==v["pair"] and all(u["pencils"][t]==v[t] for t in ("constant","linear"))
                and not set(map(int,u["marked"])).intersection(u["integrated"]),"Fixed marked edge")
    return ([b/(n+e) for n in names for e in (".md",".py",".json")]+
            [REV/("2026-12-13-"+n+e) for n in reviews for e in (".md",".py",".json")])


def verify_degree_three_six():
    b=ROOT/"explore/physics/3d-induced-level"
    names=("pure_three_four_complete","pure_three_six","pure_three_six_complete")
    reviews=("pure-three-four-complete","pure-three-six")
    x,y,z=(read(b/(n+".json")) for n in names)
    h,r=(read(REV/("2026-12-13-"+n+".json")) for n in reviews)
    require(len(x)==len(h)==2 and all(t["image"]==4 and t["ghost_seven"][1]==2 for t in x)
            and all(t["total_ranks"][2]-t["total_ranks"][1]==27 and
                    t["ghost_ranks"][1]-t["ghost_ranks"][0]==2 for t in h),
            "Fourth order on the reciprocal double charges")
    require([t["after"]-t["before"] for t in y]==[0,1] and
            [t["before"] for t in z["tests"]]==[399,399,398,398,399] and
            all(t["after"]==t["before"]+1 for t in z["tests"]) and
            [(t["homogeneous"],t["extended"]) for t in r]==[(399,400),(398,399),(399,400)],
            "Sixth-order compatibility and low jet witnesses")
    return ([b/(n+e) for n in names for e in (".md",".py",".json")]+
            [REV/("2026-12-13-"+n+e) for n in reviews for e in (".md",".py",".json")])


def verify_triangle_six():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,y,z=read(b/"genus.json"),read(b/"six_lengths.json"),read(REV/"2026-12-13-cartan-genus.json")
    require(x["orders"]==y["ordered"]==84 and x["sums"]==y["rank"]==20 and
            x["hermite"]==54 and x["transport"]==10 and x["conics"]==16 and
            z["identities"]==11 and z["scale_power"]==70 and len(z["inner"])==10 and z["outer"]>0,
            "Conic reduction and two independent angle controls")
    require(y["initial"]==328 and y["dimension"]==y["cores"]==8 and
            sum(y["checks"].values())==101 and y["checks"]["control"]==7 and
            y["control"]=="4*pi/3*(H(1)-H(1/5))","Sixth integration and definite dilogarithm test")
    return [a/(n+e) for a,n in ((b,"genus"),(b,"six_lengths"),(REV,"2026-12-13-cartan-genus"))
            for e in (".md",".py",".json")]


def verify_direct_currents():
    b=ROOT/"explore/circuit-general/source-support"
    x=read(b/"check_words.json")
    require([(v["words"],v["free"]) for v in x["formal"]]==[(6188,2002),(12650,8855)]
            and sum(v["words"] for v in x["physical"])==8680 and
            sum(v["exterior"] for v in x["physical"])==8405,"Order independence and original current moments")
    return [b/n for n in ("README.md","words.md","words.py","check_words.json","check_words.py")]+[
            REV/"2026-12-13-source-words.md"]


def verify_outer_periods():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,y=read(b/"periods.json"),read(REV/"2026-12-13-six-lengths.json")
    require(x["moments"]==259 and x["common"]=="21/6815744" and
            [len(x["checks"][s]) for s in ("adjacent","adjacent5")]==[6,3],
            "Radial endpoint bounds and outer periods")
    for u in x["checks"].values():
        for v in u.values():
            (a,c),(d,e)=([Fraction(t) for t in row] for row in v["rows"])
            require(a*e-c*d==Fraction(v["determinant"])!=0 and len(set(v["shifts"]))==3,
                    "Two independent coefficient controls")
    require(y["terms"]==300 and y["tail_before_factor_below_power_of_ten"]==-100 and
            int(y["floor_at_10_90"])==472912124750162141089247965636108621537625730981543613375803859779874251765130890099687840,
            "Six-length scalar control by a positive series")
    return [a/(n+e) for a,n in ((b,"periods"),(REV,"2026-12-13-six-lengths")) for e in (".md",".py",".json")]


def verify_current204():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    x,y=read(b/"current_204.json"),read(REV/"2026-12-13-current204.json")
    require([x["index"],x["rank"],x["equations"],x["automorphisms"]]==[204,43,157,4] and
            [len(t) for t in x["currents"]]==[3]*16 and len(x["moment_checks"])==42 and
            all(y["tensor"]["crossings"][i][k]==v for i,r in x["crossings"].items() for k,v in r.items()) and y["tensor"]["conditional_rank"]==4 and
            x["crossings"]["left"]["first_positive"]=={"1":3,"9":37},
            "Graph 204 original currents and transitions")
    require(y["solves"]==6174 and y["tree_minors"]==462 and len(x["integrals"])==len(y["integrals"])==9 and
            [sum(len(a[t]) if t=="simple_poles" else a[t] for a in x["integrals"])
             for t in ("scalar_terms","groups","plane_rows","simple_poles")]==
            [910618,663813,193338,1295],"Graph 204 archive totals")
    for a,r in zip(x["integrals"],y["integrals"]):
        require(a["slot"]==r["slot"] and a["plane_rows"]==r["rows"] and
                a["channels"]==r["real_euler"]["channels"],"Graph 204 terminal Euler channels")
    return [a/(n+e) for a,n in ((b,"current_204"),(REV,"2026-12-13-current204")) for e in (".md",".py",".json")]


def verify_spatial_ladders():
    b=ROOT/"explore/circuit-general/source-support"
    x,w=read(b/"ladder.json"),read(b/"weight.json")
    p=[json.loads(t) for t in (REV/"2026-12-13-support-period.jsonl").read_text().splitlines()]
    a,d,r=(read(REV/("2026-12-13-"+t+".json")) for t in
           ("source-support-six","source-support-seven","support-seven"))
    require([v["n"] for v in x]==list(range(2,8)) and [v["channels"] for v in x[:4]]==[v["channels"] for v in p]
            and [v["forests"] for v in p]==[1,4,20,95] and
            [int(v["floor_at_10_24"]) for v in x[-2:]]==[-1231949987,112780],"Signed scalar controls")
    require(x[4]["channels"]==a["terminal"]["channels"] and
            x[5]["channels"]==d["terminal"]["channels"]==r["channels"] and
            x[5]["channels"]["z9"]=="567188446871/117690693120" and d["rank"]==131 and
            [x[4]["plane_rows"],a["terminal"]["plane_rows"],x[5]["plane_rows"],r["rows"]]==
            [5528,11178,30119,35453] and d["terminal"]["plane_sha256"]==x[5]["plane_sha256"],
            "Two endpoint choices and real Euler integrations")
    require(w["angular"]==6156 and w["signed_matches"]==4 and
            [w["path"][str(j)]["bound"] for j in range(2,13)]==[3]+list(range(3,22,2)),
            "Shifted angular convolution and endpoint triangle")
    scope=read(REV/"2026-12-13-spatial-scope.json")
    require([t["core"]["deletion_tests"] for t in scope]==[56,79] and
            [t["shell"]["clusters"] for t in scope]==[189,1458] and
            [t["floor_at_10_24"] for t in scope]==[-1231949987,112780],"Spatial scope and signs")
    return ([REV/("2026-12-13-spatial-scope"+e) for e in (".md",".py",".json")]
            +[b/n for n in ("README.md","ladder.md","ladder.json","ladder.py","weight.md","weight.py","weight.json")]
            +[REV/("2026-12-13-"+n+e) for n in ("source-support-six","source-support-seven","support-seven")
              for e in (".md",".py",".json")]+[REV/("2026-12-13-support-period"+e) for e in (".md",".py",".jsonl")]
            +[REV/"2026-12-13-support-weight.md"])


def verify_marked_angles():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,y=read(b/"periods5.json"),read(b/"triangle5.json")
    (a,c),(d,e),(s,t)=x["coefficients"]
    p=x["modulus"]
    require(x["placements"]==[97,106] and x["settings"]==12691 and p==1000001633 and
            (a*e-c*d)%p==x["determinant"]==913009007 and [(a+d)%p,(c+e)%p]==[s,t]==[688098352,484564983],
            "Physical residues in both adjacent angle coordinates")
    require([sum(r["counts"].values()) for r in y["cores"].values()]==[29,58] and
            y["controls"]["monomials"]==1332 and y["controls"]["scalars"]["opposite"]=="8/45",
            "All 87 terms with one distinguished square root")
    return [b/(n+e) for n in ("periods5","triangle5") for e in (".md",".py",".json")]+[b/"periods5.cpp"]


def verify_response_fibers():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,y,z=read(b/"fiber.json"),read(REV/"2026-12-13-cartan-fiber.json"),read(b/"seven5.json")
    require(x["charts"]==72 and y["charts"]==80 and y["coefficients"]==2560 and
            len(x["cores"])==len(y["controls"])==8 and
            [k for k,v in x["cores"].items() if v["box"]["split"]]==["56","59","61","62","64"],
            "Two residual integrations and five split discriminants")
    for k,v in x["cores"].items():
        q=y["controls"][k]
        s=v["box"]
        e=Fraction(s["epsilon"])
        require(v["determinant"]==q["tree"] and v["beta_terms"]==q["beta"] and v["box"]["split"]==q["direct"] and
                Fraction(s["positive_margin"])>0 and Fraction(q["box_floor"])>0 and
                2*e*e==Fraction(s["control"])*Fraction(s["jacobian"])*abs(Fraction(s["beta"]))*(1+e),
                "Inverse chart and independent box positivity")
    require([t["terms"] for t in z["cores"]]==[17,45] and z["transports"]==2 and
            z["control"]["seven"]=="-88*sqrt(3)*(-4 + sqrt(2))/81","Seventh marked length")
    return [a/(n+e) for a,n in ((b,"fiber"),(b,"seven5"),(REV,"2026-12-13-cartan-fiber"))
            for e in (".md",".py",".json")]


def verify_common_angles():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    a,l,p=(read(b/(n+".json")) for n in ("adjacent7","lift","positive"))
    require(len(a["cores"])==6 and all(x["tests"]==32 for x in a["cores"].values())
            and [x["rank"] for x in a["hermite"]]==[27,53] and a["transports"]==2,
            "Six triangle-free cores and fixed-shape integration")
    c=[[Fraction(x) for x in row] for row in l["coefficients"]]
    require(len(l["streams"])==6 and len(c)==3 and [sum(v) for v in zip(*c[:2])]==c[2]
            and all(x> -y*Fraction(149,1293)>0 for x,y in c),"Two physical angle coefficients")
    m=16117171190016588647695700754212
    low,high=map(Fraction,l["enclosure"])
    require(p["denominator"]==10**32 and [i[0] for i in p["enclosures"]]==
            [301968091300593869048888445164445,6860180148688401831430126125725]
            and all(y-x==1 for x,y in p["enclosures"]) and m<10**21*low<10**21*high<m+1,
            "Certified angle contribution at one marked control")
    return [b/(n+e) for n in ("adjacent7","lift","positive") for e in (".md",".py",".json")]


def verify_cartan_ninth():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    s,t=read(b/"ninth.json"),read(b/"adjacent7test.json")["cores"]
    u=read(REV/"2026-12-13-cartan-ninth.json")
    require(s["checks"]==59 and set(s["cores"])==set(u["cores"]) and len(s["cores"])==8
            and u["solves"]==1314 and u["transport"]==50 and all(len(x)==3 for x in u["cores"].values())
            and u["control"]==dict(coefficient="202353/1771787248000000",log_argument="542573/542082"),
            "Ninth integration and independent response charts")
    rows=[t[str(i)] for i in (49,52,53,54,57,65)]
    require(sum(x["placements"] for x in rows)==358 and [x["tested_rank"] for x in rows]==[2,2,3,2,2,2]
            and all(x["tested_rank"]==x["rank"] for x in rows)
            and [x["residual_rank"] for x in rows]==[1,1,1,1,2,2],"Physical ranks on six adjacent cores")
    return [p/(n+e) for p,n in ((b,"adjacent7test"),(b,"ninth"),(REV,"2026-12-13-cartan-ninth"))
            for e in (".md",".py",".json")]


def verify_source_completion():
    b=ROOT/"explore/circuit-general/source-support"
    names=["source-support-weight","spatial-cores","universal-frame","plane-rigidity","theta-charge","changing"]
    a,d,r,p,t,x=[read(REV/("2026-12-13-"+n+".json")) for n in names]
    y,u,o=[read(b/(n+".json")) for n in ("changing","universal","orders")]
    require([sum(z[k] for z in a["summary"]) for k in ("total","planar","passed","wider")]==[76,34,30,10]
            and sum(z["cores"] for z in d)==76 and sum(z["classes"] for z in d)==108
            and all(Fraction(z["H3"]["density"]) for z in a["cores"])
            and sum(bool(z["H2"] and Fraction(z["H2"]["density"])) for z in a["cores"])==43
            and r["six"]["tested"]==119 and r["six"]["total_minors"]==2003,
            "Common six-loop source and independent cycle bases")
    require([sum(z[k] for z in p) for k in ("graphs","trials")]==[696,9516]
            and sum(z["signed_cofactors"] for z in u["ladders"])==348
            and [z["n"] for z in u["ladders"]]==list(range(2,8))
            and all(z["common"] for z in u["ladders"]),"Mixed determinant and one prescribed column")
    m=u["moments"]
    require(m["bare"]==int(t["bare"])==0 and m["first"]==list(map(int,t["first"]))==[0]*21
            and all(m[k]==t[k] for k in ("second","nonzero"))
            and m["nonzero"]==196 and m["second"][15][16]=="1/2160" and t["rank"]==4,
            "The first nonzero order with two prescribed charges")
    active={z["case"] for z in y["rows"] if z["weight"] is not None}
    require(active=={z["index"] for z in x["rows"] if z["primal"] or z["dual"]}
            and len(active)==46 and len(x["family"])==26
            and [z["case"] for z in o]==[17,34,38,54,61,66,71]
            and len(active.union(z["case"] for z in o))==53
            and [sum(s[k] for z in o for s in z["steps"]) for k in ("divisors","compatible")]==[986,4229],
            "Three-terminal recursion and disjoint planar orders")
    return [f/(n+e) for f,l in ((REV,["2026-12-13-"+k for k in names]),(b,["changing","universal","orders"]))
            for n in l for e in (".md",".py",".json")]


def verify_spin_eleven():
    b=ROOT/"explore/physics/3d-induced-level"
    x,y,z=[read(b/("level_eleven"+s+".json")) for s in ("","_all","_poles")]
    u,v=[read(REV/("2026-12-13-level-eleven"+s+".json")) for s in ("","-roots")]
    require(x["tests"]=={"D squared":6471,"order two":2685,"order four":605,"translation":6284}
            and sorted(t["b"] for t in x["ratios"])==[-3,-2,2,3]
            and all(t["rank_four"]==863 for t in x["ratios"]) and len(u["results"])==4
            and all(any(t[:3]==[1,5,3325] and t[3]==1679 for t in a["intervals"]) for a in u["results"]),
            "Spin eleven raw and derivative-quotient ranks")
    require(y["odd"]["rank"]==863 and [t["rank"] for t in v["roots"]]==[504,524,720]
            and [z[t]["rank"] for t in ("source","target","two","eight")]==
            [t[0] for t in v["poles"]]==[23,297,321,3],
            "Real unequal-square charge pairs and residual count-four image")
    return [p/(n+e) for p,n in ((b,"level_eleven"),(b,"level_eleven_all"),
              (REV,"2026-12-13-level-eleven"),(REV,"2026-12-13-level-eleven-roots"))
            for e in (".md",".py",".json")]+[b/("level_eleven_poles"+e) for e in (".py",".json")]


def verify_current288():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    x,r=read(b/"current_288.json"),read(REV/"2026-12-13-current288.json")
    s=read(b/"sharp_288.json")
    t=r["tensor"]["directions"]
    require([x["index"],x["rank"],x["equations"],x["automorphisms"]]==[288,40,74,2]
            and [len(c) for c in x["currents"]]==[3]*16 and x["checks"]["row_rank"]==5
            and r["tensor"]["signs"]==x["checks"]["signs"]
            and [x["checks"]["signs"].count(z) for z in (1,-1)]==[33,15],
            "Original cube tensor and signs")
    require([r["solves"],r["tree_minors"]]==[6174,462] and len(x["integrals"])==len(r["integrals"])==7
            and [sum(a[j] for a in x["integrals"]) for j in ("scalar_terms","groups","plane_rows")]==
            [296266,257035,134628] and sum(len(a["simple_poles"]) for a in x["integrals"])==1090
            and all(a["slot"]==q["slot"] and a["plane_rows"]==q["rows"]
            and a["channels"]==q["real_euler"]["channels"] for a,q in zip(x["integrals"],r["integrals"])),
            "Seven independent Euler reconstructions on graph 288")
    require([t["symmetric"],t["antisymmetric"]["rank"],t["mixed"]["rank"]]==[3,4,5]
            and all(t[j]["gcd"]=="1" for j in ("antisymmetric","mixed","joined_antisymmetric"))
            and t["joined_antisymmetric"]["rank"]==t["joined_symmetric"]==t["antisymmetric_plane"]==5
            and Fraction(s["both_cubes_symmetric"])!=0,"All rational directions on the two cubes")
    return [a/(n+e) for a,n,ext in ((b,"current_288",(".md",".py",".json")),
            (b,"sharp_288",(".py",".json")),(REV,"2026-12-13-current288",(".md",".py",".json"))) for e in ext]


def verify_minimal_words():
    from math import factorial
    b=ROOT/"explore/circuit-general/source-support"
    x,y=read(b/"minimal.json"),read(REV/"2026-12-13-minimal-words.json")
    a,d=read(b/"subsets.json"),read(REV/"2026-12-13-subsets.json")
    v={(z["n"],z["h"]):z["direct"] for z in x["values"]}
    require(len(v)==33 and v[2,2]=="-1/45" and v[3,4]=="17/5953500"
            and len(y["results"])==12 and all(v[z["n"],z["H"]]==z["direct"] and
            z["rank"]==factorial(z["order"]) and z["order"]==z["n"] and z["det"] for z in y["results"])
            and len(x["charts"])==15 and all(not z["zero"] for z in x["charts"])
            and [r["rank"] for r in x["tensors"]]==[2,6,24],"Sharp first-word length and directional ranks")
    require(a["controls"]["rows"]==270 and a["historical"]["positive"]==600 and
            len(a["historical"]["obstructions"])==25 and
            [d["support"][k] for k in ("tests","strict","sharp")]==[882,236,153]
            and d["transfer"]["charts"]==96 and d["transfer"]["minors"]==11424,
            "Separated-source orders, charge-specific degrees and path transfer")
    return [a/(n+e) for a,n in ((b,"minimal"),(b,"subsets"),
            (REV,"2026-12-13-minimal-words"),(REV,"2026-12-13-subsets")) for e in (".md",".py",".json")]


def verify_cartan_ten():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    f,t,p=[read(b/(n+".json")) for n in ("nine5","tenth","parallel")]
    require([z["interior_marks"]+sum(z["exterior_marks"].values()) for z in
            (f["cores"]["0"],f["cores"]["3"])]==[29,58] and
            sum(z["checks"] for z in f["cores"].values())==128 and
            f["control"]["nine"]=="-sqrt(2)*pi*(-12*pi - 2 + 27*sqrt(2)*atan(sqrt(2)))/7290",
            "Nine integrations on the two marked triangular cores")
    require(sorted(map(int,t["charts"]))==[56,59,61,62,64] and t["transport"]==2 and
            all(Fraction(v["derivative"]) and min(map(Fraction,v["positive"]))>0
                for v in t["charts"].values()) and p["network"]["orders"]==6 and
            p["network"]["response"]==["19190/5469","21200/5469","39464/5469"] and
            p["control"]=="-8*atan(sqrt(13)/13)/3 + 2*pi/3","Split and parallel response integrals")
    x=read(b/"block49.json")
    require(x["chart"]["cotrees"]==1728 and x["chart"]["checks"]==40 and x["monomials"]==896
            and x["control"]["scale"]=="1/2310","Ten integrated lengths on the three-edge cut")
    return [b/(n+e) for n in ("nine5","tenth","parallel","block49") for e in (".md",".py",".json")]


def verify_ghost_period():
    b=ROOT/"explore/twisted-holography-N4/annular-handle/perpendicular"
    g,m=read(b/"ghost_period.json"),read(b/"mass_period.json")
    v=read(REV/"2026-12-13-ghost-period.json")
    require(g["fan"]==[-8,0,0,0,-8,0,0,0,-8] and
            [z["N"] for z in g["exterior"]]==list(range(1,8)) and
            [sum(z[k] for z in v["Wick"]) for k in ("words","symmetrizations","top_tests")]==[10762,380,40],
            "First-jet contractions and sharp forest degree")
    require([z["inhomogeneous"] for z in g["dimensions"]]==v["full"]["counts"][:7]
            and [z["homogeneous"] for z in g["dimensions"]]==v["homogeneous"]["counts"][:7]
            and [z["matrix_cubic"] for z in g["integrated"][:2]]==[-432,-1080]
            and [z["scalar_cubic"] for z in g["integrated"][:2]]==[0,13824],
            "Integrated source thresholds")
    require(len(m)==4 and all([z["N"] for z in row["checks"]]==[1,2,3,4,5] for row in m)
            and sum(z["pairs_of_determinants"] for row in m for z in row["checks"])==78252,
            "Full determinant tests for scalar quadratics and two-by-two affine tags")
    return [p/(name+e) for p,name in ((b,"ghost_period"),(b,"mass_period"),
            (REV,"2026-12-13-ghost-period")) for e in (".md",".py",".json")]


def verify_one_ratio():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    m,t,x=[read(b/(n+".json")) for n in ("ten5","three_stars","adjacent8")]
    g=m["graph"]
    require(len(g["automorphisms"])==4 and [g["cotrees"],g["inner_nodes"]]==[336,192] and
            [sum(n for n,r,j in g["marks"].values() if r in target)
             for target in ({2},{4,11},{5,9})]==[4,41,13] and
            m["control"]["eleven"]==["7*pi**2/3456","7*pi**4/24576"],
            "One ratio for the 58 marked terms and two integrable controls")
    require(t["network"]["cycle"]==6126 and t["conic"]["derivatives"]==6 and t["motion"]==3
            and x["extra"]==2 and sorted(x["controls"])==["52","54"]
            and all(Fraction(a["slope"]) for a in x["controls"].values()),
            "Three star splits on 51 and the adjacent reductions for 52 through 54")
    return [b/(n+e) for n in ("ten5","three_stars","adjacent8") for e in (".md",".py",".json")]


def verify_prism75():
    b=ROOT/"explore/circuit-general/source-support"
    a,o=read(b/"prism.json"),read(b/"orders.json")
    p,q=read(REV/"2026-12-13-prism.json"),read(REV/"2026-12-13-orders.json")
    require(len(o)==len(q)==7 and
            all(x["case"]==y["case"] and x["weight"]==y["weight"]
                and all(sum(s[j] for s in x["steps"])==y[j] for j in ("divisors","compatible"))
                for x,y in zip(o,q)),"Independent packed checks of seven planar orders")
    old,s=p["placements"]["old"],p["placements"]["square"]
    require(len(a["placements"])==120 and sum(bool(Fraction(x["density"])) for x in a["placements"])==100
            and old["ranks"]=={"14":20,"18":100} and s["ranks"]=={"14":10,"18":35}
            and [x["minima"] for x in (old,s)]==[{"19":200},{"19":70}]
            and len(p["rim"])==5 and p["adjacent"]["weight"]==10
            and [sum(x[k] for x in p["adjacent"]["steps"]) for k in ("divisors","pairs")]==[108,349],
            "Prism face valuations and adjacent-square order")
    return [p/(n+e) for p,n in ((b,"prism"),(REV,"2026-12-13-prism"),(REV,"2026-12-13-orders"))
            for e in (".md",".py",".json")]


def verify_remaining_shapes():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,t,z=[read(b/(n+".json")) for n in ("conjugate","shared","paired8")]
    require(x["marks"]["outgoing"]==5 and x["marks"]["opposite"]==10 and
            len(x["residues"])==6 and len(x["classes"])==2 and
            x["tests"]["full"]==["8*pi**2/135","pi**4/120"],"Conjugate poles and two full test integrals")
    require(t["identities"]==6 and t["checks"]==27 and t["base"]["cycle"]==8976
            and t["base"]["pencil"][2:]==["109443/2992","573"] and Fraction(t["base"]["derivative"]),
            "Last triangular core and moving terminal length")
    require(set(z["graphs"])=={"57","65"} and z["shapes"]["rank"]==6 and
            Fraction(z["shapes"]["minor"]) and z["pole_tests"]==7 and Fraction(z["jacobian"]),
            "Two coupled trees and the six fixed shapes")
    return [b/(n+e) for n in ("conjugate","shared","paired8") for e in (".md",".py",".json")]


def verify_distinct_paths():
    x,y=[read(REV/("2026-12-13-"+n+".json")) for n in ("distinct","distinct-bound")]
    require([r["n"] for r in x]==list(range(2,21)) and all(sum(j for _,j in r["shifts"])==r["tested_integer_points"] for r in x) and
            [sum(r[k] for r in x) for k in ("checked_determinants","partitions","coefficients",
                "tested_integer_points")]==[12,2712,245511,3218],"Permutation determinants on distinct paths")
    require(len(y["large"])==2 and [r["n"] for r in y["small"]]==list(range(2,40))
            and all(r["min"]>0 for r in y["small"]),"Square-root amplification bound")
    return [REV/("2026-12-13-"+n+e) for n in ("distinct","distinct-bound") for e in (".md",".py",".json")]


def verify_unit_tags():
    b=ROOT/"explore/twisted-holography-N4/annular-handle/perpendicular"
    x,y=[read(b/(n+".json")) for n in ("secant_period","unit_period")]
    require(len(x["pairs"])==6 and x["pairs"][1]=={"degree":3,"size":2,"rho":"-1/3"}
            and len(x["shears"])==16 and sum(t["samples"] for t in x["shears"])==6884
            and all(t["orders"]==list(range(t["orders"][-1]+1)) for t in x["shears"]),
            "Secant and shear determinants")
    require(y["counts"]==3240 and [q["N"] for q in y["checks"]]==[1,2,3,4]
            and all([p["k"] for p in q["checks"]]==[3,4] for q in y["checks"]),
            "Determinant-one tags at larger auxiliary sizes")
    return [b/(n+e) for n in ("unit_period","secant_period") for e in (".md",".py",".json")]+[
            REV/"2026-12-13-mass-period.md"]


def verify_twelve_direct():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,t,y=[read(b/(n+".json")) for n in ("direct","doubled","elliptic0")]
    require([x["cores"][i]["trees"][0] for i in ("50","56","59")]==[1599,1463,1488]
            and all(z["checks"]==576 for z in x["cores"].values()) and x["moments"]==1211
            and x["controls"]["core"][-1]=="-1/60 + sqrt(3)/40","Direct edge at terminals")
    require(t["chart"]["identities"]==7 and t["graph"]["checks"]==27 and
            t["graph"]["base"]["cycle"]==28681 and Fraction(t["graph"]["base"]["derivative"]),
            "Second triangle on core 62")
    require(y["graph"]["cotrees"]==363 and y["graph"]["automorphisms"]==12 and
            sum(j[0] for j in y["graph"]["exterior_marks"].values())==14 and
            y["positive"]["eleven"]=="7*pi**4/288","Complete elliptic control on core zero")
    return [b/(n+e) for n in ("direct","doubled","elliptic0") for e in (".md",".py",".json")]


def verify_twistor_first():
    b=ROOT/"explore/circuit-general/twistor-completion/first"
    x,t,u=read(b/"first.json"),read(b/"readers.json"),read(REV/"2026-12-13-twistor-readers.json")
    w=[json.loads(v) for v in (REV/"2026-12-13-twistor-first.jsonl").read_text().splitlines()]
    # Retain the old pilot against the exact prefix of the complete lists.
    x,t=x[:6],t[:6]
    require(all([z["index"] for z in rows]==[56,58,60,61,62,63] for rows in [x,t,u,w]) and
            sum(z["terms"] for z in x)==78458 and sum(j["nodes"] for z in w for j in z["geometry"])==16200,
            "Twistor prefix numerators")
    from hashlib import sha256
    for a,c,p,h in zip(x,t,u,w):
        require(a["cotrees"]==h["cotrees"]==99 and a["bare"]==h["bare"] and
                len(a["all_currents"])==16 and all(len(j)==3 for j in a["all_currents"]) and
                sha256(json.dumps(a["all_currents"]).encode()).hexdigest()==h["current_sha256"]
                and int(c["det"]) and len(set(c["six"]))==6 and p["resultant_bits"]>0,
                "First currents, two cuts and six original edges")
    require([p["cut_determinant"] for p in u]==[5,-9,-5,24,-10,-36],"Independent constant directions")
    return ([b/n for n in ("README.md","first.json","readers.json","readers.py","census.py","channels.py","moments.py")]
            + [REV/(n+e) for n in ("2026-12-13-twistor-first","2026-12-13-twistor-readers") for e in (".md",".py",".json"+("l" if n.endswith("first") else ""))])


def verify_product_threshold():
    b=ROOT/"explore/circuit-general/source-support"
    x,t,u=read(b/"diamonds.json"),read(b/"glue.json"),read(REV/"2026-12-13-glue.json")
    require([v["total"] for v in x["words"]]==[5,81,2197,83521] and
            all(v["total"]==v["nonzero"] for v in x["words"]) and len(x["charts"])==12,
            "Minimal plane words and signed densities")
    require(t["charts"]==63 and len(t["examples"])==12 and
            all(row["diamond"]==example["first"] for row,example in zip(t["examples"],x["charts"])),
            "Signed product and direct diamond moments")
    require(len(u["orientation"])==12 and len(u["first"])==7 and u["bare"]==["0","0"] and
            len(u["threshold"])==90 and all(d==max(s,(m+1)//2) and k==m-d and Fraction(f)
              for m,s,d,k,f in u["threshold"]) and
            list(map(Fraction,u["rank"]["determinants"]))==[Fraction(i,756000) for i in (-1,2,-1)],
            "First nonzero words for every mixture")
    z=read(REV/"2026-12-13-diamond-pairs.json")
    require(sum(v["single_cases"] for v in z)==990 and sum(len(v["failures"]) for v in z)==60 and
            len([f for v in z for k,f in v["mixed"] if Fraction(f)])==48,
            "Sharp two-edge witnesses and higher single-edge moments")
    return [p/(n+e) for p,n in ((REV,"2026-12-13-diamond-pairs"),(b,"glue"),(b,"diamonds"),(REV,"2026-12-13-glue"))
            for e in (".md",".py",".json")]


def verify_reflected_stars():
    b=ROOT/"explore/circuit-general/bulk3-angular/wagner"
    x,u=read(b/"obstruction.json"),read(REV/"2026-12-13-obstruction.json")
    require(len(x["cases"])==63 and x["prime"]==u["prime"]==1000000009 and
            [x["poles"],x["exterior"]]==u["profiles"] and u["settings"]==1620000 and
            all(sum(h.values())==400 for h in u["profiles"]) and x["poles"]["7"]==2
            and x["exterior"]["6"]==70,"Reflected star poles in the two representations")
    return [d/(n+e) for d,n in ((b,"obstruction"),(REV,"2026-12-13-obstruction"))
            for e in (".md",".py",".json")]+[REV/"2026-12-13-obstruction.cpp"]


def verify_auxiliary_frame():
    b=ROOT/"explore/twisted-holography-N4/annular-handle/unmarked"
    x,u=read(b/"auxiliary-frame.json"),read(REV/"2026-12-13-auxiliary-frame-check.json")
    require(sum(row["determinants"] for row in x["ordered"])==3560 and
            {(v["N"],v["d"]) for v in x["ordered"]}=={(i,j) for i in range(2,7) for j in range(1,9)}
            and x["ordered"][0]["pairs"]==[2],"Original ordered frame changes")
    require([v["ranks"] for v in x["stabilizer"]]==[[k*k-1,2*k*k-k-1,2*k*k-2] for k in range(2,9)]
            and [(v["n"],v["ranks"]) for v in u]==[(n,[2,3,3,3]) for n in range(2,8)],
            "Auxiliary frame stabilizer and independent primitive obstruction")
    return [d/(n+e) for d,n in ((b,"auxiliary-frame"),(REV,"2026-12-13-auxiliary-frame-check"))
            for e in (".md",".py",".json")]


def verify_paired_triangles():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,u=[read(b/(n+".json")) for n in ("bridge61","paired_triangles")]
    require(x["graph"]["checks"]==27 and x["graph"]["base"]["det"]==19854 and
            Fraction(x["graph"]["base"]["jacobian"]) and x["classes"]["conics"]==13 and x["transport"]==3,
            "Two fixed cubics on 61")
    require(u["graph"]["settings"]==27 and u["face"]==5 and u["graph"]["base"]["cycle"]==26539
            and u["control"]=="3*pi/4000","Two star exchanges on 64")
    return [b/(n+e) for n in ("bridge61","paired_triangles") for e in (".md",".py",".json")]


def verify_mixed_entries():
    b=ROOT/"explore/circuit-general/source-support"
    x,u=read(b/"mixed.json"),read(REV/"2026-12-13-mixed-diamonds.json")
    require(x["comparisons"]==5350 and u["reduced"]["scaled_tests"]==9100 and
            len(x["census"])==len(u["statistics"])==16 and
            all(z["m"]==m and z["all_words"]==w["all_words"]==(4*m+1)**m and
                z["zero"]==w["zero"]=={13:17982537693120,16:508540032000}.get(m,0)
                for m,(z,w) in enumerate(zip(x["census"],u["statistics"]),1)),
            "Every shortest word through 32 loops by two different counts")
    y,t=read(b/"fixed.json"),read(REV/"2026-12-13-fixed-branch.json")
    require(y["binomial"]["fallback"]==[[2,1]] and y["binomial"]["small"]==[4,92,144]
            and t["diagonals"]["small_squares"]==[9] and t["forms"]["grid_determinant"]=="47775744",
            "Fixed rational source and all powers at the first length")
    return [p/(n+e) for p,n in ((b,"mixed"),(b,"fixed"),(REV,"2026-12-13-mixed-diamonds"),(REV,"2026-12-13-fixed-branch"))
            for e in (".md",".py",".json")]


def verify_affine_image():
    b=ROOT/"explore/twisted-holography-N4/annular-handle/perpendicular"
    c=ROOT/"explore/twisted-holography-N4/annular-handle/unmarked"
    x,u=read(b/"unit_log.json"),read(REV/"2026-12-13-unit-log.json")
    require(sum(v["trees"] for v in x["raw"])==145 and
            sum(v["interpolated_samples"] for v in x["raw"])==96390 and
            [v["rank"] for v in u["ranks"]]==[(i+1)*(i+3) for i in range(2,11)]
            and sum(u["full_jet"]["counts"])==104,"All finite orders for determinant-one affine tags")
    y,t=read(c/"frame-descent.json"),read(REV/"2026-12-13-frame-descent.json")
    require(y["root_tests"]==16 and len(y["scalar_checks"])==12 and
            len(y["truncated"])==4 and y["truncated"][-1]["ramification"]==840 and
            len(t["maximum_path"])==19 and len(t["tests"])==3 and
            all(v["directions"]*v["n"]*v["D"]==v["slots"] for v in t["tests"]),
            "Stable descent and elementary frame tests")
    return [p/(n+e) for p,n in ((b,"unit_log"),(c,"frame-descent"),(REV,"2026-12-13-unit-log"),(REV,"2026-12-13-frame-descent"))
            for e in (".md",".py",".json")]


def verify_elliptic_coverage():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,u=read(b/"last3.json"),read(REV/"2026-12-13-last3.json")
    require(x["poles"]["factors"]==u["poles"] and x["poles"]["incident"]==259
            and len(x["charts"])==5 and sum(v["terms"] for v in x["charts"])==58,"Tripod separations")
    for v in x["charts"]:
        j=u["rows"][str(v["root"])]
        require(j["degree_counts"]==v["degrees"] and sum(v["degrees"])==len(v["combined"])
                and j["marks"]==v["terms"] and len(v["degrees"])==5,"Individual classes and marks")
    y,t=read(b/"diagonal5.json"),read(b/"paired_twelve.json")
    require(y["positive"]=="64*pi/315" and y["identities"]["period"]==83 and
            y["cores"]["1"]["cotrees"]==384 and t["roots"]["derivatives"]==18 and
            t["check"]["unit"]=="sqrt(2)*pi^3*(5-9*log(3)/2)/134400","Inverse metric and paired triangles")
    return [p/(n+e) for p,n in ((b,"diagonal5"),(b,"last3"),(b,"paired_twelve"),(REV,"2026-12-13-last3"))
            for e in (".md",".py",".json")]


def verify_dual_stars():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    x,u=read(b/"cube_lift.json"),read(REV/"2026-12-13-cube-lift.json")
    require(x["index"]==298 and x["trees"]==384 and x["scalar_margin"]==1 and
            x["chains"]==u["chains"]==53134 and x["minimum"]==u["minimum"]==2 and
            x["paths"]==u["paths"] and x["products"]==u["products"] and
            x["paths"]["rows"]==278493 and x["products"]["rows"]==1597,
            "Reflected powers on the dual octahedron")
    return [d/(n+e) for d,n in ((b,"cube_lift"),(REV,"2026-12-13-cube-lift")) for e in (".md",".py",".json")]


def verify_signed_inner():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,u=read(b/"signed5.json"),read(REV/"2026-12-13-signed5.json")
    require(x["with_pi"]==u["marked"]==[-1160041928253770665645437,-1160041928253770665645436]
            and int(x["denominator"])==int(u["denominator"])==10**40 and
            x["without_pi"]==u["bare"] and u["settings"]==2032128 and u["bits"]==384
            and all(z[-1]<0 for z in x["sectors"]),"Strict sign at the complete five-length control")
    y,t=read(b/"last0.json"),read(b/"paired_thirteen.json")
    require([v["degrees"] for v in y["table"]["summary"].values()]==[[1,12,30,28,9],[1,13,12,38,0]]
            and y["positive"]=={"quartic":4,"cubic":"8*Catalan"},"Both inner sets on core zero")
    require(sum(t["catalogue"]["tests"].values())==1675 and sum(t["catalogue"]["degree"].values())==425
            and t["control"]["full"]=="pi^3*(3-4*log(2))/67200","Thirteen integrations on 64")
    return [p/(n+e) for p,n in ((b,"signed5"),(b,"last0"),(b,"paired_thirteen"),(REV,"2026-12-13-signed5"))
            for e in (".md",".py",".json")]


def verify_current_descent():
    b=ROOT/"explore/twisted-holography-N4/annular-handle/unmarked"
    x,y=read(b/"current-descent.json"),read(b/"geometric-shear.json")
    u,v=read(REV/"2026-12-13-shear-current.json"),read(REV/"2026-12-13-geometric-shear.json")
    require(sum(t["determinants"] for t in x["full"])==160770 and
            [t["x1y1x2y2"] for t in x["full"]]==["0","0","16/3","538","79162"] and
            sum(t["samples"] for t in u)==59042, "Scalar shear from three colours")
    require(sum(t["entries"] for t in y["moments"])==4836 and
            len(y["koszul"])==len(v["nonzero_words"])==6 and
            len(v["ranks_mod_65537"])==20,"Normal shear rigidity and graded signs")
    return [p/(n+e) for p,n in ((b,"current-descent"),(b,"geometric-shear"),
            (REV,"2026-12-13-shear-current"),(REV,"2026-12-13-geometric-shear"))
            for e in (".md",".py",".json")]


def verify_twistor_wheels():
    from hashlib import sha256
    b=ROOT/"explore/circuit-general/twistor-completion/first"
    x,y=read(b/"split_rule.json"),read(REV/"2026-12-13-split-rule.json")
    require([(u["old"],u["new"]) for u in x]==[(489,489),(714,471),(756,441),(784,343)]
            and sum(u["entries"] for u in x)==1904 and y["graphs"]==303
            and y["original_determinants"]==140271 and len(y["primes"])*sum(y["moments_by_triangles"].values())==94864,
            "Split quadrature and exact moment support on the grids")
    rows=read(b/"wheels.json")
    independent=REV/"2026-12-13-twistor-wheels.jsonl"
    review=[json.loads(v) for v in independent.read_text().splitlines()]
    require([r["index"] for r in rows]==[244,250,259,263,435,536,547,551]
            and sum(u["terms"]*u["cotrees"] for u in rows)==31779284
            and sum(c["nodes"] for v in review for c in v["geometry"])==22260, "Four and five spokes")
    for a,r in zip(rows,review,strict=True):
        Y=a["all_currents"]
        require(len(Y)==16 and all(len(w)==3 for w in Y)
                and all(a[t]==r[t] for t in ("index","cotrees","bare"))
                and a["report"]["histograms"]==r["histograms"]
                and sha256(json.dumps(Y).encode()).hexdigest()==r["current_sha256"],
                "Dual angular check of all current channels")
    return [b/f for f in ("wheel_run.py","wheels.py","histogram.cpp","wheels.json","wheels.md",
            "split_rule.py","split_rule.json")]+[independent]+[REV/("2026-12-13-"+n+e)
            for n in ("split-rule","twistor-wheels") for e in (".py",".md",".json") if e!=".json" or n=="split-rule"]


def verify_two_bridges():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    r,s=read(b/"bridge_twelve.json"),read(b/"doubled_twelve.json")
    require(r["classes"]==30 and r["sites"]==[17,5] and max(r["test"]["upper"])==22
            and r["control"]["full"]=="pi**3/537600","Moving pole on core 61")
    require([len(s["geometry"][n]) for n in ("first","box","split")]==[8,6,3]
            and sum(s["geometry"]["degree"].values())==120 and
            s["control"]["value"]=="4*pi**3/5625","Fixed cubic on core 62")
    return [b/(n+e) for n in ("bridge_twelve","doubled_twelve") for e in (".md",".py",".json")]


def verify_cubebranches():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,y,z=(read(b/(k+".json")) for k in ("full5","branch5","move0"))
    require(len(x["weights"])==17 and int(x["scale"])==10**40 and
            [a for a,c in x["with_pi"]]==[-153789632472657762813517801,-10251118642310449960570129,-1160041928253770665645437]
            and all(c==a+1<0 for a,c in x["with_pi"]) and x["cross"]==[268143485777292907423110,268143485777292907423111],
            "Cube branch rank and negative values in three powers at fixed exterior lengths")
    require([y[g]["determinant_sign"] for g in ("0","2")]==[1,-1] and
            sum(len(v["weights"]) for v in y.values())==7, "Exterior branches 0 and 2")
    require(z["systems"]["rank_bounds"]==[17,34,33] and sum(z["marks"].values())==14
            and z["positive"]["full"]=="4*pi**3/45","Exterior poles of core zero")
    return [b/(k+e) for k in ("full5","move0","branch5") for e in (".md",".py",".json")]


def verify_cayley():
    b=ROOT/"explore/circuit-general/tetrahedral-residue"
    a=read(b/"tetrahedron.json")
    counts=a["orbits"]
    x=read(REV/"2026-12-13-tetrahedral-residue.json")
    require(len(counts)==39 and sum(z["admissible"] for z in counts)==1360374
            and sum(z["labelled"] for z in counts)==158387060
            and [(z["q"],len(z["zeros"])) for z in counts if z["zeros"]]==
                [(19,6),(21,12),(26,4),(34,12),(36,12),(40,12)]
            and all(Fraction(v)>0 for z in counts for m in z["zeros"] for v in m["finite"]),
            "Five-point determinant powers and rational exceptions")
    require(len(x["survey"])==18 and len(x["zeros"])==6 and
            all((r["q"],r["orbits"],r["labelled"],r["squares"],r["zero_count"])==
                (z["q"],z["admissible"],z["labelled"],z["squares"],len(z["zeros"]))
                for r,z in zip(x["survey"],counts[:18],strict=True)) and
            {tuple(t["labels"]) for t in x["zeros"]}=={tuple(t["labels"]) for t in counts[17]["zeros"]}
            and sum(s["strict"] for s in a["scalars"])==22380 and
            a["scalars"][-1]["rational"]==3360,"Independent angular test through first cancellation")
    z=read(b/"complement.json")
    require([v["q"] for v in z]==[19,21,21,26,34,36,40] and
            len(set(v["normalized"] for v in z))==7 and sum(v["labelled"] for v in z)==6840,
            "Simultaneous complementation and seven values")
    return [b/n for n in ("complement.md","complement.py","complement.json","README.md","orbits.cpp","tetrahedron.py","tetrahedron.json")]+[
            REV/("2026-12-13-tetrahedral-residue"+e) for e in (".py",".md",".json")]


def verify_initial_pencils():
    b=ROOT/"explore/circuit-general/twistor-completion/first"
    p="2026-12-13-"
    t=read(REV/(p+"twistor-uniform.json"))
    v=read(REV/(p+"wheel-rank.json"))
    a=read(b/"wheel_rank.json")
    u=REV/(p+"uniform-pencils.jsonl")
    tests=[json.loads(z) for z in u.read_text().splitlines()]
    require([len(t[k]["survivors"]) for k in ("K4","other_eight","other_nine","all_nine","closed_nine")]==[3,0,115,27,2]
            and len(tests)==14 and all(len(w["tests"])==27 for w in tests)
            and [(z["index"],h) for z in tests for h in z["tests"] if h!=1]==[(435,j) for j in (41,41,41,17,41)],
            "Necessary simultaneous topology and initial fourteen pencils")
    require(len(a)==8 and [i["index"] for i in a]==[i["index"] for i in v]
            and [i["degree"] for i in v]==[6,3,3,3,10,3,3,3] and
            all(i["edge_ranks"]==16*[min(3,i["level"]+1)] and not i["deficient_pairs"] for i in a),
            "Every first edge, every pair and algebraic failure degrees")
    return [b/("wheel_rank"+e) for e in (".md",".py",".json")]+[u]+[
            REV/(p+n+e) for n in ("wheel-rank","twistor-uniform","uniform-pencils") for e in (".md",".py",".json")
            if e!=".json" or n!="uniform-pencils"]


def verify_nine_real():
    from hashlib import sha256
    b=ROOT/"explore/circuit-general/twistor-completion/first"
    p="2026-12-13-"
    rows=read(b/"prior.json")
    rx=REV/(p+"twistor-r35.jsonl")
    rev=[json.loads(v) for v in rx.read_text().splitlines()]
    require([r["index"] for r in rows]==[442,454,484] and
            sum(u["terms"] for u in rows)==124532 and
            sum(a["nodes"] for s in rev for a in s["geometry"])==9000,"Three additional full wheel tensors")
    for a,r in zip(rows,rev,strict=True):
        require(a["index"]==r["index"] and a["cotrees"]==r["cotrees"]==121
                and a["bare"]==r["bare"] and
                sha256(json.dumps(a["all_currents"]).encode()).hexdigest()==r["current_sha256"],
                "Three further dual contractions")
    z=read(REV/(p+"nine-fields.json"))
    require(z["checked"]==4 and z["independent"]["rank"]==8
            and sum(y for x,y in z["counts"])==34 and
            set(range(1,28))-set(z["real_failures"])=={24,26}
            and [v["real"] for v in z["fields"]]==[6,4,4,4,6,4,2,4],
            "Real failures of 25 nine-edge sets")
    return [b/"prior.json",rx,REV/(p+"twistor-r35.md"),REV/(p+"nine-fields.json")]+[
        REV/(p+n+e) for n in ("cubic-fields","nine-fields") for e in (".py",".md")]


def verify_initial_and_real():
    return verify_initial_pencils()+verify_nine_real()


def verify_local_descent():
    b=ROOT/"explore/twisted-holography-N4/annular-handle/unmarked"
    a=read(b/"local-descent.json")
    r=read(REV/"2026-12-13-local-descent.json")
    require(sum(x["connected"] for x in a["multigraphs"])==148292 and
            all(x["coincident_response"]==4*(-1)**x["k"] for x in a["finite"]) and
            a["interpolation_N"]==list(range(2,10)) and
            r["nonzero"]==[594,586,500] and {v[-1] for v in r["ranks"]}=={0,9,10},
            "Local character tests, mixed end points and plane response")
    u=read(b/"mixed-cycle.json")
    t=read(REV/"2026-12-13-mixed-cycle.json")
    require(sum(v["entries"] for v in u["Taylor"])==26292 and
            u["contraction"]["adjoint_tests"]==24 and all(v["hard"]==1 for v in u["cutoffs"]) and
            len(t["cubic"])==10 and t["quartic_pairs"]==336 and t["quartic_min"]=="16/9",
            "Mixed-cycle Taylor traces, regulator test and independent rate comparison")
    return [p/(n+e) for p,n in ((b,"local-descent"),(REV,"2026-12-13-local-descent"),
            (b,"mixed-cycle"),(REV,"2026-12-13-mixed-cycle"))
            for e in (".py",".md",".json")]


def verify_three_star():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    names=("triangle_rank","chains5","voltage5","recurrence","star_response")
    x,y,z,u,v=(read(b/(n+".json")) for n in names)
    require(len(x["weights"])==22 and x["determinant_sign"]==1 and len(x["values"])==9
            and v["terms"]==462 and v["first_unchecked"]==[[5,4,5]]*3, "Core three and four-terminal star")
    require(sum(sum(r["marks"].values()) for r in y["exterior"].values())==62
            and max(k["max"] for k in y["degrees"].values())==128 and y["control"]["value"]=="8*pi/9"
            and [len(r["orders"]) for r in z["cores"].values()]==[4,4] and
            z["control"]["integral"]=="2*zeta(3)" and len(z["control"]["series"])==20,
            "Terminal transfer and voltage slices of all adjacent marks")
    require(u["one"]["checked_terms"]==65 and u["five"]["powers"]==[2616,6968,15353,29949,53577,89783,142919]
            and len(u["five"]["series"])==7 and all(Fraction(t)<0 for t in u["five"]["series"]),
            "Sector moment recursion and physical slice")
    return [b/(k+e) for k in names for e in (".md",".py",".json")]


def verify_odd_tetra():
    b=ROOT/"explore/circuit-general/tetrahedral-residue"
    x=read(b/"odd.json")
    y=read(REV/"2026-12-13-odd-tetrahedron.json")
    require(len(x)==11 and len(y)==17 and all(
        a[k]==c[k] for a,c in zip(x,y) for k in ("q","orbits","signs","forced","sha256"))
        and all(a["exceptional"]==[z["powers"] for z in c["exceptional"]] or
                sorted(a["exceptional"])==sorted(z["powers"] for z in c["exceptional"])
                for a,c in zip(x,y)), "Agreement between the square root and three angular residues")
    require(sum(a["orbits"] for a in x)==56189 and sum(a["orbits"] for a in y)==587352
            and sum(a["both_stars"] for a in y)==513228
            and [sum(a["signs"][j] for a in y) for j in range(3)]==[243495,92380,251477]
            and sum(a["forced"] for a in y)==92313
            and [(a["q"],len(a["exceptional"])) for a in y if a["exceptional"]]==
                [("17/2",18),("23/2",4),("29/2",18),("37/2",27)]
            and all(Fraction(z["pi"])>0 for a in y for z in a["exceptional"]),
            "Half-integral tetrahedron and exceptional squares")
    return [a/(n+e) for a,n in ((b,"odd"),(REV,"2026-12-13-odd-tetrahedron")) for e in (".md",".py",".json")]


def verify_cubeone():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,y=read(b/"cube_sign.json"),read(b/"cube_sector.json")
    s,t=x["placements"],y["placements"]
    require(len(s)==len(t)==2 and [(a["placement"],a["terms"],a["max_coefficient"]) for a in s]==
            [(97,1449903,-277200),(106,1500330,-160200)]
            and sum(a["magnitude_over_pi_floor30"] for a in s)==23847483600404069605669
            and y["histograms"]==798 and all(sum(z["section_counts"])==a["terms"]
            and 0<Fraction(z["lower"])<Fraction(z["upper"]) for a,z in zip(s,t))
            and Fraction(68654,10**12)<sum(Fraction(z["lower"]) for z in t)
            and sum(Fraction(z["upper"]) for z in t)<Fraction(241,40),
            "Strict integrated cube sector at sixth order")
    return [b/("cube_"+n+e) for n in ("sign","sector") for e in (".md",".py",".cpp",".json")]+[b/"cube_mean.cpp"]


def verify_cube_first():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    a=read(b/"cube_first.json")
    require((a["index"],a["bare"],a["compressed"],a["rank"],a["equations"])==(298,53134,53888,45,153)
            and (a["simple"],a["boundary"],a["critical"])==(44993,10530,8124)
            and len(a["tensor"])==16,"Three-current reduction and convergent shifts for all 48 slots")
    return [b/("cube_first"+e) for e in (".py",".md",".json")]


def verify_bulk_probe():
    b=ROOT/"explore/twisted-holography-N4/annular-handle/unmarked"
    m,s,g=[read(b/("bulk-"+k+".json")) for k in ("moments","support","gravitons")]
    a,t=[read(REV/("2026-12-13-"+k+".json")) for k in ("bulk-cycle","tilted-gravitons")]
    require(m["sphere_checks"]==969 and len(m["linking"])==5 and m["sextic"][
                "coefficient_t7_on_w2_plus_w1_squared"]=="-8/45927"
            and len(a["critical"])==3 and len(a["gaps"])==len(s["sharp"])==24
            and len(s["grids"])==10 and len(s["recovery"])==20,
            "Finite-rank scalar measurement and critical points of the cubic probe")
    require(g["exterior"]==32 and g["counts"]["three_slot_tests"]==400 and len(g["raw"])==4
            and (t["exterior_generators"],t["jet_momentum_degree"],t["tests"])==(7,3,3200),
            "Cyclic three-slot pairing and rooted bracket with tangent jets")
    return [b/"bulk-cycle.md"]+[b/("bulk-"+name+e)
        for name in ("moments","support","gravitons") for e in (".md",".py",".json")]+[
        REV/("2026-12-13-"+name+e) for name in ("bulk-cycle","tilted-gravitons") for e in (".md",".py",".json")]


def verify_triangle_three():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x=read(b/"triangle_sign.json")
    rows,p=x["placements"],x["signed_slice"]
    require([(r["placement"],r["terms"]) for r in rows]==
            [(204,1827036),(286,1819983),(292,1623013),(232,310968),(295,296094)]
            and all(r["max_coefficient"]<0 for r in rows[:3])
            and all(r["min_coefficient"]>0 for r in rows[3:])
            and len(p)==28 and sum(v*Fraction(96,173)**i for i,v in enumerate(p))>0
            and sum(v*Fraction(5,9)**i for i,v in enumerate(p))<0,
            "Sign change at sixth rank power on the symmetry-fixed slice of core three")
    return [b/("triangle_sign"+e) for e in (".md",".py",".json")]


def verify_primeproof():
    b=ROOT/"explore/circuit-general/tetrahedral-residue"
    x,y=read(b/"prime.json"),read(b/"incident.json")
    require(sum(w["tested"] for w in x["checks"])==238480
        and sum(w["negative_index"] for w in x["checks"])==55641
        and x["prime_admissible"]==66221095
        and [v["units"] for v in x["powers"][:3]]==[12,204,4068],
        "Gaussian specialization and prime power digits")
    t=y["table"]
    require(sum(y["direct"])==3247 and [r["d"] for r in t]==list(range(11))
        and [sum(z[k] for z in t) for k in ("polynomials","tests","cases")]==[666,329902,33]
        and sorted({(a["q"],tuple(a["labels"])) for z in t for a in z["classes"]})==[
        (19,(17,11,4,2,4,5,8,10,9,15)),(21,(19,10,7,2,5,4,10,12,11,15)),
        (21,(19,11,8,0,5,4,10,10,12,16)),(26,(24,16,4,4,4,11,9,13,15,20))],
        "All integer powers at incident pair sum at most ten")
    return [b/(k+e) for k in ("prime","incident") for e in (".md",".py",".json")]


def verify_complete_tetrahedral_first():
    from hashlib import sha256
    from math import prod
    b=ROOT/"explore/circuit-general/twistor-completion/first"
    x,t,q=read(b/"first.json"),read(b/"readers.json"),read(b/"uniform.json")
    k=read(b.parent/"kernels.json")
    keep=[z["index"] for z in k if z["core"]=="K4" and z["classification"]=="R1"
          and any(map(Fraction,z["channels"].values()))]
    w=[json.loads(line) for tag in ("","-115") for line in
       (REV/("2026-12-13-twistor-first"+tag+".jsonl")).read_text().splitlines()]
    u=read(REV/"2026-12-13-twistor-cuts-121.json")
    require(len(keep)==121 and all([z["index"] for z in batch]==keep for batch in (x,t,w,u))
        and sum(z["header"]["support"] for z in x)==9672095 and sum(z["terms"] for z in x)==2141015
        and sum(z["cotrees"]*z["terms"] for z in x)==221081600
        and sum(len(h["geometry"]) for h in w)==364
        and sum(j["nodes"] for h in w for j in h["geometry"])==298704,"All tetrahedral first tensors")
    for a,c,p,h in zip(x,t,u,w,strict=True):
        v=k[a["index"]]
        header=a["header"]
        M=a["all_currents"]
        require(a["bare"]==h["bare"]==[v["channels"][j] for j in ("0","3")]
            and h["cotrees"]==a["cotrees"] and [i["prime"] for i in h["geometry"]]==header["primes"]
            and prod(header["primes"])>2*int(header["bound"])
            and sha256(json.dumps(M).encode()).hexdigest()==h["current_sha256"]
            and len(M)==16 and all(len(row)==3 and all(len(z)==2 and all(map(Fraction,z))
                for z in row) for row in M) and len(set(c["six"]))==6 and int(c["det"])
            and p["cut_determinant"] and p["resultant_bits"]>=424,"Independent current and cut checks")
        for j in range(3):
            for r in range(2):
                flow=[Fraction(0) for _ in v["full_balanced_sources"]]
                for (start,end),row in zip(v["original_edges"],M,strict=True):
                    flow[start]+=Fraction(row[j][r])
                    flow[end]-=Fraction(row[j][r])
                require(flow==[s[j]*Fraction(a["bare"][r]) for s in v["full_balanced_sources"]],
                        "First current conservation in original orientation")
    z=read(REV/"2026-12-13-disjoint-121.json")
    require(q["topology"]==q["numerical"]==121 and
        [len(q[n]) for n in ("three","four","eight","nested")]==[39,633,3,10]
        and z["joint"]["rank"]==242 and z["fixed"]["indices"]==z["nested"]["indices"]==keep,
        "Common ternary pencils and constant padding")
    g=read(b/"recovery.json")
    l=read(REV/"2026-12-13-recovery-lattice.json")
    require(l["fixed_verified"] and l["independent_verified"] and
        [[s["groups"][-1]["count"] for s in g[n]] for n in ("fixed","independent")]==[[0,131],[0,21]],
        "Current reconstruction and lattice checks")
    return [b/(name+ext) for name in ("uniform","recovery") for ext in (".md",".py",".json")]+[
       b/"wheel_rank_prior.json",REV/"2026-12-13-twistor-first-115.jsonl",REV/"2026-12-13-twistor-cuts-121.json"]+[
       REV/("2026-12-13-"+n+ext) for n in ("disjoint-121","recovery-lattice") for ext in (".md",".py",".json")]


def verify_pathsplan():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x=read(b/"paths.json")
    require((x["orbits"],x["assignments"],x["gap"])==(55239,1095276,0)
        and Fraction(x["mean_square_sum"])==Fraction(4611121589,420000)
        and len(x["moment_ceilings_1e14"])==16 and x["series_ceiling_1e9"]==19001794
        and Fraction(x["signed_upper"])==Fraction(5,3)
        and Fraction(x["remaining_threshold"])==Fraction(3975127111691,9653364000000),
        "Signed upper bound over 180 path plus pair supports at all multiplicities")
    return [b/("paths"+e) for e in (".md",".py",".cpp",".txt",".json")]


def verify_markedbound():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    g=read(b/"gaussian.json")
    v,h=read(b/"holder.json"),read(b/"holder_sum.json")
    c=read(REV/"2026-12-13-cartan-interval.json")
    require([x["placements"] for x in h["cores"]]==[29,17,45,58] and
            [len(x["active"]) for x in h["cores"]]==[0,2,0,5] and
            sum(x["terms"] for x in v)==8827327 and c["physical"]["tests"]==52 and
            len(c["probes"])==7 and all(len(r["codes"])==3 for r in c["probes"]),
            "Exhaustive marked subtotal and independent controls")
    low=high=0
    for name in ("triangle","cube"):
        info=read(b/(name+"_sign.json"))["placements"]
        for r,p in zip(info,g[name],strict=True):
            a,=[x for x in v if x["placement"]==r["placement"]==p["j"]]
            l,m=p["lower35"],a["upper11"]*10**24
            require(0<l<m and a["terms"]==p["terms"]==r["terms"] and not p["omitted"],
                "Whole sector estimates on every supported term")
            if r["max_coefficient"]<0:
                low+=l
                high+=m
            else:
                require(r["min_coefficient"]>0,"Positive placements")
                low-=m
                high-=l
    require([low,high]==h["negative_over_pi35"]==
            [244940050512641742485146905928,1604448744018306629512076873819],
            "Joint signed bound over all 149 placements")
    return [b/(n+e) for n in ("gaussian","holder") for e in (".md",".py",".json",".cpp")]+[
        b/("holder_sum"+e) for e in (".py",".json")]+[
        REV/("2026-12-13-cartan-interval"+e) for e in (".md",".py",".json")]


def verify_planhulls():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x=read(b/"hulls.json")
    require(x["orbits"]==55239 and x["maxima"]==[1001,4667,24] and
            x["layouts"]==[9576,1905,36] and x["gap"]==0 and
            Fraction(x["weighted_mean_square_sum"])==Fraction(59247537323,2100000)
            and Fraction(x["joint_signed_upper"])==Fraction(34,25) and
            Fraction(x["remaining_threshold"])==Fraction(33756543083,15445382400)>Fraction(109,50),
            "Joint oriented packing at six labels")
    return [b/("hulls"+e) for e in (".md",".py",".txt",".json",".cpp")]


def verify_vel_edge():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,y=read(b/"velocity.json"),read(b/"edge_poles.json")
    r=x["check"]
    require(x["rows"]==1143 and x["supported"]=={"0":63,"1":46}
            and len(x["leading"])==31 and len(r["controls"])==14 and
            r["short"]==[27,21] and r["original"]==[123,190] and
            r["digest"]=="23164066e7c99d0ca0f08c028b0568dba91c808c1942a2f3e9da54f341afa449",
            "Position cubature with jump-free velocities")
    require(y["moment_denominators"]==[21600,151200] and
            y["velocity_counts"]==[[10163,1825,0],[10163,1822,0],[63,46,0]]
            and set(y["cores"])==set(r["controls"]) and y["checks"]==561773070
            and y["grid_bound"].bit_length()==y["grid_bits"]==179,
            "Separate constant insertion bounds")
    return [b/(n+e) for n in ("velocity","edge_poles") for e in (".md",".py",".json")]


def verify_contact_length():
    b=ROOT/"explore/twisted-holography-N4/annular-handle/unmarked"
    p="2026-12-13-"
    a,c,u=[read(b/(n+".json")) for n in ("handle-descent","character-contact","ordered-character")]
    j,r=[read(REV/(p+n+".json")) for n in ("handle-jets","contact-rank")]
    require(len(a["transfer_determinants"])==17 and a["SU2"]["repair_terms"]==588
            and a["SU2"]["saturated_two_loop_terms"]==63
            and a["SU2"]["two_loop_ig2_over_pi4"]==j["saturated_hessian"]=="1/32768"
            and j["exterior_identities"]==512 and len(j["two_axis"])==10,
            "Two-direction inversion and saturated repair")
    require(c["SU2"]["rank_before_after"]==[22,23] and c["SU2"]["image_rank"]==48
            and len(u)==12 and r["pauli_cases"]==90 and len(r["moving_loop"])==13
            and all((t["order"],t["rank"],t["compressed_rank"])==(n,2*n+6,n+3)
                    and len(set(t["oriented_color_integrals"]))==1 and
                    abs(Fraction(t["coefficient"]))==abs(Fraction(t["oriented_color_integrals"][0]))>0
                    for n,t in enumerate(u,1)), "Order of the trace data")
    return [d/(n+e) for d,names in ((b,("handle-descent","character-contact","ordered-character")),
            (REV,(p+"handle-jets",p+"contact-rank"))) for n in names for e in (".md",".py",".json")]


def verify_two_center_packing():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x=read(b/"two_centers.json")
    require(x["layouts"]==[9762,6327] and x["assignments"]==[384980,261390]
            and x["maxima"]==[20422,21950] and x["orbits"]==55239 and x["gap"]==0
            and Fraction(x["weighted_mean_square_sum"])==Fraction(4373880991,450000)
            and x["series_ceilings_1e9"]==[10185719,16405249]
            and Fraction(x["joint_signed_upper"])==Fraction(37,50) and
            Fraction(x["remaining_threshold"])==Fraction(22326960107,15445382400)>Fraction(36,25),
            "All 210 two-center trees")
    return [b/("two_centers"+e) for e in (".md",".py",".cpp",".json",".txt")]+[
        REV/"2026-12-13-two-centers.py"]


def verify_disk_edges():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,y=read(b/"disk_map.json"),read(b/"edge_rank.json")
    disks=[d for row in x["classes"].values() for d in row["disks"]]
    require(len(x["classes"])==39 and len(disks)==len(set(disks))==97
            and all(Fraction(r["radial"])*r["automorphisms"]==3 for r in x["classes"].values())
            and x["classes"]["1014"]["disks"]==[1385]==[x["known"]["disk"]]
            and x["known"]["floor16"]==-303044261
            and len(x["marked"])==12 and set(x["marked"])<set(disks)-{1385},
            "Signed disk correspondence")
    require(y["total_rank"]==20547 and
            sum(r["joint_rank"] for r in y["leading"].values())==527 and
            sum(r["placements"] for r in y["strata"].values())==1143 and
            y["physical"]["nonzero_edges"]=={"2":11918,"4":11902,"6":109} and
            y["physical"]["by_placement"]=={"1":80,"2":1033,"3":30},
            "Exact post-integration dimensions at fixed lengths")
    return [b/(n+e) for n in ("disk_map","edge_rank") for e in (".md",".py",".json")]+[
        b/"edge_poles_main.cpp"]


def verify_contact_weights():
    b=ROOT/"explore/twisted-holography-N4/annular-handle/unmarked"
    x,y=read(b/"jet-threshold.json"),read(b/"field-spin.json")
    z=read(REV/"2026-12-13-contact-local.json")
    require(x["n_max"]==x["D_max"]==24 and x["capacity_tests"]==458367 and
            x["paired_endpoint_moments"]==8100 and x["oriented_color_tests"]==648
            and z["loads"]==[7250058,67712] and z["moments"][1][2]=="21/20",
            "Local derivative thresholds")
    require(y["tensor_weights"]["all"]=={"-2":64,"-1":256,"0":384,"1":256,"2":64}
            and y["surviving_exterior_weights"]==90 and y["oriented_pauli_chains"]==460
            and y["positive_fan_moments"]==500, "Tangent weights and all positive orders")
    return [d/(n+e) for d,n in ((b,"field-spin"),(b,"jet-threshold"),
            (REV,"2026-12-13-contact-local")) for e in (".md",".py",".json")]


def verify_planar_variation():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x,y=read(b/"variation.json"),read(b/"holder_rows.json")
    require(x["polygons"]==6000 and Fraction(1999,1000)<Fraction(x["lower_on_thin_rectangle"])<2
            and (x["mixed"],x["strict"])==(3360,2016) and
            (y["checks"],y["strict"],y["equal"])==(1400,900,500)
            and Fraction(y["least_strict_ratio"])>1, "Planar variation and row integrals")
    return [b/"downset.md"]+[b/(n+e) for n in ("variation","holder_rows") for e in (".md",".py",".json")]


def verify_cube_298_integral():
    b=ROOT/"explore/circuit-general/bulk3-angular/cube"
    p="2026-12-13-cube298-euler"
    x,y,z=read(b/"result.json"),read(REV/(p+".json")),read(b/"diagonal.json")
    m,r=x["pivot"],y["crossed"]
    require(sum(m["initial"])==r["input"]==53134 and
            sum(t[-1] for t in m["pivots"])==r["pivots"]==26403 and
            m["rows"]==r["terminal"]==72652 and m["sha256"]==r["sha256"]
            and sum(t[-1] for t in x["bridges"])==909353 and
            z["columns"]==197 and z["rank"]==154,"Signed cube divergences")
    require(len(x["parts"])==len(y["parts"])==8 and
            sum(len(t["orders"]) for t in y["parts"])==53 and
            all(a[k]==d[k] for a,d in zip(x["parts"],y["parts"],strict=True)
                for k in ("name","rows","moment_basis","channels")),
            "Eight separate real Euler and word evaluations")
    t=x["total"]
    require(t["rows"]==55206 and t["polynomial_checks"]==27 and
            int(x["floor_at_10_28"])==-38896254174646374 and
            t["moment_basis"]==t["channels"]==y["total"]=={
                "1":"152431879628369/319987003392000","z3":"-33733056095591/8147817216000",
                "z3*z3":"106/49116375","z5":"-20721857/5598720","z7":"35365361/4276800"},
            "Cube weight seven signed answer")
    return [b/n for n in ("README.md","diagonal.md","diagonal.json","diagonal.py","pivot.py",
            "bridge.py","stars.py","evaluate.py","result.json")]+[REV/(p+e) for e in (".md",".py",".json")]


def verify_spectator_symbols():
    b=ROOT/"explore/twisted-holography-N4/annular-handle/unmarked"
    s=ROOT/"explore/twisted-holography-N4/local-scheme"
    a,r=read(b/"contact-symbols.json"),read(b/"ordered-rank.json")
    p="2026-12-13-fan-chambers"
    x=read(REV/(p+".json"))
    require(a["two_ghost_and_differentiated_scalar_terms"]==[[9,66],[15,66],[9,66]]
            and sum(a["allowed_slots"].values())==63 and a["allowed_slots"]["two_partners_order_1"]==9
            and a["one_and_two_output_tests"]==[6000,90048]
            and "charge-allowed components: 63" in (s/"selection_rule.log").read_text(),
            "All differentiated partner selections")
    require(r["minimum_n"]==2 and r["maximum_n"]==30 and r["mixed_trace_tests"]==5974
            and r["values"][0]["rank"]==3 and r["values"][0]["slots"]==5
            and x["annihilator_checks"]==3524, "Ordered color length and endpoint tests")
    return [s/n for n in ("REPORT.md","selection_rule.py","selection_rule.log")]+[
        d/(n+e) for d,n in ((b,"contact-symbols"),(b,"ordered-rank"),
            (REV,p)) for e in (".md",".py",".json")]


def verify_disk_signs():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,y=read(b/"disk_split.json"),read(b/"three_cut.json")
    c=x["classes"]
    require(sorted(c)==["204","286","292","295","97"] and
            [c[k]["terms"] for k in sorted(c)]==[1610091,1443470,1210597,291244,1379265] and
            all(row["max_ratio"]==("7/66" if k=="292" else "37/279") for k,row in c.items())
            and sorted(f[0] for r in c.values() for f in r["flags"])==
            [549,590,592,1000,1147,1384,1466,1468,1782,2002], "Individual signs on paired disks")
    t=y["polynomials"]
    require([(t[k]["terms"],t[k]["mass"]) for k in ("D","delta","H0","H1")]==
            [(331,600),(6,6),(10,10),(10,10)] and len(y["checks"])==3
            and y["checks"][0]["average"]=="-920160000"
            and all(int(a)<0 for row in y["checks"] for a in row["sides"]),
            "Both automorphisms of 1055")
    return [b/(n+e) for n in ("disk_split","three_cut") for e in (".md",".py",".json")]


def verify_six_forks():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x=read(b/"forks.json")
    require(x["orbits"]==55239 and x["gap"]==0 and x["layouts"]==[60540,91512]
            and x["assignments"]==[2385356,3564484] and x["maxima"]==[147559,115945]
            and Fraction(x["weighted_mean_square_sum"])==Fraction(40085331673,700000)
            and x["series_ceilings_1e10"]==[68161877,42768720] and x["upper_1e6"]==5633656,
            "All three-leaf trees at six interior points")
    return [b/("forks"+e) for e in (".md",".py",".cpp",".txt",".json")]


def verify_three_T():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,y=read(b/"three_lower.json"),read(b/"three_upper.json")
    z=read(REV/"2026-12-13-three-cut.json")
    require((x["pairs"],int(x["floor20"]),int(y["T1055_upper11"]))==(214488,116825872196,1657)
            and [int(t["values"][-1]) for t in z]==[-920160000,-1628240027855586944024461302144000,-2812489930053649449338112]
            and all(sum(map(int,t["values"][:2]))==2*int(t["values"][2]) for t in z),"Signed three-loop cut and two-sided bounds")
    return [a/(n+e) for a,n in ((b,"three_lower"),(b,"three_upper"),(REV,"2026-12-13-three-cut")) for e in (".md",".py",".json")]


def verify_classical_defect():
    b=ROOT/"explore/twisted-holography-N4/annular-handle/unmarked"
    x=read(b/"classical-defect.json")
    y=read(REV/"2026-12-13-contact-symbols.json")
    z=read(REV/"2026-12-13-fan-chambers.json")
    require((x["fan_orders"],x["Taylor_orders"],x["orientation_and_color_terms"],x["possible_weights_tested"])==([2,9],[0,8],9342,2160)
            and x["signed_response_in_units_of_g_cubed_tau_to_n_plus_one_over_32_pi_squared_to_n"][0][3]=="-21/50"
            and z["ordered_gap"]==132 and sum(t["entries"] for t in y)==164406
            and [t["symmetric_adjoint"] for t in y]==[0,8,15],"Classical variation and ordered chamber contacts")
    return [a/(n+e) for a,n in ((b,"classical-defect"),(REV,"2026-12-13-contact-symbols")) for e in (".md",".py",".json")]


def verify_laplace_tail():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x=read(b/"laplace_tail.json")
    require([r["interior"] for r in x]==[2,4,6] and [r["cutoff_for_1e6"] for r in x]==[10,20,29]
            and [r["subgraphs"] for r in x]==[1,63,23935]
            and x[-1]["constant"]=="646821722195250175526338516667/169869312000000"
            and all(9*32**(r["cutoff_for_1e6"]-1)<=(4*10**6*Fraction(r["constant"]))**2
                    <9*32**r["cutoff_for_1e6"] for r in x),"Integrated absolute Hermite tails")
    return [b/("laplace_tail"+ext) for ext in (".md",".py",".json")]+[REV/"2026-12-13-laplace-tail.py"]


def verify_zigzag_first():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    x=[read(b/f"current_{i}.json") for i in (129,150)]
    y=read(REV/"2026-12-13-z5-first.json")
    require(all(t["index"]==u["index"] and t["rank"]==40 and t["automorphisms"]==2
            and len(t["integrals"])==len(u["slots"])==7 and len(t["currents"])==16
            and all(len(row)==3 for row in t["currents"]) for t,u in zip(x,y["graphs"]))
            and [t["index"] for t in read(b/"z5_rank.json")]==[129,150]
            and sum(t["solves"] for t in y["graphs"])==3952 and len(y["quadratic_primes"])==17
            and (y["joint"]["triples"],y["joint"]["four"])==(2570,28992),"Two symmetric zigzag first tensors")
    return [b/("current_"+str(i)+".json") for i in (129,150)]+[b/("z5_"+n) for n in
            ("first.md","first.py","split.py","rank.py","rank.json")]+[REV/("2026-12-13-z5-first"+e) for e in (".md",".py",".json")]


def verify_leading():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x,y=read(b/"leading_tail.json"),read(b/"gamma_rows.json")
    require(x["pair_coefficient"]=="8/25" and len(x["nested"])==8
            and sum(t["systems"] for t in x["nested"])==144
            and all(Fraction(t["minimum"])>0 for t in x["nested"])
            and all(len(t["radii"])==3*t["interior"] and Fraction(t["volume"])==
                    5*3**9*2**(t["interior"]//2+1)*Fraction(t["lower"]) for t in x["boxes"])
            and x["boxes"][2]["interior"]==6 and Fraction(x["boxes"][2]["lower"])>Fraction(1,10**56)
            and [t["distinct_terms"] for t in y]==[1,81,157746]
            and y[-1]["upper_ceil_1e12"]==12376164672094051190,"Positive leading absolute tail and inverse determinant moments")
    return [b/(n+ext) for n in ("leading_tail","gamma_rows") for ext in (".md",".py",".json")]


def verify_q_classes():
    b=ROOT/"explore/twisted-holography-N4/annular-handle/unmarked"
    a,j=read(b/"quantum-class.json"),read(b/"quantum-conditions.json")
    r=read(REV/"2026-12-13-quantum-class.json")
    require((a["all_cubic_tests"],a["nonzero_marked_responses"],a["first_in_units_of_g_squared_over_32_pi_squared"])==(2385,960,"-1/12")
            and [Fraction(f) for f in a["triangle_over_g_squared_tau_squared_and_loop_scale"]]==[Fraction(-2,d+2) if d%2==0 else 0 for d in range(33)]
            and sum(t["endpoint_channels"] for t in r["ward"])==303118 and len(r["sectors"])==8
            and (j["signed_ward_comparisons"],j["nonzero_fans"],j["ordered_kernel_moments"])==(16531020,166980,1024),
            "Quantum boundaries and ordered segment kernel")
    return [a/(n+e) for a,n in ((b,"quantum-class"),(b,"quantum-conditions"),(REV,"2026-12-13-quantum-class")) for e in (".md",".py",".json")]


def verify_cut_height():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,y,z=read(b/"height.json"),read(b/"height_upper.json"),read(REV/"2026-12-13-height.json")
    require((len(x["negative"]),len(x["positive"]))==(23,8) and len(set(x["positive"]+x["negative"]))==31
            and len(z["raw"])==97 and sum(t["terms"] for t in y["classes"])==1671732
            and y["joint_upper11"]==25318 and y["all_one_plus_five_negative_floor35"]==219622050512641742485146905928
            and all(all((Fraction(y)<0)==(i in x["negative"]) and Fraction(y)!=0 for m,y in z["raw"][str(i)]["controls"])
                    for i in x["negative"]+x["positive"]),"Height polynomials and original six-loop signs")
    a=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    u,r=read(a/"moving_hermite.json"),read(a/"split_tail.json")
    require((u["disks"],u["matchings"],u["determinant_checks"],u["states"],u["orbits"],u["upper_1e6"])==(52,200,200,330948,55239,2580553)
            and sum(r["splits"])==9364 and len(r["coefficients"])==7,
            "Moving fibre matching bound and contracted signed tail")
    return [d/(n+e) for d,n in ((b,"height"),(b,"height_upper"),(REV,"2026-12-13-height"),(a,"split_tail"),(a,"moving_hermite"))
            for e in (".md",".py",".json")]+[b/"height.cpp",b/"height_upper.cpp",a/"moving_hermite.cpp"]


def verify_all_twistor_r1():
    from hashlib import sha256
    def digest(v):
        return sha256(json.dumps(v).encode()).hexdigest()
    b=ROOT/"explore/circuit-general/twistor-completion/first"
    x=read(b/"wheel_r14.json")
    l=read(b/"level_one.json")
    p="2026-12-13-"
    r=read(REV/(p+"level-one.json"))
    s=read(REV/(p+"level-cuts.json"))
    rx=REV/(p+"twistor-r14.jsonl")
    z=[json.loads(t) for t in rx.read_text().splitlines()]
    old=read(b/"wheels.json")
    table=read(b.parent/"kernels.json")
    target=[a["index"] for a in table if a["core"]=="W4" and a["classification"]=="R1"
            and any(map(Fraction,a["channels"].values()))]
    require(len(target)==72 and sorted([a["index"] for a in x]+[250,259,263])==target and
            all(i in [t["index"] for t in old] for i in (250,259,263))
            and len(x)==len(z)==69 and sum(t["terms"] for t in x)==1346553
            and sum(a["nodes"] for t in z for a in t["geometry"])==176139,
            "Complete R1 four-spoke wheel inputs")
    for t,a in zip(x,z,strict=True):
        require(t["index"]==a["index"] and t["cotrees"]==a["cotrees"]==114 and
                t["bare"]==a["bare"] and len(t["all_currents"])==16 and all(len(row)==3 for row in t["all_currents"])
                and all(Fraction(u) and Fraction(v) and not Fraction(w) for row in t["all_currents"] for u,v,w in row)
                and digest(t["all_currents"])==a["current_sha256"],"Dual R1 wheel contraction")
    require(len(l["graphs"])==196 and (l["entries"],l["distinct"],l["three_real"])==(86654,64995,36374)
            and r["classes_sha256"]==l["entries_sha256"] and r["cuts"]==9225
            and s["counts"]==[18,451,0,271] and s["nested"]==l["nested_count"]==1663 and
            s["digests"]==[digest(x) for x in (l["rational"],l["closed"],l["eight"]["sets"],l["nine"]["sets"])],
            "Simultaneous cubic fields, pointwise lifts and padding")
    return [rx,b/"wheel_r14.json",REV/(p+"twistor-r14.md")]+[
        a/(n+e) for a,n in ((b,"level_one"),(REV,p+"level-one"),(REV,p+"level-cuts")) for e in (".md",".py",".json")]


def verify_ring_pairing():
    b=ROOT/"explore/twisted-holography-N4/annular-handle/unmarked"
    x,y=read(b/"comparison-map.json"),read(REV/"2026-12-13-rotated-contact.json")
    require(x["ring_pair_ranks_N_2_to_7_D_4_to_16_even"]==
            [[(n-1)*(8*d+6) for d in range(4,17,2)] for n in range(2,8)]
            and x["derivative_transfer_checks"]==561 and x["positive_even_tail_pivots"]==24
            and Fraction(x["last_even_tail_pivot"])>0 and y["spin"]==13420 and len(y["blocks"])==33
            and y["blocks"][-1]==[12,8,390] and y["box"]==[(i+1)*(i+2)//2 for i in range(13)],
            "Quantum ring pairing and rotated contact")
    return [a/(n+e) for a,n in ((b,"comparison-map"),(REV,"2026-12-13-rotated-contact")) for e in (".md",".py",".json")]


def verify_signed_tail_boundary():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x,y,z=(read(b/(s+".json")) for s in ("split_boundary","tail_pfaffian","small_tail"))
    require([len(x[h]) for h in ("2","4","6")]==[1,3,3] and all(len(r)==3 for rows in x.values() for r in rows)
            and [r["through"] for r in y["controls"]]==[14,9] and [r["samples"] for r in y["census"]]==[39,1995]
            and [r["by_separator"] for r in y["census"]]==[
                dict(elementary=3,strict=9,corner=9,excluded=18),
                dict(elementary=60,strict=213,corner=198,excluded=1524)]
            and [z["coefficients"][h]["sum_b1_b3"] for h in ("4","6")]==[
                ["32752/826875","1027/89600"],["-113613502991/74493168750","49118099/338688000"]]
            and sum(w["labels"] for w in z["disks"])==78,
            "Signed tail on the projective boundary and exact sizes one and three")
    return [b/(s+e) for s in ("split_boundary","tail_pfaffian","small_tail") for e in (".md",".py",".json")]+[b/"support.py",b/"split_tail.py"]


def verify_two_zigzags():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    x=[read(b/f"current_{i}.json") for i in (117,127)]
    y=read(REV/"2026-12-13-z5-general.json")
    z=read(b/"z5_general.json")
    require(all(t["rank"]==33 and t["automorphisms"]==1 and len(t["integrals"])==14
            and len(t["currents"])==16 and all(len(row)==3 for row in t["currents"]) for t in x)
            and [t["index"] for t in z]==[117,127] and [t["eight_sets"] for t in z]==[1387,1537]
            and sum(t["chart"]["solves"] for t in y["graphs"])==20800
            and y["directions"]["joint"]["always"][3]==511 and len(y["directions"]["primes"])==96
            and len(z[1]["exceptional"]["polynomial"])==11, "Zigzag tensors and exceptional degree ten")
    return [b/("current_"+str(i)+".json") for i in (117,127)]+[a/(n+e) for a,n in
            ((b,"z5_general"),(REV,"2026-12-13-z5-general")) for e in (".md",".py",".json")]


def verify_dressing_formula():
    b=ROOT/"explore/twisted-holography-N4/annular-handle/unmarked"
    x,y=read(b/"regular-jet.json"),read(REV/"2026-12-13-doublet-jet.json")
    require(x["raw_and_independent_shifts"]["equalities"]==3377 and x["descent"]["levels"]==413202
            and x["descent"]["weights"]==64 and len(x["collision_and_poles"])==11
            and sum(r["weights_checked"] for r in x["collision_and_poles"])==253
            and y==dict(characters=750, trace_identities=3, quotient_terms=36),
            "Quantitative discriminant dressing and sharpness for two colors")
    return [a/(n+e) for a,n in ((b,"regular-jet"),(REV,"2026-12-13-doublet-jet")) for e in (".md",".py",".json")]


def verify_sharp_dressing():
    b=ROOT/"explore/twisted-holography-N4/annular-handle/unmarked"
    x=read(b/"sharp-jet.json")
    require(x["ranks"]==list(range(2,10)) and x["matrix_types"]==["traceless","full"]
            and x["spin"]["max_weight"]==128 and x["spin"]["minimum_weight_checks"]==750
            and x["color"]["cleared_transition"]==x["color"]["nonzero_transition"]==336
            and x["color"]["cross_homotopies"]==896 and x["color"]["pair_selector"]==5784,
            "Sharp exponent in the specified free graviton subalgebra at every rank")
    return [b/("sharp-jet"+e) for e in (".md",".py",".json")]


def verify_active_disk_poles():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x,z,r=(read(b/(p+".json")) for p in ("active_poles","active_bundles","rooted_support"))
    y=x["orbits"]
    require(x["degree"]==37 and x["dimension"]==21 and len(y)==12 and sum(len(u["disks"]) for u in y)==60
            and [sum(u["poles"][j]["checks"] for u in y) for j in range(2)]==[180,162]
            and z["nodes"]==195 and len(z["classes"])==5 and all(len(c["graph"])==12 for c in z["classes"])
            and [[1 if Fraction(t["total"])>0 else -1 if Fraction(t["total"])<0 else 0 for t in c["tests"]]
                 for c in z["classes"]]==[[1,1,-1],[1,1,1],[-1,-1,-1],[-1,-1,1],[-1,1,-1]]
            and r[-1]["size"]==7 and sum(t[1] for t in r[-1]["checks"])==13332
            and r[-1]["counts"]==dict(corner1=5283,corner3=189,corner5=108,elementary=1687,strict=6065,excluded=105423),
            "Rooted support through seven and five sharp signed bundle densities")
    return [b/(s+e) for s in ("active_poles","rooted_support","active_bundles") for e in (".py",".json")]+[b/"active_poles.md",b/"rooted_support.md"]


def verify_integrated_fan():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    t=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x=read(b/"fan.json")["checks"]
    y=read(b/"fan_bounds.json")
    z,w=read(t/"moving_sign.json"),read(t/"moving_single.json")
    v,f=read(t/"moving_weights.json"),read(t/"moving_fields.json")
    require(len(v)==8 and sum(r["settings"] for r in v.values())==594 and f.keys()==w.keys()
            and all(sorted(r["order"])==list(range(-1,18)) for r in f.values())
            and [x[i][0]["scalar"] for i in ("611","2033","539")]==["-1","513618/7295","934764/7295"]
            and y["margin13"]==27312==sum(r["lower13"] for r in y["parts"][1:])-y["parts"][0]["upper13"]
            and [r["terms"] for r in y["parts"]]==[104965,841359,994560]
            and len(z["centroid"])==13 and len(z["corner"])==23 and z["slope"]["positive_ray_disks"]==52
            and w.keys()==z["centroid"].keys() and all(len(r["brackets"])==18 for r in w.values()),
            "All 234 single integrations change sign and the integrated fan has positive sum")
    return ([t/"moving_weights_inputs.json",t/"moving_fields.json",t/"moving_fields.py"]+[a/(n+e) for a,n in ((b,"fan"),(b,"fan_bounds"),(t,"moving_sign"),(t,"moving_weights")) for e in (".md",".py",".json")]+
            [b/"fan_upper.inc",b/"fan_lower.inc",t/"moving_sign_inputs.json",t/"moving_single.py",t/"moving_single.json"])


def verify_twelve_irreducible_signs():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    expected={1022:1,1101:1,1139:1,2065:-1,2185:-1,1543:-1,555:1,575:-1,1017:1,1709:-1,596:1,542:-1}
    names=("patch","patch_end","terminal")
    rows={int(k):v for s in names for k,v in read(b/(s+".json")).items()}
    require(rows.keys()==expected.keys() and all(len(v)==3 and all(Fraction(t["direct"])*expected[i]>0 for t in v)
            for i,v in rows.items()),"Fixed signs in classes 648, 1903 and 1095")
    return [b/(s+e) for s in names for e in (".py",".json",".md")]


def verify_separation_and_rigidity():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x,y=(read(b/(n+".json")) for n in ("rooted_rigidity","separating_tail"))
    z=read(REV/"2026-12-13-active-bundles.json")
    require(len(x["tower"])==12 and x["tower"][-1]==[47,169667,148189,975361,907284]
            and sum(sum(n for i,n in r["ranks"]) for r in x["census"])==136248
            and y["test_count"]==1233 and y["signed_stacked"]==[[-1,81],[1,81]]
            and sum(r[1] for r in y["signature"])==411
            and len(z)==12 and all(len(v)==3 and all(v) for _,v in z),
            "Height rank, all separating scales and independent elementary split integrals")
    return [a/(n+e) for a,n in ((b,"rooted_rigidity"),(b,"separating_tail"),(REV,"2026-12-13-active-bundles")) for e in (".md",".py",".json")]


def verify_mixed_zigzags():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    x=[read(b/f"current_{i}.json") for i in (73,75,96)]
    y=read(REV/"2026-12-13-z5-mixed.json")
    z=read(b/"z5_mixed.json")
    require(all(t["rank"]==33 and t["automorphisms"]==1 and len(t["integrals"])==14
            and len(t["currents"])==16 and all(len(row)==3 for row in t["currents"]) for t in x)
            and [t["index"] for t in z]==[73,75,96] and z[2]["common_127"]==840
            and sum(t["chart"]["solves"] for t in y["graphs"])==31200
            and y["directions"]["triple"]["all"]["counts"][2]==71
            and y["directions"]["paired"]["all"]["counts"][3]==390
            and [r["common"] for r in y["controls"]["eight"]]==[1575,840,492,492,187,73,73]
            and len(z[2]["exceptional"]["polynomial"])==11, "Three mixed zigzags and joint current recovery")
    return [b/("current_"+str(i)+".json") for i in (73,75,96)]+[b/"z5_first.py"]+[a/(n+e) for a,n in
            ((b,"z5_mixed"),(REV,"2026-12-13-z5-mixed")) for e in (".md",".py",".json")]


def verify_coplanar_initial():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x=read(b/"rooted_minor.json")
    require(len(x["weights"])==16 and x["weights"][-4:]==["272/43","-2","-3","1"] and x["prime"]==1000003
            and len(x["scalars"])==40 and x["scalars"][:4]==["18","9/2","-9/8","27/32"]
            and [r["controls"] for r in x["census"]]==[3,12,60,312,1687]
            and all(r["last_trial"]==0 and all(r["first"][-3:]) for r in x["census"]),
            "Exact determinant order on elementary disks and coplanar force witnesses")
    return [b/"rooted_gale.md"]+[b/("rooted_minor"+e) for e in (".py",".json",".md")]


def verify_cycle_r1():
    b=ROOT/"explore/circuit-general/twistor-completion/first"
    x,y=read(b/"cycle_ranks_1.json"),read(REV/"2026-12-13-cycle-r1.json")
    require(x["graphs"]==y["graphs"]==196 and x["top"]==y["top"]==8643 and x["failures"]==y["failures"]==16
            and [u["index"] for u in y["incidence"]]==[62,74,145]
            and all({0,1}<=set(u["common"]) for u in y["incidence"])
            and [(r["index"],r["top"],len(r["failures"])) for r in x["rows"]]==
                [(r["index"],r["top"],len(r["failures"])) for r in y["rows"]],
            "Cycle-rank reconstruction including the sixteen exceptional flats")
    return [b/"cycle_ranks.py",b/"cycle_ranks_1.json",REV/"2026-12-13-cycle-fields.py",
            REV/"2026-12-13-cycle-r1.md",REV/"2026-12-13-cycle-r1.json"]


def verify_root_chains():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x=read(b/"rooted_chains.json")
    require([r[0] for r in x["census"]]==list(range(1,32,2)) and
            [r[4] for r in x["census"][:6]]==[1,21,471,13332,424080,14471265]
            and x["census"][-1][4]==122541649497179825370300
            and all(sum(r[1:4])==r[4] for r in x["census"])
            and [r[2] for r in x["tests"]]==[3,0,12,51,267,1437,7983]
            and [sum(r[3].values()) for r in x["tests"][2:]]==[1,3,12,52,241],
            "Sharp support on odd rooted disks, incidence counts and all elementary stress controls")
    return [b/("rooted_chains"+e) for e in (".py",".md",".json")]


def verify_regular_action():
    b=ROOT/"explore/twisted-holography-N4/annular-handle/unmarked"
    a=read(b/"regular-action.json")
    require(a["color"]==dict(exchange_entries=1056,metric_entries=568,noncommuting=171,trace_tests=192)
            and a["momentum"]==dict(edge_terms=44,exterior_primitives=8,nonzero_output_terms=200,swapped_terms=44)
            and a["potential_identities"]==1800 and a["ranks"]==list(range(2,10)),
            "Secondary bracket with two general inputs, momentum, potential and metric controls")
    return [b/("regular-action"+e) for e in (".py",".md",".json")]


def verify_three_ghosts():
    b=ROOT/"explore/taxonomy/10d-order-four/lower/three"
    a=read(b/"check.json")
    t=REV/"2026-12-13-three-ghost.json"
    x=read(t)
    require(a["labelled"]==x["placements"]==3036 and x["laplace_checks"]==36
            and x["prism_orbits"]==1277 and a["shapes"]==x["shapes"]=={"2":53,"3":39}
            and a["determinant"]==x["determinant"]=="-23333772641/1725266865358747177379168256000000000"
            and [r["total"] for r in a["rows"]]==[r["total"] for r in x["sums"]],
            "Exact three-input period span from independent direct prism summation")
    return [b/"README.md",b/"check.json",b/"check.py"]+[t.with_suffix(e) for e in (".md",".py",".json")]


def verify_unrooted_disks():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    a=read(b/"disk_support.json")
    require([r[0] for r in a["counts"]]==list(range(2,31,2)) and
            [r[-1] for r in a["counts"][:6]]==[1,6,97,2182,57501,1673908]
            and all(n+sum(c)==t and len(c)==s//2 for s,n,c,t in a["counts"])
            and [r[1] for r in a["stresses"]]==[1,3,12,52,241,1173]
            and all(r[2]=={"0":r[1]} for r in a["stresses"]),
            "Six motions of each elementary disk through eight and exact support through thirty")
    return [b/("disk_support"+e) for e in (".py",".md",".json")]


def verify_two_ghosts():
    b=ROOT/"explore/taxonomy/10d-order-four/lower/two"
    a=read(b/"check.json")
    t=REV/"2026-12-13-two-ghost.json"
    x=read(t)
    require(x["prism_orbits"]==7555 and a["shapes"]==x["shapes"]
            and sum(r["direct"]+r["leaf_halved"] for r in a["shapes"])==588016
            and sum(r["laplace"] for r in x["counts"])==107
            and a["determinant"]==x["determinant"]=="567373919129459681/415047449799353808462106507345920000000000"
            and [r["total"] for r in a["rows"]]==[r["total"] for r in x["counts"]],
            "Exact two-input period span with the full mixed trace")
    return [b/"README.md",b/"check.json",b/"check.py"]+[t.with_suffix(e) for e in (".md",".py",".json")]


def verify_quartic_signs():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    names=("internal_pair","quartic","offset","shift_apex","last_pole")
    x,y,z,u,v=(read(b/(n+".json")) for n in names)
    tests={int(k):r for block in (x,y,z) for k,r in block.items()}
    values={1552:-1727400408,2123:2504584152,1015:8657171250,2159:-25408743300,
            1603:3766590240,2064:-10239266880,1102:23696760750,1601:-65334172500,
            1724:15847933110,1548:-41410027980}
    require({i:r[0]["direct"] for i,r in tests.items()}==values
            and all(len(r)==3 and all(t["generic"] and t["direct"]*values[i]>0 for t in r)
                    for i,r in tests.items())
            and [t["terms"] for t in u["coefficients"]+v["coefficients"]]==[21354,34630,68056,56871,111605,1471]
            and len(u["checks"])==3 and len(v["checks"])==6
            and int(u["checks"][0]["direct"])==-61393386480
            and all(int(t["direct"])==int(t["C"])+int(t["Q"])<0 for t in u["checks"])
            and {t["disk"] for t in v["checks"]}=={551,581}
            and all(t["direct"]==sum(int(t[k]) for k in (("L","J") if t["disk"]==581 else ("boundary","chain"))) and (t["direct"]>0)==(t["disk"]==581)
                    for t in v["checks"]),
            "Thirteen strict one-corner signs by interior poles and quartic contraction")
    return [b/(name+ext) for name in names for ext in (".md",".py",".json")]


def verify_ward_bridge():
    b=ROOT/"explore/line-defects/4d-cs-crossing/chambers"
    a=read(b/"resistance.json")
    z=read(b/"bridge.json")
    v=REV/"2026-12-13-resistance.json"
    t=read(v)
    require([len(c["contributions"]) for c in a]==[row["count"] for row in t["channels"]]==[1,4,1,22,12,19,6]
            and t["shapes"]==35 and len(a)==7 and len(t["channels"])==7
            and [[s and s["terms"] for s in r["channels"]] for r in a]
            ==[[s and s["terms"] for s in r["channels"]] for r in t["channels"]]
            ==[[None,None],[73,153],[48,None],[3365,535],[None,823],[14820,2330],[None,3972]]
            and all(s["twice_slack"]==1 for r in a for s in r["channels"] if s)
            and all(s["minimum"]==1 for r in t["channels"] for s in r["channels"] if s)
            and a[2]["channels"][0]["sha256"]==z["numerator"]
            and z["pi2_b"]==t["bridge"]["pi2_b"]==["1/7680","-1/11520"] and z["d"]==t["bridge"]["d"]==0,
            "Six smoothed Ward graphs and the closed triangle behind a bridge")
    return [f/(n+e) for f,n in ((b,"resistance"),(b,"bridge"),(REV,"2026-12-13-resistance")) for e in (".md",".py",".json")]


def verify_six_disk_signs():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    a=read(b/"signs.json")
    x=read(b/"twin.json")
    indices={k:[i for r in a["classes"].values() for i in r.get(k,[])]
             for k in ("negative","positive","changing")}
    require(a["counts"]=={"irreducible":[14,15,23],"one-1":[8,23,0],"one-3":[0,2,0],"one-5":[3,9,0]}
            and [len(t) for t in indices.values()]==[49,25,23]
            and len(set().union(*indices.values()))==97 and 1082 in indices["negative"]
            and len(a["cut_values"])==45 and all(int(i) in indices["positive" if v>0 else "negative"] and v
                for i,v in a["cut_values"].items())
            and len(x)==3 and x[0]["direct"]==-307961832000
            and all(t["direct"]==int(t["first"])+int(t["second"])<0 for t in x),
            "Full pointwise sign classification of the 2530 oriented six-loop disk densities")
    return [b/(n+e) for n in ("twin","signs") for e in (".md",".py",".json")]


def verify_chord_height():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    a=read(b/"disk_marginal.json")
    t=read(b/"height_degree.json")
    from math import prod
    require([r[0] for r in a["tests"]]==[25,27,45] and len(a["motions"])==6
            and all(len(r[2])==2 and all(len(y[5])==6 and all(len(c)==3 for c in y[5]) for y in r[2]) for r in a["tests"])
            and [r["layouts"] for r in t]==[1,2,5,17,67,217]
            and [r["positive"] for r in t]==[1,2,5,17,63,202]
            and [r["cones"] for r in t]==[1,2,6,34,251,1567]
            and all(len(r["checks"])==4 and r["orthants"]==2**n
                    and all(Fraction(v["laplace"])*prod(v["g"])==(-1)**(n*(n+1)//2)
                            for v in r["checks"]) for n,r in enumerate(t,1)),
            "Chord moments and signed Laplace degrees through six positions")
    return [b/(name+ext) for name in ("height_degree","disk_marginal") for ext in (".md",".py",".json")]


def verify_second_ward_triangle():
    b=ROOT/"explore/line-defects/4d-cs-crossing/chambers"
    a=read(b/"triangle.json")
    x=read(b/"resistance.json")
    require(a["numerator"]==x[1]["channels"][0]["sha256"] and a["identities"]==16
            and a["pi2_b"]==["-43/92160","1/3840","1/27648"],
            "Fourth-order Ward coefficient on the triangle with a single free spoke at the bridge")
    return [b/("triangle"+e) for e in (".py",".md",".json")]


def verify_bare_ghosts():
    b=ROOT/"explore/taxonomy/10d-order-four/lower/bare"
    a=read(b/"check.json")
    t=REV/"2026-12-13-bare-ghost.json"
    x=read(t)
    require(a["direct"]==x["direct"]==156 and 2*a["leaf_halved"]==x["leaf"]==168
            and a["determinant"]==x["determinant"]=="13918133/1190225926908721653350400000000000"
            and [r["coefficients"] for r in a["rows"]]==[r["coefficients"] for r in x["records"]],
            "Four inputs at zero total jet order and the bare supercharge period table")
    return [b/"README.md",b/"check.json",b/"check.py"]+[t.with_suffix(e) for e in (".md",".py",".json")]


def verify_marked_blocks_and_law():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x,y,z=(read(b/(n+".json")) for n in ("marked_blocks","fixed_marked","disk_law"))
    require(x["marked"]==1428 and x["zero_reciprocal_tests"]==1116
            and x["removed_scales"]=={"0":312,"1":333,"2":270,"3":270,"5":243}
            and sum(x["outside_first"].values())==1428
            and [(v["h"],v["count"]) for v in y["moments"]]==[(2,462),(4,715),(6,2380)]
            and y["D4_S2"]=="34946581/188795486880000" and y["D6_1"]=="-1/2330808480000"
            and y["U6"]==["-48759652769/839091052800000","95822891/16738231910400"]
            and z["charts"]["count"]==2530 and z["dual"]==[126]*4 and z["two"]["count"]==4410,
            "Marked disk scale blocks, three physical integrals and the two-direction orbit law")
    return [b/(n+e) for n in ("marked_blocks","fixed_marked","disk_law") for e in (".md",".py",".json")]


def verify_triangle_first_and_exceptional_squares():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    rev="2026-12-13-z5-"
    names=("binary","geometry","square","differentiated")
    a,c,d,e=(read(REV/(rev+n+".json")) for n in names)
    t=read(b/"z5_triangles.json")
    q=read(b/"z5_quadratic.json")
    first=(69,70,71,74,82,90)
    square=(82,90,96,127)
    require(t["checked"]==136 and [g["positive"] for g in t["graphs"]]==[19,22,16,31,30,32]
            and [g["index"] for g in q]==list(square)
            and [g["exceptional"]["real"] for g in q]==[4,6,10,6] and d["rows"]==14305,
            "Incidence subdivisions and the defective directions on four other tensors")
    for ids,reviews,stem,solves in ((first,a["graphs"]+c["graphs"],"current_",10400),(square,e,"squares_",31850)):
        require([y["chart"]["index"] for y in reviews]==list(ids),"Six first and four square inputs")
        for r in reviews:
            i=r["chart"]["index"]
            x=read(b/(stem+str(i)+".json"))
            terms={v["slot"]:v["channels"] for v in x["integrals"]}
            require(r["chart"]["solves"]==solves and len(terms)==(14 if stem=="current_" else 3+(i==82))
                    and len(r["planes"])==(14 if stem=="current_" else 3)
                    and all(terms[p["slot"]]==p["euler"]["channels"] for p in r["planes"]),
                    "Independent Euler comparison at "+str(i))
            if stem=="current_":
                require(len(x["currents"])==16 and x["rank"]==33
                        and x["checks"]["row_rank"]==r["tensor"]["rank"]
                        and [x["checks"]["signs"].count(k) for k in (1,-1,0)]==r["tensor"]["signs"],
                        "All original edges and three dipoles at "+str(i))
            elif i==82:
                require(d["euler"]["channels"] in terms.values(),"Direct square at level ten")
    return ([b/(s+str(i)+".json") for s,ids in (("current_",first),("squares_",square)) for i in ids]
            +[b/"z5_squares.py",b/"z5_first.py",b/"z5_mixed.py"]
            +[p/(n+ext) for p,ns in ((b,("z5_triangles","z5_quadratic")),(REV,[rev+n for n in names]))
              for n in ns for ext in (".md",".py",".json")])


def verify_spoke_fractions():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    s,r=read(b/"spoke.json"),read(b/"rectangle.json")
    t=s["rows"]
    require(s["denominator"]==14175 and len(t)==23 and
            all(u*v<0 and (u>0)==(i=="1095") for i,(u,v) in t.items()) and
            len(r["cases"])==len({(i,j) for i,j,u,v in r["cases"]})==67
            and r["all_degree_four"]==165 and {str(i) for i,j,u,v in r["cases"]}==set(t)
            and [sum(row[2:].count(j) for row in r["cases"]) for j in range(4)]==[128,3,2,1],
            "Reversals after the three spoke splits and at all available four-spoke centres")
    return [b/(n+e) for n in ("spoke","rectangle") for e in (".md",".py",".json","_inputs.json")]


def verify_square_opposite():
    b=ROOT/"explore/line-defects/4d-cs-crossing/chambers"
    p=b/"square-opposite"
    q="2026-12-13-square-opposite"
    s,r=read(p/"check.json"),read(REV/(q+".json"))
    require(s["terms"]==r["terms"]==823 and s["original"]==read(b/"resistance.json")[4]["channels"][1]["sha256"]
            and (s["residue_cases"],s["letter_checks"],r["moments"],r["divisions"])==(97,65,42,873)
            and len(s["examples"])==len(r["checks"])==3
            and all(v["point"]==t["point"] and v["kernel"]==t["kernel"] and len(t["kernel"])==4
                    for v,t in zip(s["examples"],r["checks"])), "Opposite square and reversed transverse integrations")
    return [p/"README.md",p/"check.json",p/"check.py"]+[REV/(q+e) for e in (".md",".py",".json")]


def verify_square_adjacent():
    b=ROOT/"explore/line-defects/4d-cs-crossing/chambers"
    p=b/"square-adjacent"
    q="2026-12-13-square-adjacent"
    s,r=read(p/"check.json"),read(REV/(q+".json"))
    x=read(b/"resistance.json")[3]["channels"]
    require((s["radial_primitives"],s["partial_fractions"],r["reversed"],r["divisions"])==(25,972,138,1944)
            and len(r["samples"])==6, "Adjacent square primitives and reversed solves")
    for v in x:
        m=v["twice_pole"]
        z=s["channels"][str(m)]
        require(v["sha256"]==z["sha256"] and v["terms"]==z["terms"] and len(z["examples"])==3
                and all(len(a["coefficients"])==8 for a in z["examples"])
                and [dict(q=m,**a) for a in z["examples"]]==[a for a in r["samples"] if a["q"]==m],
                "Adjacent square on the two transverse pole orders")
    return [p/"README.md",p/"check.json",p/"check.py"]+[REV/(q+e) for e in (".md",".py",".json")]


def verify_turn_chains():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    a,c=read(b/"turn_marked.json"),read(b/"turn_terminal.json")
    require(a["marked_indices"]==[[1,5],[6,4],[827,7],[928,7],[1424,8],[1451,8]]
            and a["continuation_checks"]==40 and (c["tests"],c["angular_comparisons"])==(250,2000)
            and a["values"][3]["positive_single"]==["-14561/943977434400000","1/590413824000"]
            and all(t["turn"]==a["values"][t["h"]-3]["positive_single"]
                    for t in c["values"] if t["power"]==0)
            and [(t["h"],t["power"]) for t in c["values"]]==[(h,i) for h in (4,6) for i in range(4)],
            "Turning chains at all even sizes, six additional marks and terminal face powers")
    return [b/(n+e) for n in ("turn_marked","turn_terminal") for e in (".md",".py",".json")]


def verify_triangle_scalar():
    b=ROOT/"explore/line-defects/4d-cs-crossing/chambers"
    p="2026-12-13-wilson-scalar"
    t,w=read(b/"triangle_scalar.json"),read(REV/(p+".json"))
    require(t["numerator"]==w["numerator"]==read(b/"resistance.json")[1]["channels"][1]["sha256"]
            and t["identities"]==19 and t["pi2_d"]==w["pi2_d"]==["29/184320","-1/1440","-11/276480"],
            "All four contributions to the second triangle channel, including the angular integrations")
    return [a/(n+e) for a,n in ((b,"triangle_scalar"),(REV,p)) for e in (".md",".py",".json")]


def verify_prism_wilson():
    b=ROOT/"explore/line-defects/4d-cs-crossing/chambers"
    p=b/"prism"
    q="2026-12-13-prism-wilson"
    s,r=read(p/"check.json"),read(REV/(q+".json"))
    x=read(b/"resistance.json")[5]["channels"]
    require((s["radial_primitives"],s["star_primitives"],r["moments"],r["divisions"])==(25,98,100,196)
            and len(r["probes"])==4, "Triangular prism primitives and reversed solves")
    for v in x:
        m=v["twice_pole"]
        z=s["channels"][str(m)]
        require(v["sha256"]==z["sha256"] and v["terms"]==z["terms"] and len(z["examples"])==2
                and all(len(a["coefficients"])==4 for a in z["examples"])
                and [dict(q=m,**a) for a in z["examples"]]==[a for a in r["probes"] if a["q"]==m],
                "Triangular prism on the two transverse pole orders")
    return [p/"README.md",p/"check.json",p/"check.py"]+[REV/(q+e) for e in (".md",".py",".json")]


def verify_complete_four_spokes():
    from hashlib import sha256
    from math import prod
    b=ROOT/"explore/circuit-general/twistor-completion/first"
    v="2026-12-13-"
    a=read(b/"wheel_r24.json")
    k=read(b.parent/"kernels.json")
    four=[g for g in k if g["core"]=="W4"]
    target=[g["index"] for g in four if any(map(Fraction,g["channels"].values()))]
    second=[i for i in target if k[i]["classification"]=="R2"]
    h=REV/(v+"twistor-r24.jsonl")
    r=[json.loads(z) for z in h.read_text().splitlines()]
    require(len(four)==191 and len(target)==186 and [244]+[g["index"] for g in a]==second
            and len(a)==len(r)==113 and sum(g["terms"] for g in a)==3967105
            and sum(g["histograms"] for g in r)==154003
            and sum(c["nodes"] for g in r for c in g["geometry"])==276375,
            "Remaining level-two four-spoke tables")
    for x,y in zip(a,r,strict=True):
        i=x["index"]
        t=x["all_currents"]
        u=x["header"]
        require(i==y["index"] and x["cotrees"]==y["cotrees"]==114
                and x["bare"]==y["bare"]==[k[i]["channels"][j] for j in ("0","3","5")]
                and [p["prime"] for p in y["geometry"]]==u["primes"] and prod(u["primes"])>2*int(u["bound"])
                and len(t)==16 and all(len(row)==3 and all(len(z)==3 and all(map(Fraction,z))
                    for z in row) for row in t) and x["report"]["histograms"]==y["histograms"]
                and sha256(json.dumps(t).encode()).hexdigest()==y["current_sha256"],
                "Original W4 current comparison at "+str(i))
        for j in range(3):
            for c in range(3):
                flow=[Fraction(0) for _ in k[i]["full_balanced_sources"]]
                for (start,end),row in zip(k[i]["original_edges"],t,strict=True):
                    flow[start]+=Fraction(row[j][c])
                    flow[end]-=Fraction(row[j][c])
                require(flow==[s[j]*Fraction(x["bare"][c]) for s in k[i]["full_balanced_sources"]],
                        "Signed historical conservation at "+str(i))
    f=read(b/"four_spokes.json")
    w,g,c=[read(REV/(v+n+".json")) for n in ("w4-support","w4-real","cycle-r24")]
    require([t["index"] for t in f["records"]]==target and [t["index"] for t in g["records"]]==second
            and [t["index"] for t in c["rows"]]==second
            and [z["index"] for z in four if z["index"] not in target]==w["zero"]
            and [w[n]["count"] for n in ("first","lower","padding","nests")]==[284,0,389,1797]
            and w["nests"]["first"]==[[0,1,3,4,6],[0,1,3,4,6,10,12,13,14]]
            and sum(t["positive"]+t["negative"] for t in w["terms"].values())==8928
            and (c["top"],c["failures"],c["discriminants"])==(2280,12,5358),
            "Five and nine label census over all four-spoke originals")
    require(f["real"]==g["counts"]=={"0":2,"2":46,"4":49,"6":17} and f["real_total"]==390
            and len(g["legendre"])==114 and len(g["obstructions"])==18
            and [dict(edges=z["edges"],real=z["real"]) for z in f["obstructions"]]==g["obstructions"]
            and [z["real"] for z in f["records"] if "real" in z]==[z["real"] for z in g["records"]]
            and all(t["determinant"] for t in f["records"]),"Opposite W4 pencils and real lower bound")
    return [h,b/"wheel_r24.json",REV/(v+"twistor-r24.md"),REV/(v+"cycle-r24.md"),REV/(v+"cycle-r24.json")]+[
        p/(n+e) for p,n in ((b,"four_spokes"),(REV,v+"w4-support"),(REV,v+"w4-real")) for e in (".md",".json",".py")]


def verify_wilson_bipartite():
    b=ROOT/"explore/line-defects/4d-cs-crossing/chambers"
    p=b/"bipartite"
    q="2026-12-13-bipartite-wilson"
    x,y=read(p/"check.json"),read(REV/(q+".json"))
    z=x["checks"]
    require(x["terms"]==3972 and x["sha256"]==read(b/"resistance.json")[6]["channels"][1]["sha256"]
            and [z[k] for k in ("factors","internal_factors","angular_primitives","folded_primitives")]==[75,65,25,184]
            and (y["divisions"],y["moments"])==(1656,45)
            and x["examples"]==y["probes"] and len(y["probes"])==3
            and all(len(t["coefficients"])==4 for t in y["probes"]),"Two independent bipartite word reductions")
    return [p/"README.md",p/"check.json",p/"check.py"]+[REV/(q+e) for e in (".md",".py",".json")]


def verify_lift64():
    from math import prod
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    y=read(b/"lift64.json")
    require(y["disk"]==1153 and len(y["edges"])==18 and y["grid"]==194400
            and len(set(y["stream_sha256"]))==len(set(y["primes"]))==8
            and y["trial_bound"]+y["proposal_bound"]<prod(y["primes"])
            and [v["stats"][0] for v in y["coefficients"]]==[4973,2771,3274,3274,3487]
            and len(y["controls"])==3 and y["controls"][0]["cleared"]==-626568929280
            and y["sectors"]["symmetric"],"Five integer polynomials after three degree-four eliminations")
    return [b/("lift64"+e) for e in (".md",".cpp",".py",".json")]


def verify_one_z_square():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    p="2026-12-13-"
    x,z=read(b/"one_square.json"),read(REV/(p+"z5-extra.json"))
    y,w=read(b/"four_readings.json"),read(REV/(p+"four-readings.json"))
    ids=(144,95,76)
    require(all(tuple(v["index"] for v in g)==ids for g in [x["records"],y,w])
            and [v["real"] for v in x["cases"]]==[4,2,6,3,6,10,6]
            and [v["real"] for v in z["ranks"]]==[4,2,6,4,6,10,6]
            and all(a["rational"]["prime"]**2==c["modulus"] and c["signs"]==[-1,1]
                for a,c in zip(y,w,strict=True)) and sum(t["points"] for t in w)==135743,
            "Three rational squares, nonrational orbits and four-reading obstructions")
    for i,s,t in zip(ids,x["records"],z["records"],strict=True):
        u=read(b/("current_"+str(i)+".json"))
        f,q=t["first"],t["square"]
        a={k["slot"]:k["channels"] for k in u["integrals"]}
        require(i==f["chart"]["index"]==q["chart"]["index"] and f["chart"]["solves"]==10400
            and q["chart"]["solves"]==31850 and len(f["planes"])==len(a)==14 and len(u["currents"])==16
            and all(a[m["slot"]]==m["euler"]["channels"] for m in f["planes"])
            and q["plane"]["euler"]["channels"]==s["integral"]["channels"]
            and f["check"]["signs"]==[u["checks"]["signs"].count(j) for j in (1,-1,0)]
            and f["check"]["rank"]==u["checks"]["row_rank"]==5,"Direct Euler check at "+str(i))
    return [b/("current_"+str(i)+".json") for i in ids]+[
        base/(n+e) for base,n in ((b,"one_square"),(b,"four_readings"),(REV,p+"z5-extra"),(REV,p+"four-readings"))
        for e in (".md",".py",".json")]


def verify_joint_turns():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    j=read(b/"turn_joint.json")
    a=read(b/"side_change.json")
    d=read(b/"fixed_marked.json")
    require([(r["h"],r["count"]) for r in j["moments"]]==[(3,330),(4,715),(5,1365),(6,2380)]
            and j["D4_S2"]==["-105764797/32364940608000","44593/95126814720"]
            and [Fraction(t)-Fraction(s)/40 for t,s in zip(j["D6_1"],j["D4_S2"],strict=True)]==list(map(Fraction,j["U6_turn"]))
            and [Fraction(v)+Fraction(t) for v,t in zip(d["U6"],j["U6_turn"],strict=True)]==list(map(Fraction,j["U6_fixed_and_turn"]))
            and a["absolute_27_1e20"]==[3706127335,6960837523] and a["mass_checks"]==64
            and a["hermite_nodes"]==12 and sorted((t["p"],t["n"]) for t in a["turns"])==[(1,5),(2,4),(3,3),(4,2)],
            "All one-turn area powers at suffix two, and rigorous summed bounds at longer suffixes")
    return [b/(n+e) for n in ("turn_joint","side_change") for e in (".md",".py",".json")]


def verify_chain_schur():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x=read(b/"chain_state.json")
    a=x["chains"]
    require([t["size"] for t in a]==[3,4,5,6]
        and [t["multiple_count"] for t in a]==[0,12,60,216]
        and a[-1]["all_positive"]==[38202616220108,117271660580089313]
        and a[-1]["all_positive"]==[10**4*v+w for v,w in zip(read(b/"side_change.json")["absolute_27_1e20"],a[-1]["multiple"],strict=True)]
        and x["pair_boxes"]=={"3":4,"4":3,"5":2}
        and Fraction(a[-1]["all_positive"][1],10**24)*114 < Fraction(3,224000),
        "Positive series and rigorous summed chain mass at order six")
    return [b/("chain_state"+e) for e in (".md",".py",".json")]


def verify_wilson_poles():
    b=ROOT/"explore/line-defects/4d-cs-crossing/chambers/arbitrary-poles"
    p="2026-12-13-wilson-sectors"
    x,r=read(b/"check.json"),read(REV/(p+".json"))
    require(x["powers"]==r["poles"] and len(x["powers"])==6 and x["graph_zero"]=="pi*(-6 + pi**2)/9"
            and len(x["results"])==len(r["graphs"])==7
            and r["total"]==sum(sum(v["monomials"]) for v in x["results"])==155766
            and read(b/"triangles.json")==dict(first=[14,44,14],second=[6,9]),
            "Seven arbitrary Wilson pole families and the two star substitutions")
    for i,(a,c) in enumerate(zip(x["results"],r["graphs"],strict=True)):
        require(a["graph"]==c["graph"]==i and [v["total"] for v in c["cases"]]==a["monomials"]
                and [v["sha256"] for v in c["cases"]]==a["sha256"],"Monomial census via two sector tests")
    return [b/"README.md",b/"check.py",b/"check.json"]+[
        f/(n+e) for f,n in ((b,"triangles"),(REV,p)) for e in (".md",".py",".json")]


def verify_supports_size_five():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x=read(b/"cycle_pairs.json")
    sizes={"square":38460,"triangle":162459,"path":110124}
    require(set(x)==set(sizes) and all(x[t]["orbits"]==55239 and x[t]["layouts"]==s and x[t]["gap"]==0
            and x[t]["unit"]*sum(map(Fraction,x[t]["prices"]))==Fraction(x[t]["mean_upper"]) for t,s in sizes.items())
            and [x[t]["maximum"] for t in sizes]==[2278167269866,1605650293849,1048405682620]
            and sum(v["upper_1e8"] for v in x.values())==1067080676,
            "All five-edge disconnected supports and the path in the sixth mean")
    return [b/("cycle_pairs"+e) for e in (".md",".json",".py",".cpp","3.txt","4.txt","6.txt")]


def verify_symmetric_period():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    w,m=read(b/"signed64.json"),read(b/"mass64.json")
    require(w["units"]=="1e-13" and w["groups"]==3775
        and w["negative_0"]-w["positive_0"]-w["positive_1"]==w["strict_margin"]==1942
        and m["counts"]==[819069,606721] and [v["terms"] for v in m["tables"]]==[251334,303661]
        and [v["positive_left"] for v in m["tables"]]==[2849,2361]
        and all(v["terms"]==v["positive"]+v["negative"] for v in m["tables"]),
        "Sign after all seventeen integrations on the symmetric sixth-order disk")
    a=read(REV/"2026-12-13-signed64.json")
    v,w=map(Fraction,a["coefficients"])
    require([v+j*j*w for j in (9,18)]==list(map(Fraction,a["averages"]))
        and all(z<0 for z in (v,w)) and a["orbit_sums"][0]>0>a["orbit_sums"][1],
        "Three-angle independent angular quadratures and label sums")
    return [REV/("2026-12-13-signed64"+e) for e in (".md",".py",".json")]+[b/("signed64"+e) for e in (".md",".py",".json")]+[b/n for n in ("mass64.py","mass64.json","trials64.py")]


def verify_planar_four_marks():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x=read(b/"marked_four.json")
    require(x["signs"]=={"+":36,"-":3,"both":16} and len(x["controls"])==4
        and len(set(x["grids"]))==6 and x["prime_product"]>x["bound"]+x["proposed"]
        and [t["physical"][:3] for t in x["table"]]==[[96346,1,758],[33293,-984,-1],[140390,1,662],[96346,1,758]]
        and len({(r["disk"],r["mark"]) for r in x["changes"] if r["unit"]>0>r["negative"]})==16,
        "Signs over all 55 singly marked four-vertex integrands")
    return [b/("marked_four"+e) for e in (".md",".py",".cpp",".json")]


def verify_root_components():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x=read(b/"root_scale.json")
    require([(v["size"],v["count"],v["channels"]) for v in x]==[(2,3,3),(4,55,90),(6,1428,4170)]
        and all(sum((1+int(k[2])-int(k[0]))*n for k,n in v["support"].items())==v["channels"] for v in x)
        and x[-1]["support"]=={"0-4":132,"1-3":351,"1-4":297,"2-2":243,"2-3":189,"2-4":216},
        "Independent dilation at each marked interior vertex")
    return [b/("root_scale"+e) for e in (".md",".py",".json")]


def verify_mark_root_profiles():
    return verify_planar_four_marks()+verify_root_components()


def verify_second_five_spokes():
    from hashlib import sha256
    from math import prod
    b=ROOT/"explore/circuit-general/twistor-completion/first"
    v="2026-12-13-"
    a=read(b/"wheel_r25.json")
    k=read(b.parent/"kernels.json")
    five=[g for g in k if g["core"]=="W5"]
    target=[g["index"] for g in five if any(map(Fraction,g["channels"].values()))]
    second=[i for i in target if k[i]["classification"]=="R2"]
    h=REV/(v+"twistor-r25.jsonl")
    r=[json.loads(z) for z in h.read_text().splitlines()]
    require(len(five)==120 and len(target)==117 and [g["index"] for g in a]==second
            and len(a)==len(r)==53 and sum(g["terms"] for g in a)==1678886
            and sum(g["histograms"] for g in r)==314696
            and sum(c["nodes"] for g in r for c in g["geometry"])==135588,
            "Remaining level-two five-spoke tables")
    for x,y in zip(a,r,strict=True):
        i=x["index"]
        t=x["all_currents"]
        u=x["header"]
        require(i==y["index"] and x["cotrees"]==y["cotrees"]==121
                and x["bare"]==y["bare"]==[k[i]["channels"][j] for j in ("0","3","5","7")]
                and [p["prime"] for p in y["geometry"]]==u["primes"] and prod(u["primes"])>2*int(u["bound"])
                and len(t)==16 and all(len(row)==3 and all(len(z)==4 and all(map(Fraction,z[:3])) and z[3]=="0"
                    for z in row) for row in t) and x["report"]["histograms"]==y["histograms"]
                and sha256(json.dumps(t).encode()).hexdigest()==y["current_sha256"],
                "Original W5 current comparison at "+str(i))
        for j in range(3):
            for c in range(4):
                flow=[Fraction(0) for _ in k[i]["full_balanced_sources"]]
                for (start,end),row in zip(k[i]["original_edges"],t,strict=True):
                    flow[start]+=Fraction(row[j][c])
                    flow[end]-=Fraction(row[j][c])
                require(flow==[s[j]*Fraction(x["bare"][c]) for s in k[i]["full_balanced_sources"]],
                        "Signed historical conservation at "+str(i))
    return [h,b/"wheel_r25.json",REV/(v+"twistor-r25.md")]


def verify_wilson_all_jets():
    b=ROOT/"explore/line-defects/4d-cs-crossing/chambers/arbitrary-poles"
    n="2026-12-13-wilson-pole-jets"
    x,y=read(b/"jets.json"),read(REV/(n+".json"))
    require(x["gaussian_checks"]==3480 and x["counts"]==[4,16,4,32,16,23,7]
        and y["laplacian_pairs"]==7788 and len(x["rows"])==len(y["signs"])==102
        and [(row[0],row[2],row[3]) for row in x["rows"]]==[tuple(z[:3]) for z in y["signs"]],
        "Independent Wilson pairs through every derivative order")
    return [a/(s+e) for a,s in ((b,"jets"),(REV,n)) for e in (".md",".py",".json")]


def verify_repeat_chords():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,y,z=read(b/"repeat.json"),read(b/"mass1095.json"),read(REV/"2026-12-13-repeat.json")
    require(len(x["edges"])==18 and len(set(x["primes"]))==8 and x["relations"]==[[4,3,1],[5,2,1]]
        and [(x[i]["grid"],len(x[i]["coefficients"]),len(x[i]["controls"])) for i in ("1333","1783")]
             ==[(201600,7,3),(151200,5,3)]
        and [(r["final_positive"],r["final_negative"]) for j in ("1","2") for r in y[j]]
             ==[(133342,3335879),(74180,2215879),(164010,2852342),(51286,2276993)]
        and [r["motion"]for r in z["checks"]]==[1,2]
        and all([str(Fraction(t["coefficients"][0])+j*j*Fraction(t["coefficients"][1]))for j in (9,18)]
                ==t["averages"] for t in z["checks"]),
            "Two motions on class 1095 and original eighteen-length checks")
    return [b/(s+e) for s in ("repeat","mass1095") for e in (".py",".cpp",".md",".json")]+[
        REV/("2026-12-13-repeat"+e)for e in (".md",".py",".json")]


def verify_wilson_derivative_families():
    b=ROOT/"explore/line-defects/4d-cs-crossing/chambers"
    r="2026-12-13-wilson-"
    x,y=read(b/"pair_density.json"),read(REV/(r+"density.json"))
    require(x["gcd"]==y["gcd"]=="c**2" and x["taylor_tests"]==75 and y["entries"]==20
        and len(y["determinants"])==2 and y["witness"]==31,
        "Integrated two-vertex density and angular determinants")
    s,t=read(b/"arbitrary-poles/shift.json"),read(REV/(r+"shift.json"))
    require(len(s["rows"])==102 and s["support_checks"]==84 and len(s["finite_ranks"])==2
        and len(t["tests"])==4 and len(t["strict"])==19 and len(t["first"])==len(t["second"])==45
        and t["union"]==63 and all(sum(col.values())==102 for i,j,col in s["counts"]),
        "Wilson derivative recurrences on full and restricted grids")
    return [p/(n+e) for p,n in ((b,"pair_density"),(b/"arbitrary-poles","shift"),
        (REV,r+"shift"),(REV,r+"density")) for e in (".md",".py",".json")]


def verify_marked_link_integrations():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    a=read(b/"link_star.json")
    require([(k,len(a[k]),sum(t[-1]>0 for t in a[k]),sum(t[-1]<0 for t in a[k]))
        for k in ("2","4","6")]==[("2",1,0,1),("4",8,8,0),("6",87,13,74)],
        "Integrals over all spokes with up to two interior neighbours")
    return [b/("link_star"+e)for e in (".md",".py",".json")]


def verify_terminal_periods():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x=read(b/"terminal31.json")
    require(len(x["jacobian_checks"])==9 and x["bare"]["one_log2_pi2"]==
            ["4541/217728000","0","377/594542592"]
            and x["S2"]["one_log2_pi2"]==["3657837869143/883562878598400000","0","1196487283/8161880702976000"],
            "Two completely integrated periods per marked terminal disk")
    return [b/("terminal31"+e)for e in (".md",".py",".json")]+[
        REV/("2026-12-13-terminal31"+e)for e in (".md",".py")]


def verify_ordered_systems():
    b=ROOT/"explore/line-defects/4d-cs-crossing/chambers"
    a=read(b/"joint.json")
    require([(a[n]["rows"],a[n]["incidence_comparisons"],a[n]["ranks"]) for n in
        ("ward 2","ward 3","ward 4","crossing 3","crossing 4")]==[
            (2,32,{"2":2}),(14,920,{"2":12,"3":2}),(102,28276,{"2":74,"3":26,"4":2}),
            (1,16,{"2":1}),(8,480,{"2":6,"3":2})] and a["chain_shifts"]==175
            and all(m-k-1==r for e,m,k,r,h,u in a["mixed_or_direct"])
            and [v[-2] for v in a["mixed_or_direct"]]==[32,256,8,2],
            "Joint ordered systems, endpoint rank and exact shifts")
    return [b/("joint"+e) for e in (".py",".md",".json")]+[REV/"2026-12-13-wilson-joint.md"]


def verify_complete_five_spokes():
    from hashlib import sha256
    from math import prod
    b=ROOT/"explore/circuit-general/twistor-completion/first"
    v="2026-12-13-"
    a=read(b/"wheel_r35.json")
    k=read(b.parent/"kernels.json")
    five=[g for g in k if g["core"]=="W5"]
    target=[g["index"] for g in five if any(map(Fraction,g["channels"].values()))]
    third=[i for i in target if k[i]["classification"]=="R3" and i not in (435,442,454,484)]
    h=REV/(v+"twistor-r35-rest.jsonl")
    r=[json.loads(z) for z in h.read_text().splitlines()]
    require(len(five)==120 and len(target)==117 and [g["index"] for g in a]==third
            and len(a)==len(r)==57 and sum(g["terms"] for g in a)==3500803
            and sum(g["histograms"] for g in r)==344367
            and sum(c["nodes"] for g in r for c in g["geometry"])==136602,
            "Remaining level-three five-spoke tables")
    for x,y in zip(a,r,strict=True):
        i=x["index"]
        t=x["all_currents"]
        u=x["header"]
        require(i==y["index"] and x["cotrees"]==y["cotrees"]==121
                and x["bare"]==y["bare"]==[k[i]["channels"][j] for j in ("0","3","5","7")]
                and [p["prime"] for p in y["geometry"]]==u["primes"] and prod(u["primes"])>2*int(u["bound"])
                and len(t)==16 and all(len(row)==3 and all(len(z)==4 and all(map(Fraction,z))
                    for z in row) for row in t) and x["report"]["histograms"]==y["histograms"]
                and sha256(json.dumps(t).encode()).hexdigest()==y["current_sha256"],
                "Original W5 current comparison at "+str(i))
        for j in range(3):
            for c in range(4):
                flow=[Fraction(0) for _ in k[i]["full_balanced_sources"]]
                for (start,end),row in zip(k[i]["original_edges"],t,strict=True):
                    flow[start]+=Fraction(row[j][c])
                    flow[end]-=Fraction(row[j][c])
                require(flow==[s[j]*Fraction(x["bare"][c]) for s in k[i]["full_balanced_sources"]],
                        "Signed historical conservation at "+str(i))
    f=read(b/"five_spokes.json")
    w,g,l=[read(REV/(v+n+".json")) for n in ("w5-support","w5-real","w5-five")]
    require([z[0] for z in f["records"]]==target and all(z[2] for z in f["records"])
            and f["trace"][-1]==[554,542,1] and f["six"]==[3,4,6,7,14,15]
            and {str(j["index"]):j["count"] for j in g["lines"]}=={i:len(vv) for i,vv in f["cuts"].items()}
            and sum(len(vv) for vv in f["cuts"].values())==542 and len(f["four"])==8
            and [t for t,j in f["four"] if j is None]==[[2,3,4,14]]
            and l["tests"]=={"local":66,"span":51} and l["projective"]==110450,
            "Historical W5 four to six edge selection certificates")
    require(w["zero"]==[487,535,553] and [w[n]["count"] for n in ("first","eight","nine")]==[1,1,312]
            and sum(row["positive"]+row["negative"] for row in w["totals"].values())==5616
            and len(w["sextic"])==len(w["legendre"])==16,
            "Historical W5 signed measurements and positive-length padding")
    return [h,b/"wheel_r35.json",REV/(v+"twistor-r35-rest.md")]+[
        p/(n+e) for p,n in ((b,"five_spokes"),(REV,v+"w5-support"),(REV,v+"w5-real"))
        for e in (".md",".json",".py")]+[REV/(v+"w5-five"+e) for e in (".py",".json")]


def verify_dipole_111_112():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    v="2026-12-13-z5-"
    a=[read(b/f"current_{i}.json") for i in (111,112)]
    require([(k["index"],len(k["currents"]),k["rank"],k["checks"]["row_rank"],len(k["integrals"]),
              sum(t["scalar_terms"] for t in k["integrals"]),k["checks"]["signs"].count(1)) for k in a]
            ==[(111,16,40,5,7,1153818,26),(112,16,33,4,14,1359159,17)],
            "All original readings on bulk graphs 111 and 112")
    p,q=[read(b/f"z5_{i}.json") for i in (111,112)]
    r,s=[read(REV/f"{v}{i}.json") for i in (111,112)]
    require(len(p["profiles"])==len(r["supports"]["profiles"])==5
            and len(p["polynomials"])==r["supports"]["fields"]==35
            and len(r["first"]["planes"])==7 and len(s["primary"]["planes"])==14
            and len(s["square"]["planes"])==len(q["rows"])==3
            and s["geometry"]["supports"]==151 and q["exceptional"]=="1572727/1133462"
            and s["geometry"]["transverse"]==q["transverse"] and s["geometry"]["basis"]!=q["basis"]
            and Fraction(s["geometry"]["determinant"]) and Fraction(q["low_determinant"]),
            "Galois fields on 111 and actual quadratic obstruction on 112")
    return [b/"z5_end.py",b/"z5_blocked.py",b/"current_111.json",b/"current_112.json"]+[
        a/(n+str(i)+e) for a,n in ((b,"z5_"),(REV,v)) for i in (111,112) for e in (".md",".py",".json")]


def verify_one_matrix():
    b=ROOT/"explore/circuit-general/twistor-completion/first"
    q=read(b/"universal_norm.json")
    r=read(REV/"2026-12-13-norm.json")
    a=read(b.parent/"kernels.json")
    require(q["counts"]==r["counts"]==[109,196,167,61]
            and sorted(x["index"] for x in q["tests"])==[x["index"] for x in a if any(map(Fraction,x["channels"].values()))]
            and len(q["support"])==10 and len(q["matrix"])==8 and all(len(row)==10 for row in q["matrix"])
            and all(all(x["generic"]) for x in q["tests"])
            and len(r["pencils"])==61 and r["geometry"]["curves"]==848
            and r["fields"]["rank"]==sum(x[1] for x in r["operators"])==652
            and r["geometry"]["degrees"]==3388983,
            "Nested linear combinations on all nonzero historical charts")
    return [p/(n+e) for p,n in ((b,"universal_norm"),(REV,"2026-12-13-norm"))
            for e in (".py",".md",".json")]


def verify_signed_orders():
    b=ROOT/"explore/circuit-general/source-support"
    q=read(b/"signed_orders.json")
    r=read(REV/"2026-12-13-signed-orders.json")
    require([(u["case"],u["weight"],len(u["mixed"]),u["trees"]) for u in q]
            ==[(4,7,2,225),(14,9,2,385),(15,9,3,400),(32,9,5,671),(42,9,4,605)],
            "Six-loop Euler reductions and star weight bounds")
    for u,v in zip(q,r,strict=True):
        require((u["case"],u["weight"],u["trees"])==(v["case"],v["weight"],v["trees"])
                and sum(t["compatible"] for t in u["steps"])==v["compatible"]
                and sum(t["divisors"] for t in u["steps"])==v["divisors"]
                and [[j,sum(x*8**k for k,x in enumerate(reversed(s))),
                      sorted(c for w,c,h in u["steps"][j]["scales"] if w==s)]
                      for j,s in u["mixed"]]==v["mixed"],"Two nonzero letters on one scale")
    return [b/"orders.py"]+[p/(n+e) for p,n in
        ((b,"signed_orders"),(REV,"2026-12-13-signed-orders")) for e in (".md",".py",".json")]


def verify_order_four_jets():
    b=ROOT/"explore/line-defects/4d-cs-crossing/chambers"
    v="2026-12-13-"
    a,t=[read(b/(s+"_jets.json")) for s in ("ring","path")]
    r,p=[read(REV/(v+s+"-jets.json")) for s in ("ring","path")]
    require((a["grounded_currents"],a["product_tests"])==(240,81)
            and [(a[s]["checks"],a[s]["determinant"],r[s]["matched"]) for s in ("adjacent","alternating")]
             ==[(70,"3061/172800",16),(70,"329/552960",16)],
            "Ordered ring moments and endpoint sign conventions")
    require(len(t["adjacent"]["terminal_factors"])==7 and len(t["opposite"]["terminal_factors"])==5
            and t["mixed"]["jet_tuples"]==210 and t["mixed"]["triangle_terms"]==28
            and p["trees"]["path"][0]==24 and p["trees"]["mixed"][0]==16
            and len(p["poles"])==2,"Paths and mixed exchanges at right angles")
    return [REV/(v+"odd-sums.md")]+[d/(n+e) for s in ("ring","path")
            for d,n in ((b,s+"_jets"),(REV,v+s+"-jets")) for e in (".md",".py",".json")]


def verify_original_labels():
    b=ROOT/"explore/circuit-general/twistor-completion/first"
    v="2026-12-13-raw-seven"
    q,f=read(b/"raw_seven.json"),read(b/"edge_fields.json")
    r,h=read(REV/(v+".json")),read(REV/(v+"-enumerate.json"))
    t=q["lower"]
    require(len(t["pencils"])==126 and len(r["quotients"])==204
            and sum(u["count"] for u in t["pencils"])==1695
            and [(u["selection"],u["real"]) for u in t["last"]]==[(u[0],u[4]) for u in r["last"]]
            and len(t["last"])==5 and all(u["real"] for u in t["pencils"]+t["last"]),
            "Exclusion of all six original labels over the reals")
    require(q["upper"]["sets"]==h["complex"] and len(h["complex"])==228 and len(h["real"])==237
            and [[len(h["with_bare"][j][k]) for k in ("real","algebraic")] for j in "567"]
                ==[[0,0],[3,3],[277,271]] and h["available"]==533,
            "Seven-edge historical classification with and without supplied bare values")
    require([(j["fields"],j["covered"],j["real"],j["total"]) for j in f["results"]]==
            [(125,435,430,832),(18,515,54,180),(52,481,182,520)]
            and h["joint"]["count"]==h["joint"]["rank"]==455
            and h["joint"]["degrees"]=={"4":27,"6":359,"10":69},
            "Least exceptional field degrees and independent discriminant characters")
    return [REV/(v+"-enumerate.cpp"),REV/"2026-12-13-raw-fields.py"]+[p/(n+e) for p,n in
        ((b,"raw_seven"),(b,"edge_fields"),(REV,v),(REV,v+"-enumerate")) for e in (".md",".py",".json")]


def verify_signed1095():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    a=read(b/"signed1095.json")
    for d,hi,lo,n,r in [("1333",[3958,1417],[7265,1251],[161699,57487],3141),
                        ("1783",[10039,1412],[11814,2617],[149725,58356],2980)]:
        v=a[d]["bounds"]
        require(a[d]["units"]=="1e-13" and [z["positive_upper"] for z in v]==hi
                and [z["negative_magnitude_lower"] for z in v]==lo and [z["groups"] for z in v]==n
                and sum(lo)-sum(hi)==a[d]["strict_margin"]==r,"Full strict signed integral on "+d)
    return [b/("signed1095"+e) for e in (".md",".py",".json")]+[b/("trials1095"+e) for e in (".py",".cpp")]


def verify_terminal_blocks():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    keys=("terminal_moments","terminal_edge","elementary_four","inside_three")
    a,c,d,g=[read(b/(p+".json")) for p in keys]
    require(len(a["ordered_and_full"])==55 and len(a["hitting_moments"])==16
            and a["ordered_and_full"][0][2]==["4541/217728000","0","377/594542592"]
            and all(not Fraction(z[2][1]) for z in a["ordered_and_full"]),
            "All-polynomial terminal rule and cancellation of the logarithmic residue")
    require([len(c["outer_first"][n]) for n in ("13","31")]==[9,7] and c["negative_positive"]==[1,40]
            and all(all(map(Fraction,x)) for x in c["ratio_bare_S2"]) and d["disk"]==25
            and d["per_disk"]==[[15400595,67873525],[1401678,69116749]]
            and [t["bare"]+t["square"] for t in g["rows"]]==[
                [1896963,8381314,201231,4427054],[3576910,23795972,376225,12569155]]
            and sorted([n,l] for n,*w in g["placements"] for l in w)==sorted(c["outer_first"]["13"]),
            "Two terminal stars and all marks inside the octahedron, with the elementary sum")
    l=read(b/"terminal_central.json")
    require(l["terms"]==2961 and len(l["grids"])==6 and [z[0] for z in l["positive"]]==[15573,221100,1485654]
            and all(z[1]>0 for z in l["positive"]),"The remaining central terminal star")
    return [b/"terminal_central.cpp"]+[b/(n+e) for n in keys+("terminal_central",) for e in (".md",".py",".json")]


def verify_radial_insertion():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x=read(b/"radial_ratio.json")
    v=x["radial"]
    a=x["estimate"]
    require([v["parameters"],v["radial"]]==[60,120]
            and (v["lower_loss"][0]+1)*36<10**9
            and (v["upper_excess"][0]+1)*200<7*10**9,
            "Paired radial area comparison after deleting the marked vertex")
    require(a["insertion"]==[44415404,356046738] and a["offset"]==[-114863344,-113564879]
            and a["top"]==[-1324288135,1095859911]
            and -10**12<755*a["top"][0] and 912*a["top"][1]<10**12,
            "All 55 marked insertions and strict sixth-order leading rank bounds")
    return [b/("radial_ratio"+e) for e in (".md",".py",".json")]


def verify_factorial_lift():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x=read(b/"factorial.json")
    r={i:v for g in x.values() for i,v in g.items()}
    require(len(x)==39 and len(r)==sum(map(len,x.values()))==97
            and sum(d["nodes"] for d in r.values())==10291
            and sum(d["value"]>0 for d in r.values())==26
            and sum(d["value"]<0 for d in r.values())==71
            and r["1095"]==dict(nodes=240,determinant=2465,value=23762060680),
            "Integrated spoke columns at unit grounded lengths on all supported disks")
    return [b/("factorial"+e) for e in (".md",".py",".json")]


def verify_complete_direction_lists():
    b=ROOT/"explore/circuit-general/twistor-completion/first"
    p="2026-12-13-"
    x=read(b/"paired_directions.json")
    y,z,w=[read(REV/(p+k+".json")) for k in ("paired-directions","nine-fields-424","cycle-all")]
    require(x["graphs"]==sum(y["rows"].values())==z["checked"]==w["graphs"]==424
            and len(x["pairs"])==15 and x["fields"]==2868
            and [len(x["triples"][v]) for v in ("with_Q","with_C","alone_Q","alone_C")]==[456,49,430,44]
            and y["private_min_bits"]==275, "Paired first readings over all three levels")
    require(set(range(1,28))-set(z["real_failures"])=={24,26}
            and w["discriminants"]==74426 and w["top"]==12097 and w["failures"]==28,
            "All direction lists on the 27 cuts and complete cycle-field independence")
    return [a/(n+e) for a,n in ((b,"paired_directions"),(REV,p+"paired-directions"),
            (REV,p+"nine-fields-424"),(REV,p+"cycle-all")) for e in (".md",".json",".py")
            if n!=p+"cycle-all" or e!=".py"]+[REV/(p+"cycle-fields.py")]


def verify_terminal_pair():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x=read(b/"terminal_pair.json")
    require(x["curves"] and x["samples"]==31
            and [(x[k]["terms"],x[k]["moments"],x[k]["floor50"]) for k in ("bare","S2")]==[
                (2221,21,31537759468771116769528068220794081224050331485),
                (180416,50,5996348816551879411921697399836218885419548985)],
            "Two-parameter reduction and exact seven-fold slices at the terminal star")
    return [b/("terminal_pair"+e) for e in (".md",".py",".json")]


def verify_twistor_auxiliary_overlap():
    b=ROOT/"explore/twistor-type-i/twistor/auxiliary"
    v="2026-12-13-auxiliary"
    x=read(b/"overlap.json")
    y=read(REV/(v+".json"))
    t=y["defect"]
    require(x["jets"]==30 and x["box_coefficients"]==2700
            and x["nonzero_terms"]==[62,86,86] and x["jacobian"]=="z**(-4)"
            and x["principal_rows"]==[1,1,0,0,0,0,0,0,0]
            and y["box_per_N"]==[["0","0","0"],["-1/4","0","0"],["0","0","0"]]
            and t["general_point_entries"]==27 and t["normalization"]=="N/4"
            and t["monomial_counts"]=={"2":4,"3":18,"4":36}
            and t["axis"]==[0,0,0,-1,1,0] and x["wave"]=="s**4 - s**3"
            and sum(c*2**j for j,c in enumerate(t["axis"]))==8,
            "Mixed twistor obstruction for unrestricted fields and scalar transition")
    return [b/"README.md",b/"overlap.py",b/"overlap.json"]+[
        REV/(v+e) for e in (".md",".py",".json")]


def verify_path_taylor():
    b=ROOT/"explore/line-defects/4d-cs-crossing/chambers"
    v="2026-12-13-"
    x=read(b/"path_taylor.json")
    y=read(b/"double_angle.json")
    r=read(REV/(v+"path-taylor.json"))
    s=read(REV/(v+"odd-path.json"))
    require(x["mixed"]==dict(principal_minor_norms=12,quadratic_blocks=3)
            and y["split"]["residue_pairs"]==171 and y["letters"]["b_letters"]==13
            and y["plane"]==dict(binomial_orders=13,transfer_matrices=2)
            and len(r["wedges"])==12 and sum(a[2] for a in r["mixed"])==648
            and set(s)=={"ordinary","extra"},
            "All angular Taylor coefficients on individual fourth-order chambers")
    return [a/(n+e) for a,n in ((b,"path_taylor"),(b,"double_angle"),
           (REV,v+"path-taylor"),(REV,v+"odd-path")) for e in (".md",".py",".json")]


def verify_nonincident_triangles():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    v="2026-12-13-z5-nonincident"
    a=read(b/"v7_triangles.json")
    r=read(REV/(v+".json"))
    ids=[178,179,180]
    require((a["tested"],a["supports"],a["modulus"])==(136,95,2142455439188587)
            and [y["index"] for y in a["certificates"]]==[69,70,71,73,74,75]+ids
            and len(r["joint"]["mixtures"]["profiles"])==9,
            "Complete incident and opposite nine-graph comparison")
    for i,j,n,p in zip(ids,r["replays"],(1203123,1107369,1345015),(15,29,20),strict=True):
        q=read(b/f"current_{i}.json")
        require(q["index"]==j["chart"]["index"]==i and len(q["currents"])==16
                and len(q["integrals"])==len(j["planes"])==14 and j["chart"]["solves"]==2600
                and q["rank"]==33 and q["checks"]["row_rank"]==j["tensor"]["rank"]==4
                and sum(h["scalar_terms"] for h in q["integrals"])==n
                and q["checks"]["signs"].count(1)==j["tensor"]["signs"][0]==p,
                "Nonincident first readings "+str(i))
    return [b/f"current_{i}.json" for i in ids]+[b/"z5_first.py"]+[
        p/(n+e) for p,n in ((b,"v7_triangles"),(REV,v)) for e in (".py",".md",".json")]


def verify_regular_flux_extension():
    b=ROOT/"explore/twisted-holography-N4/symmetry"
    p="2026-12-13-flux-extension"
    x,y=read(b/"extension.json"),read(REV/(p+".json"))
    t=x["before_reduction"]
    require(x["projective"]==64 and len(t)==9 and sum(n for n,c in t.values())==576
            and sum(c for n,c in t.values())==264 and t["1,1"]==[225,84] and t["3,3"]==[9,0],
            "Two-flux extension and projective splitting")
    require(y["ordered_permutation_signs"]==[1,-1,-1,1,1,-1]
            and y["repeated_contractions_checked"]==4 and y["repeated_indices"]==3
            and y["witness_divergence_coefficient"]=="-1/2" and y["outer_bracket_scalar"]=="1/2",
            "Independent two-flux contraction and noncentral iterated bracket")
    return [b/"REPORT.txt"]+[a/(n+e) for a,n in ((b,"extension"),(REV,p))
                              for e in (".md",".py",".json")]


def verify_commuting_currents():
    b=ROOT/"explore/twisted-holography-N4/symmetry"
    x=read(b/"current-extension.json")
    require(x==dict(matrix_momentum=36,chiral=846),
            "Commuting current action on generating forms and factorial states")
    return [b/("current-extension"+e) for e in (".md",".py",".json")]


def verify_riesz_mesh():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x=read(b/"riesz_mesh.json")
    s=x["steps"]
    require(x["key"]==643369123451019 and x["tree"]==503364368618283
            and [a["vertex"] for a in s]==[5,1,2,0,6]
            and min(Fraction(a["minimum_slack"]) for a in s)==Fraction(280573,2**24)
            and all(sum(a["quanta"])==2**24*Fraction(a["excess"]) and min(a["quanta"])>0 for a in s),
            "Successive positive dyadic Riesz splits")
    require(x["scale"]==10**42 and x["lower"]==2493918408357177383023510
            and x["upper"]==1653438566898338929527255501,
            "Sixth-order monomial between the Dirichlet floor and the star bound")
    return [b/("riesz_mesh"+e) for e in (".md",".py",".json")]


def verify_two_terminal_horn_forms():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x=read(b/"terminal_beta.json")
    require(x["tests"]==70 and len(x)==3
            and all(x[k]["raw"]["terms"]==182106 and x[k]["square"]["terms"]==626520
                    and all(len(x[k][a])==2 and all(Fraction(t)>0 for t in x[k][a])
                            for a in ("bare","S2")) for k in ("q_less_t","t_less_q")),
            "Two hypergeometric descriptions on disks 22, 37 and 49")
    return [b/("terminal_beta"+e) for e in (".md",".py",".json")]


def verify_integrated_charges():
    b=ROOT/"explore/twisted-holography-N4/symmetry"
    v="2026-12-13-integrated"
    x,y=read(b/"integrated.json"),read(REV/(v+".json"))
    require(x["variational"]=={"2":[104,86],"3":[200,175]}
            and x["compositions"]==[[2,2,104,35],[2,3,104,44],[3,3,200,104]]
            and y==dict(coefficients=17775,derivatives=36000,determinant="1",per_ghost_degree=15),
            "Integrated single gravitons and the relative central charge at every finite rank")
    return [p/(n+e) for p,n in ((b,"integrated"),(REV,v)) for e in (".md",".py",".json")]


def verify_affine_all():
    b=ROOT/"explore/twistor-type-i/twistor/auxiliary"
    x=read(b/"transport.json")
    y=read(b/"generating.json")
    require(sorted(x)==["2","3","4","5"]
            and all(r[0]["parity_dims"]==r[0]["parity_ranks"]==[1,0] for r in x.values())
            and [x[str(i)][1]["parity_ranks"] for i in range(2,6)]==[[4,4],[5,6],[5,6],[5,6]]
            and [x[str(i)][2]["dimension"] for i in range(2,6)]==[17,51,70,72],
            "Regular mixed disk ranks and the unique odd ambiguity")
    require([(y[k]["terms"],y[k]["l1"]) for k in ("scalar","closed","opened","overlap")]
            ==[(110,536),(184,384),(322,556),(416,900)],
            "Unrestricted mixed translation, both trees and scalar variation")
    return [b/(n+e) for n in ("generating","transport") for e in (".py",".md",".json")]+[REV/"2026-12-14-affine.md"]


def verify_cartan_ball():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    y=read(b/"beta_mesh.json")
    c=y["control"]
    require([p["profiles"] for p in y["profiles"]]==[882,860,818]
            and [p["minimum_floor"][0] for p in y["profiles"]]==[203578746,195833333,188349370]
            and c["key"]==643369123451019 and c["scale"]==10**42
            and c["beta"]==5923292572925577207528172>c["dirichlet"],
            "All beta constant comparisons and physical control")
    x=read(b/"ball_horn.json")
    z=read(REV/"2026-12-13-ball-horn.json")
    require(len(set(r[0] for r in x["rows"]))==x["total"]==z["census"]==1293
            and x["counts"]==[[67,17],[68,85],[69,47],[70,329],[71,487],[72,192],[73,120],[74,16]]
            and sum(12*2**a[2] for a in x["rows"])==x["horn_sums"]==2034432
            and z["binary_moments"]==20688 and z["charged_tests"]==2586
            and sum(12*n*2**k for h,k,n in z["profiles"])==z["series"]==796704
            and max(h for h,k,n in z["profiles"])==60,"Ball and Wick formulas over the shifted census")
    return [p/(n+e) for p,n in ((b,"ball_horn"),(b,"beta_mesh"),(REV,"2026-12-13-ball-horn"))
            for e in (".md",".py",".json")]


def verify_finite_wilson():
    b=ROOT/"explore/line-defects/4d-cs-crossing/chambers"
    v="2026-12-13-finite-wilson"
    x,y,z=[read(b/(n+".json")) for n in ("path_angle","mixed_angle","mixed_individual")]
    r=read(REV/(v+".json"))
    require(x["boundary"]["opposite_pairs"]==66 and x["long_faces"]==3
            and x["arc"]["differences"]==[3,10,3,10] and x["series_orders"]==24
            and y["half_plane"]["pole_orders"]==19 and y["elliptic"]["moving_letters"]==4
            and z["radicals"]==7 and z["raw_moments"]==273 and sum(z["rational_pairs"])==34,
            "Finite-angle individual Gaussian faces")
    require(r["path_faces_quadratics"]==[3,3] and r["conic_values"]==16
            and r["connection_subsets_rows_max_block"]==[[127,897,8]]*3
            and z["periods"]==dict(derivative_rows=2691,largest_parity_block=8,matrices=381,max_genus=4),
            "Three independent angular connection checks")
    return [p/(n+e) for p,n in ((b,"path_angle"),(b,"mixed_angle"),(b,"mixed_individual"),(REV,v))
            for e in (".md",".py",".json")]


def verify_chain_radial():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    x=read(b/"current_116.json")
    a=read(b/"radial_116.json")["orbit"]
    y=read(REV/"2026-12-13-z5-radial.json")["geometry"]
    require(x["index"]==116 and len(x["currents"])==16 and x["checks"]["signs"].count(1)==18
            and sum(r["scalar_terms"] for r in x["integrals"])==1840445
            and a["degree"]==10 and a["real"]==y["real"]==4 and a["profiles"]==y["factors"]
            and a["ranks"]==[4,7,8,9] and y["minor"]["determinant"]==808,
            "Radial derivative at the split edge on 116")
    s=read(b/"chain_boundary.json")
    z=read(REV/"2026-12-13-chain-square.json")
    require(s["index"]==112 and s["edge"]==8 and s["source"]==[10,11]
            and s["square"]==z["square"]=={"1":"-21382154941033/29285210550435840000",
                "z3":"-232557108163/118632218664960000","z5":"19617989/6590678814720"},
            "Exterior dipole and deleted chain on 112")
    return [b/"current_116.json"]+[p/(n+e)
            for p,n in ((b,"chain_boundary"),(b,"radial_116"),(REV,"2026-12-13-z5-radial"),(REV,"2026-12-13-chain-square"))
            for e in (".md",".py",".json")]


def verify_sphere6():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    v="2026-12-14-sphere"
    s,r=read(b/"sphere.json"),read(REV/(v+".json"))
    require(s["beta_checks"]==1462 and s["triangle_factors"]==["4"]*13
            and r["angular_factor"]==4 and r["cases"]==201
            and sum(n for k,p,n in s["profiles"])==sum(r["counts"].values())==1293
            and max(k for k,p,n in s["profiles"])==47
            and max(p for k,p,n in s["profiles"])==24
            and s["common_series"]==r["total"]==208851173376,"Stereographic gauge and triangle normalization")
    return [p/(n+e) for p,n in ((b,"sphere"),(REV,v)) for e in (".md",".py",".json")]


def verify_first_scalar():
    a=ROOT/"explore/physics/anomalies/ks-exchange"
    b=ROOT/"explore/twistor-type-i/twistor/auxiliary"
    y=read(a/"first_scalar.json")
    x=read(b/"representative.json")
    require([y["mixed"][k]["count"] for k in ("scalar","closed","sphere","open","box")]
            ==[1314,966,2466,1284,1422]
            and [y["pure"][k]["count"] for k in ("scalar","trees","total_derivative")]==[6624,9720,8064]
            and x==dict(raw_disk=20,twice_disk=36,shift_disk=8,twice_sphere=108),
            "First-order corrections on all scalar jets and both chart representatives")
    return [p/(n+e) for p,n in ((a,"first_scalar"),(b,"representative")) for e in (".md",".py",".json")]


def verify_three_end_squares():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    v="2026-12-13-z5-"
    a=read(b/"z5_end_square.json")
    s=read(b/"inert.json")
    r=read(REV/(v+"end.json"))
    z=read(REV/(v+"inert.json"))
    ids=[156,157,149]
    require([u["index"] for u in a["cases"]]==[t["index"] for t in r]==ids
            and [t["real"] for t in a["cases"]]==[t["rank"]["real"] for t in r]==[4,4,2]
            and [u["integral"]["scalar_terms"] for u in a["records"]]==[147081,230405,359946]
            and len(set(a["sign_primes"]))==10 and all(t["degree"]==10 for t in a["cases"]),
            "Three distinct degree-ten orbits and their quadratic witnesses")
    for i,n,p,t in zip(ids,(900701,1690524,2138396),(32,32,30),r,strict=True):
        q=read(b/f"current_{i}.json")
        require(q["index"]==i and len(q["currents"])==16
                and sum(h["scalar_terms"] for h in q["integrals"])==n and q["checks"]["signs"].count(1)==p
                and t["first"]["chart"]["solves"]==10400 and t["square"]["chart"]["solves"]==31850,
                "Direct square and first tensor "+str(i))
    require(len(s["weights"])==8 and all(len(row)==16 for row in s["weights"])
            and {d["index"] for d in s["graphs"]}=={d["index"] for d in z}=={76,90,95,96,127,144,149,156,157},
            "One mixing matrix on all nine orbits")
    return [b/f"current_{i}.json" for i in ids]+[b/"z5_end.md",b/"z5_end_square.py",b/"z5_end_square.json"]+[
       p/(n+e) for p,n in ((b,"inert"),(REV,v+"end"),(REV,v+"inert")) for e in (".md",".py",".json")]


def verify_slope6():
    b=ROOT/"explore/five-d-cs-costello/order-six/planar/triangle"
    x=read(b/"angular_affine.json")
    r=[x[k] for k in ("elementary","inside_3","inside_4_or_5")]
    require([a["ratio_10000"] for a in r]==[[1756,2327],[1693,3218],[1650,3311]]
            and [sum(a[k] for a in r+[r[-1]]) for k in ("lower_1of12","upper_207of200")]
            ==x["corrections_per_copy"]==[4591778,-31554901],"Affine moment comparison")
    p=read(b/"area_powers.json")
    require(p["tilt_tests"]==1440 and p["chain4"]==["8/49","4/7"]
            and p["insertion"]==[59366520,254062697] and p["offset"]==[-114438411,-113627176]
            and p["D6_minus_T6"]==[-1025414,3841991],"Chain envelopes and correlated sum")
    return [b/(n+e) for n in ("angular_affine","area_powers") for e in (".md",".py",".json")]


def verify_forward_heat():
    b=ROOT/"explore/twistor-type-i/twistor/heat"
    f,m=read(b/"forward.json"),read(b/"modes.json")
    require(m["curvature"]==-72 and m["color"]==dict(open_trace=2,closed_pair=4)
            and len(m["tests"])==9 and m["tests"][0]["closed"]=="1/1537624704000"
            and f["pairs"]==729 and f["counts"]==[12,156,171354]
            and f["controls"][0]["closed"]==[96,1,"-1/192203088000"]
            and f["controls"][4]==dict(indices=[1,1,1],open=[220,1,"1/16847081170920000"],
                                          closed=[336,3,"-1/1122500922257288574000"]),
            "Two global kernels and the forward scalar families on the compactification")
    return [b/"README.md", REV/"2026-12-14-heat.md"]+[b/(n+e) for n in ("forward","modes") for e in (".md",".py",".json")]


def verify_paired87():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    v="2026-12-13-z5-87"
    a=read(b/"z5_87.json")
    r=read(REV/(v+".json"))
    x=read(b/"current_87.json")
    require(x["index"]==a["index"]==87 and len(x["currents"])==16
            and x["checks"]["signs"].count(1)==33
            and sum(d["scalar_terms"] for d in x["integrals"])==1559863
            and a["counts"]==[[1559863,110059],[845527,27135]]
            and a["ratio"]=="1676/241815" and a["exceptional"]=="638027/486406"
            and a["contrast"]=="133988749/2503852556200395079680000"
            and [r[k]["chart"]["solves"] for k in ("primary","square")]==[10400,31850]
            and r["geometry"]["supports"]==161,"First and direct square at 87 and comparison to 112")
    return [b/"current_87.json"]+[p/(n+e) for p,n in ((b,"z5_87"),(REV,v)) for e in (".md",".py",".json")]


def verify_open_spectrum():
    b=ROOT/"explore/twistor-type-i/twistor/heat"
    x=read(b/"spectrum.json")
    require(x["small_open"]==[[0,1,0,8],[0,0,2,12],[2,0,0,12]]
            and x["compression"]==["1/30","0","0","0","0","-1/30"]
            and x["shifted_loop"][:2]==[[2,"-1/150"],[4,"1/270000"]]
            and Fraction(x["uniform"])<Fraction(1,100) and Fraction(x["bubble"])<Fraction(1,2**18),
            "Compactified heat spectra and open polygons")
    return [b/("spectrum"+e) for e in (".py",".md",".json")]+[b/"polygons.md",REV/"2026-12-14-bubble.md"]


def verify_ward_heat():
    b=ROOT/"explore/twistor-type-i/twistor/heat"
    u,v=read(b/"radial.json"),read(b/"ward_pair.json")
    p=read(REV/"2026-12-14-radial.json")
    q=read(REV/"2026-12-14-ward.json")
    require((u["branching"],u["integrated_band_checks"],u["jacobi_moments"])==(58,108,24)
            and [d["vanishing_sums"] for d in u["jets"]]==[[0]*7]*2
            and [j[:7] for j in p]==[["0"]*7]*2
            and [j[-1] for j in p]==["1/36","1/72"]
            and u["test"]["uncut"]==v[0]["W"]=="1/1260" and len(v)==36
            and v[-1]["W"]=="2/5901106728825" and sum(t["contractions"] for t in v)==22638
            and q["angular"][0][0]=="1/22680" and q["local"][0][0]=="-1/181440"
            and q["sum"][0][0]=="1/25920" and q["exact"]==["1/15120"]*2+["-1/15120"]*2,
            "Off-shell bubble, independent spectral and Ward checks")
    return [b/"radial_uv.md"]+[a/(n+e) for a,n in ((b,"radial"),(b,"ward_pair"),
            (REV,"2026-12-14-radial"),(REV,"2026-12-14-ward")) for e in (".md",".py",".json")]


def verify_curve_h():
    b=ROOT/"explore/line-defects/curve-chain"
    x,y,z,w=[read(b/(n+".json")) for n in ("replay","all_graphs","support","series")]
    r=read(REV/"2026-12-14-curve-chain.json")
    require(x["increment_covariances"]==726 and x["straight_jets"]==3696
            and x["signs"]["nonzero"]==345 and y["parallel"]["determinants"]==175
            and z["bridge"]["pole_orders"]==[4,3,2]
            and sum(w["bracketings_and_profiles"].values())==512
            and w["square_pairs"][0]==["-1/12","-1/3"]
            and len(r["integrated"])==25 and r["integrated"][-1]["ranks"]==[125,189,216,224,225],
            "Separated holomorphic curves, incidence support and exact derivative ranks")
    return [b/n for n in ("README.md","all-graphs.md","support.md","series.md")]+[
        b/(n+e) for n in ("replay","all_graphs","support","series") for e in (".json",".py")]+[
        REV/("2026-12-14-curve-chain"+e) for e in (".md",".py",".json")]


def verify_units_146_151():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    a=read(REV/"2026-12-13-z5-extension.json")
    d=read(b/"direct_means.json")
    x=read(b/"dipole_words.json")
    require(len(d)==10 and a["quintics"]==[[w["index"],11,21] for w in d]
            and all(w["ranks"]==[4,11,21,10] for w in d)
            and x["bound"]==100 and x["pairs"][1]["first_loss"]==[3],
            "Direct scalar tilts and ordered reading rank")
    for i,j,f,p in ((146,31,2406,19),(151,30,2344,113)):
        t=read(b/("current_%s.json"%i))
        u=read(b/("unit_%s.json"%i))
        q=next(w for w in a["graphs"] if w["index"]==i)
        require(len(t["currents"])==16 and t["checks"]["signs"].count(1)==j
                and u["forest"]["forests"]==f and u["forest"]["slot"]=="11"
                and u["rank"]["degree"]==10 and u["rank"]["real"]==q["rank"]["real"]==4
                and q["rank"]["prime"]==p and [p,[10]] in u["rank"]["profiles"]
                and q["first"]["chart"]["solves"]==10400,"Two independent first and square tests")
    return [b/n for n in ("current_146.json","current_151.json","z5_more.py","z5_one_unit.py")]+[
        b/(n+e) for n in ("unit_146","unit_151") for e in (".md",".json")]+[
        a/(n+e) for a,n in ((b,"direct_means"),(b,"dipole_words"),(REV,"2026-12-13-z5-extension")) for e in (".md",".py",".json")]


def verify_gauge_ward():
    b=ROOT/"explore/twistor-type-i/twistor/heat"
    x=read(b/"polygons_uv.json")
    y=read(b/"gauge_ward.json")
    z=read(REV/"2026-12-14-box-heat.json")
    require(x["frame"]==12 and x["exterior"]==[60,120,486,27]
            and x["box"]==dict(scaled_real="-1/24",scaled_top="-1/192")
            and x["density"]==dict(first_r2="-1/288",leading="1/48",second_r0="-1/72")
            and y["paths"]==[4,6,14,36,94,246,644,1686]
            and y["counts"]["cases"]==71 and y["weights"]["distributions"]==20475
            and y["triangle"]["dimensions"]==[756,63,12,1,0]
            and [z[t] for t in ("graded_entries","exterior_entries","marks","shifted_contractions",
                 "contributing_assignments","quartic_terms","open","closed","sum")]
                ==[576,108,96,6976,1600,406,"3/2","-3/2","0"],
            "Curved degree-zero master equation in the full gauge and scalar sector")
    return [b/"edges_uv.md",b/"marked_uv.md"]+[
        a/(n+e) for a,n in ((b,"polygons_uv"),(b,"gauge_ward"),(REV,"2026-12-14-box-heat")) for e in (".md",".py",".json")]


def verify_closed_leg():
    b=ROOT/"explore/twistor-type-i/twistor/heat"
    x,y=read(b/"marked_disk.json"),read(b/"one_eta.json")
    require(x["matrices"]==1188 and x["gaussian"]["ordered"]=="1/24"
            and x["gaussian"]["ordinary_forms"]=="-1/96"
            and (x["gaussian"]["with_vertex_and_divisor"]==y["triangle_times_pi_cubed_over_lambda"]
                =="-1/192")
            and y["primitive_times_pi_cubed_over_i_lambda"]=="1/768"
            and [y[t] for t in ("frames","jets","scalar_orders")]==[4,36,33]
            and y["contractions"]==[972,324] and y["symbols"]==[27,9],
            "Mixed curved contact and regular local primitive with a moving closed leg")
    return [b/(n+e) for n in ("one_eta","marked_disk") for e in (".md",".py",".json")]


def verify_disk_marks():
    b=ROOT/"explore/twistor-type-i/twistor/heat"
    x=read(b/"all_disks.json")
    require(x["mixed_moments"]==9 and x["four_disk_moments"]==81
            and x["bubble"]["marked"]=="17/1801800" and x["bubble"]["gradient"]=="17/10725"
            and sorted(x["three_disk_mean"].values())==sorted(["0"]*2+["1/45"]*4+["1/72"]*2),
            "All numbers of disk insertions around a marked open loop")
    return [b/("all_disks"+e) for e in (".md",".py",".json")]


def verify_mixed_ward():
    b=ROOT/"explore/twistor-type-i/twistor/heat"
    x=read(b/"mixed_ward.json")
    require([x[k]["terms"] for k in ("flat","curved","total")]==[54,432,378]
            and [w["terms"] for w in x["holomorphic"]]==[144,176,104]
            and [w["terms"] for w in x["metric"]]==[742,494]
            and x["total"]["l1"]==1728,"Two-disk and sphere corrections for arbitrary mixed inputs")
    return [b/("mixed_ward"+e) for e in (".md",".py",".json")]


def verify_signed_pentagon():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x,y,z=[read(b/(n+".json")) for n in ("pentagon","mass1196","signed1196")]
    from math import prod
    require(set(x["disks"])==set(z)=={"1151","1213"} and len(x["primes"])==9
            and prod(x["primes"])>2*int(x["bound"])
            and sum(r["angular_terms"] for g in y.values() for r in g)==12679017,
            "Two pentagon reconstructions and all angular transfer rows")
    for disk,bounds,margin in (("1151",[(28718,20718),(10370,4640)],13730),
                               ("1213",[(19216,14200),(5499,5913)],4602)):
        w=z[disk]
        require(w["units"]=="1e-13" and w["strict_margin"]==margin==sum(k-j for k,j in bounds)
                and [(a["negative_magnitude_lower"],a["positive_upper"]) for a in w["bounds"]]==bounds,
                "Strict integrated sign for "+disk)
    p=read(REV/"2026-12-13-pentagon.json")
    require([r["motion"] for r in p["checks"]]==[1,2]
            and p["checks"][0]["coefficients"][0]=="9554172314869234918532603841408/25",
            "Independent angular averages over the two pentagon motions")
    return [REV/("2026-12-13-pentagon"+e) for e in (".md",".py",".json")]+[b/"pentagon.cpp"]+[b/(n+e) for n in ("pentagon","mass1196","signed1196")
                             for e in (".md",".py",".json")]


def verify_atlas32():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x=read(b/"atlas.json")
    a=x["disks"]
    require(len(a)==32 and len(x["primes"])==9
            and [sum(d[k] for d in a.values()) for k in ("verified_samples","lift_terms","factorial_terms","unit_value")]
            ==[878542848,17372094,12794142,-24382894639578]
            and a["1532"]["unit_value"]==-1636178688680
            and len(set(d["sha256"] for d in a.values()))==32,
            "All 32 remaining possible positive elementary contributions in the factorial coordinates")
    y=read(REV/"2026-12-14-atlas.json")
    require(y["graphs"]==32 and y["order_nodes"]==744705999
            and y["height"]==x["height"] and y["generators"]==[3,6,11,7,3,13,11,5,5],
            "Independent character and support bounds for the 32 disks")
    return [REV/("2026-12-14-atlas"+e) for e in (".py",".cpp",".md",".json")]+[b/"fastfield.hpp"]+[b/("atlas"+e) for e in (".cpp",".py",".md",".json")]


def verify_riesz_sign():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x=read(b/"riesz.json")
    y=read(REV/"2026-12-14-riesz.json")
    require([x[k] for k in ("lifted","positive","negative","subtotal14","cut20","total20")]
            ==[32,32206715,88337340,113224889,-25381732263765,87579206736235]
            and x["total20"]==10**6*x["subtotal14"]+x["cut20"]-10**7*sum(x["other_negative13"].values())
            and y["coverage"]==dict(bare=52,cuts=45,margins=26395)
            and y["assembly"]["total20"]==x["total20"]
            and [x["coefficient12"],x["seventh12"]]==y["assembly"]["upper12"]==[-113651759,-25429483]
            and y["direct"]["minors"]==3015 and y["direct"]["cubature_points"]==18
            and y["direct"]["evaluation"]==299574069,
            "Leading sixth and seventh signs on the full 97-disk support")
    return [b/"riesz_orbit.cpp",b/"riesz.cpp"]+[a/(n+e) for a,n in ((b,"riesz"),(REV,"2026-12-14-riesz"))
            for e in (".md",".py",".json")]


def verify_mixed_curves():
    b=ROOT/"explore/line-defects/curve-chain"
    x,y,z=[read(b/(n+".json")) for n in ("mixed","mixed_all","mixed_cubic")]
    r=read(REV/"2026-12-14-mixed-curves.json")
    a=y["coefficients_in_units_of_pi_to_minus_4_times_s_plus_1"]
    require(x["units_pi_minus_four"][0]==["1/32","-1/48"]
            and [j["relative_common"] for j in a if (j["s"],j["k"])==(1,0)]==[["3/4096","-1/6144"]]
            and y["polynomial"]["cleared_terms"]==7483
            and z["at_ones"]==1024 and z["interpolation_points"]==31824
            and sum(z["coefficients"].values())==553
            and len(r["raw"])==18 and sum(u[2] for u in r["raw"])==17058
            and len(r["moments"])==28 and r["moments"][2]==["73/378","5/128"],
            "Three-dimensional mixed curve defects and all-loop sharpness")
    return [b/"README.md"]+[b/(n+e) for n in ("mixed","mixed_all","mixed_cubic")
            for e in (".md",".py",".json")]+[REV/("2026-12-14-mixed-curves"+e) for e in (".md",".py",".json")]


def verify_bound97():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    receipts=("atlas_negative","atlas_cuts","mesh_total","affinity","star_bl","mesh_sign","beta_merge","beta_extra","mesh_bounds")
    w={n:read(b/(n+".json")) for n in receipts+("atlas","mesh_extra","mesh_cuts","affinity_cuts")}
    a=[w[n]["disks"] for n in ("atlas","atlas_negative","atlas_cuts")]
    ds={i:d for g in a for i,d in g.items()}
    require(len(ds)==97 and list(map(len,a))==[32,20,45]
            and [sum(d[k] for d in ds.values()) for k in ("verified_samples","factorial_terms","unit_value")]
            ==[2208411648,25440410,-56962637710932],"All factorial polynomials on the 97 supported disks")
    for n,count,minus,plus in (("mesh_total",52,47986174,5244686),("mesh_cuts",45,34571948,1565569),
                                ("mesh_extra",23,27467181,0)):
        require(len({i for d in w[n].values() for i in d["disks"]})==count
                and sum(d["negative"] for d in w[n].values())==minus
                and sum(d["positive"] for d in w[n].values())==plus,"Merged orbit counts "+n)
    m=w["mesh_bounds"]
    require(m["T20"]==[-394725144978078,-28059883980078]
            and m["sixth20"]==[-11445595382450482,-11384484505617481]
            and m["seventh20"]==[-2623348189506289,-2562237312673289]
            and w["mesh_sign"]["positive14"]==9810236 and m["endpoint_det20"]==359723820948344
            and 0<m["u1_12"][0]<m["u1_12"][1]<m["u2_12"][0]<m["u2_12"][1]<10**12//4
            and 0<m["w1_12"][0]<m["w1_12"][1]<10**12,
            "Enclosures on the complete sum and the two positive pairs of phases")
    return [b/(n+e) for n in receipts for e in (".md",".py",".json")]+[
        b/n for n in ("mesh_prices.cpp","mesh_prices.py","mesh_total.cpp","mesh_cuts.json","mesh_extra.py",
                    "mesh_extra.json","affinity_cuts.json","beta_merge.cpp","affinity.hpp","star_bl.hpp")]


def verify_cubetensor():
    b=ROOT/"explore/circuit-general/bulk3-angular/cube"
    r=read(b/"currents/result.json")
    x=r["tensor"]
    y=read(REV/"2026-12-13-cube298-extra.json")
    z=read(b/"currents/weighted.json")
    h=read(b/"shears/shear.json")
    require(x["index"]==298 and len(x["currents"])==16 and x["checks"]["signs"].count(1)==19
            and r["pivot"]["pivots"]==y["crossed"]["steps"]==328574
            and y["character_ranks"]==[15,14,16] and len(y["supports"]["pairs"])==60
            and len(y["supports"]["six"])==36 and y["supports"]["padded"][:7]==[0]*6+[36],
            "Cube first currents and minimal supports")
    require(z["counts"]["terminal"]==600089 and h["factors"][0]["terms"]==113021
            and h["counts"]==dict(negative=85824,positive=80482,terminal=166306,unit_46_or_56=42489),
            "Mixed product shears on the cube")
    require(read(REV/"2026-12-14-shear.json")==dict(terms=166306,high=42489,differences=30224,sha256=h["sha256"]),
            "Cross-check the full cofactor integral by discrete differences")
    d=read(REV/"2026-12-13-cube-gaussian.json")
    require(d["tree"]==dict(primal=384,terms=36,sum=32,positive=34)
            and d["transfer"]["distinct_shifts"]==319326 and d["transfer"]["four_permutations"]["terms"]==124100,
            "Current across opposite edges by dual Gaussian contraction")
    return [b/"currents"/n for n in ("README.md","assemble.py","both.py","elevated.py","result.json",
            "signed.py","weighted.json","weighted.md","weighted.py")]+[b/"shears"/n for n in ("README.md","shear.py","shear.json")]+[REV/(n+e) for n in ("2026-12-13-cube-gaussian","2026-12-13-cube298-extra","2026-12-14-shear") for e in (".md",".py",".json")]


def verify_unit130():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    x,y=read(b/"current_130.json"),read(b/"unit_130.json")
    r=read(REV/"2026-12-14-z5-130.json")
    require(len(x["currents"])==16 and x["checks"]["signs"].count(1)==32
            and y["rank"]["ranks"]==[4,7,8,9]
            and y["rank"]["degree"]==y["rank"]["real"]==r["rank"]["real"]==10
            and r["rank"]["prime"]==19 and [19,[10]] in y["rank"]["profiles"]
            and r["first"]["chart"]["solves"]==10400
            and sum(t["terms"] for t in r["first"]["chart"]["slots"])==3908665
            and y["forest"]["forests"]==2435 and y["forest"]["cut"]==dict(subsets=102,minimum=2),
            "Ten real exceptional directions on 130 and a square outside every first image")
    return [b/n for n in ("current_130.json","unit_130.json","unit_130.md")]+[
        REV/("2026-12-14-z5-130"+e) for e in (".md",".py",".json")]


def verify_lowclosed():
    b=ROOT/"explore/twistor-type-i/twistor/heat"
    names=("closed_pair","closed_uv","sphere_triangle","cubic_checks")
    a,v,t,c=[read(b/(x+".json")) for x in names]
    require(len(a["spectral"])==55 and a["tensor"]==9 and a["probe"]["paired_monomials"]==208
            and a["probe"]["uncut"]=="32/135135" and len(v["closed_open"])==81
            and v["closed_open"]["0012"]==["29/360","-1/720"] and v["rank"]==4,
            "Pure closed heat channels, uncut pair and unrestricted vector boxes")
    require(t["points"]==15 and t["connection"]==3
            and t["open_area_time_closed"]["112"]==["1/45","-7/180","1/12","2/45"]
            and len(c["terms"])==27 and c["totals"]==[2598,2790,2520,1698,1476,996,1836],
            "The sphere and disk triangles and the full geometric cubic")
    return [b/(n+e) for n in names for e in (".md",".py",".json")]+[b/"cubic_primitive.md"]


def verify_second_sphere():
    b=ROOT/"explore/twistor-type-i/twistor/heat"
    x=read(b/"closed_ward.json")
    y=read(REV/"2026-12-14-second-sphere.json")
    a=("boxes","tree","scalar","advection","bracket")
    r=("disk","sphere","trees","divergence","transport","bracket")
    require([[p[n]["terms"] for n in a] for p in x]==[
               [3744,13608,14220,0,0],[0,31284,35820,60390,48888],[0,26640,0,131634,128088]]
            and [[p[n][0] for n in r] for p in y]==[
               [21,36,57,69,0,0],[0,0,516,495,1533,1416],[0,0,972,0,6702,6624]]
            and x[2]["bracket"]["norm"]==1277640,
            "Full off-shell second sphere, including both moving logarithmic scalar slots")
    return [b/"README.md"]+[q/(n+e) for q,n in ((b,"closed_ward"),(REV,"2026-12-14-second-sphere"))
                            for e in (".md",".py",".json")]


def verify_rankcube():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x=read(b/"cube_rank.json")
    y=x["placements"]
    require(len(y)==17 and len({w["j"] for w in y})==17 and x["denominator"]==14370048000
            and min(w["minimum_gap"] for w in y)==1
            and sum(w["negative"]+w["positive"] for w in y)==41834952
            and [sum(w["unit"][a] for w in y) for a in range(3)]==
               [-1774524285535518720,77140963441704960,-2785751238574080]
            and x["merged"]==dict(rows=8217018,negative=[4298411,4596295,1724104],
                                  positive=[3918552,3620674,0],
                                  sha256="81d4de5fe9d338756ef6e0691fcea051b6cca23534b0bfb9daf9b0e1e7e0ec9c"),
            "The marked cube at all ranks, including all 17 placements")
    return [b/n for n in ("cube_rank.md","cube_rank.py","cube_rank.cpp","cube_rank.json",
                          "cube_sign.cpp","cube_sign.py","cube_sparse.cpp")]


def verify_pressure():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    a,x=[read(b/(n+".json")) for n in ("pressure","pressure2117")]
    require(a["prime"]==1000000007 and a["nodes"]==146 and a["controls"]==1293
            and a["checked"]==[1293,1293,38]
            and x["graph"]==2117 and x["structural_zeros"]==32
            and [p["ratio"] for p in x["tests"]]==["19/144","137/692"]
            and [p["determinant"] for p in x["tests"]]==["224939/7912273686016","38149891/1218719480020992"]
            and [p["magnitude"]["lower20"] for p in x["tests"]]==[21782095942186,21896982322365],
            "Pressure coordinates, trivalent cofactor identity and independent rank responses on two fibres")
    return [b/(n+e) for n in ("pressure","pressure2117") for e in (".md",".py",".json")]


def verify_switches():
    b=ROOT/"explore/twistor-type-i/twistor/heat"
    m=read(b/"mixed_pair.json")
    s=read(b/"symmetric.json")
    require(s["trace"]==[3,10,30] and s["JD"]["nonzero"]==5 and s["DD"]["nonzero"]==15,
            "Nonlinear interpolation restoring chart symmetry in topology degree zero")
    require(m["trace"]==dict(tests=135,nonzero=2,scaled="1/6")
            and m["residue"]==dict(tests=243,nonzero=30) and m["primitive"]["linear_terms"]==30
            and m["primitive"]["physical"]==["0","0","-1/72","0","0","1/72","0","0","0"],
            "Mixed open and closed cycle at degree one and the two-switch Ward tensor")
    return [b/(n+e) for n in ("mixed_pair","symmetric") for e in (".md",".py",".json")]


def verify_side9():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    p="2026-12-13-z5-side"
    tags=("", "-rank", "-fields", "-five")
    a,t,h,v=[read(REV/(p+k+".json")) for k in tags]
    for r,i,j,k in zip(a,(185,170,84),(26,15,25),(251228,250470,341467)):
        g=read(b/("current_%d.json"%i))
        require(r["chart"]["index"]==i and r["chart"]["solves"]==2600 and len(r["planes"])==14
                and sum(y["rows"] for y in r["planes"])==k and len(g["currents"])==16
                and r["tensor"]==dict(rank=5,signs=[j,48-j,0]) and g["checks"]["signs"].count(1)==j,
                "All original responses on side graph %d"%i)
    require(len(t["common"])==36 and len(t["exact"])==9 and h["cases"]==1344
            and h["total_real"]==14534 and h["graphs"]==v["graphs"]
            and len(v["samples"])==v["results"]["sets"]==126,
            "Side graph common and independent charge ranks, orbits and norm mixtures")
    return [b/("current_%d.json"%i) for i in (185,170,84)]+[
        REV/(p+n+e) for n in tags for e in (".md",".py",".json")]


def verify_cotcap():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    r=read(b/"cotree_cap.json")
    x=r["cores"]
    require(len(x)==18 and sum(t["terms"] for t in x)==12143 and sum(t["types"] for t in x)==3961
            and min(t["min_gap"] for t in x)>0 and r["bounds"]==[59576935908172,8076975477607]
            and r["absolute_rank"]==266359198 and r["rank"]==2507,
            "Absolute sixth-order cotree estimates on all cores")
    y=read(b/"../paired-extra/sweep.json")["answers"]
    z=read(b/"mesh_bounds.json")["sixth20"][1]
    f=lambda k: sum(y[str(j)]["limits_milli"][1]*10**17*k**(j-2) for j in (2,4))+z*k**4
    require(f(2506)>0>f(2507)==-352881639985573187284901881 and
            Fraction(f(2507),10**20)==Fraction(r["margin"]),"Full sixth polynomial and derivative signs")
    return [b/("cotree_cap"+e) for e in (".cpp",".py",".json",".md")]


def verify_rank_prices():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x=read(b/"rank_prices.json")
    q=dict(zip(map(tuple,x["directions"]), x["bounds12"]))
    require(len(x["streams"])==1 and x["streams"][0]["rows"]==x["streams"][0]["used"]==8217018 and x["streams"][0]["missed"]==0,"full cube replay")
    lo,hi=q[0,0,1]
    require((lo,hi)==(-2065791,-732662) and 50*(23*q[1,23,529][1]+27*q[1,24,576][1])-23*27*lo == -1700489 and 25*q[0,1,50][1]-73*lo<0,"marked cube sign from 1177/50")
    return [b/("rank_prices."+e) for e in ("md","py","cpp","json")]


def verify_spokes_nine():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    x=read(b/"v7_spokes.json")
    require(sorted(map(int,x["geometry"]))==[82,83,84,94,95,96,144,170,185] and x["prefix"]==[0,1,3,7,11,5] and len(x["six"])==80,"simultaneous six label budgets")
    return [b/("v7_spokes."+e) for e in ("md","py","json")]


def verify_degree_one():
    b=ROOT/"explore/twistor-type-i/twistor/heat"
    names=("closed_next","third_sphere","theta6","degree_one")
    u,v,t,x=[read(b/(n+".json")) for n in names]
    y=read(REV/"2026-12-14-degree-one.json")
    require(u["hessian"]==120 and [q["tests"] for q in u["homotopy"]]==[35,252,495]
            and t["log_coefficients"]=={"2":"36","3":"27/4","5":"-15/8","7":"21/4","11":"-33/2"},
            "disk choice, primitive and theta")
    require(v["matrix"]==y["scalar"]==[[0,1,0],[2,0,0],[2,-1,3]] and v["checked"]==6561
            and v["ranks"]==[4,3,3,0,6,1] and x["test"]==[0,-12] and x["ranks"]==[1,2,1,1]
            and y["ward"]["total"]==[0,24] and y["color"]==[[28,1,0],[336,1,0],[315,0,2]]
            and y["ranks"]=={"1":[3,2,1,0],"2":[9,4,2,1],"4":[81,16,3,0]},
            "pure and mixed four-slot equations and nonzero independent longitudinal test")
    return ([b/(n+".md") for n in ("README","open_next","mixed_next","theta_uv")]
            +[b/(n+e) for n in names for e in (".md",".py",".json")]
            +[REV/("2026-12-14-degree-one"+e) for e in (".md",".py",".json")])


def verify_all_chambers():
    b=ROOT/"explore/line-defects/4d-cs-crossing/chambers"
    names=("horn","fifth","ladder")
    x,y,z=[read(b/(n+".json")) for n in names]
    a,c,f=[read(REV/("2026-12-14-"+n+".json")) for n in names]
    w=read(b/"fifth_endpoint.json")
    require(x["fifth"]["initial"]==a["fifth"]["initial"] and x["fifth"]["charts"]==a["fifth"]["orders"]==5040
            and a["fifth"]["integrals"]==2306*5040 and a["angular"]==96,"Horn and independent integrals")
    require(y["raw"]["bare_sign"]==c["checks"][0][-1]=="-5268480/4750104241"
            and w["period"]=="-174 + 31*pi**6/2520 + 259*pi**4/360 + 28*pi**2/3"
            and z["ordered_gap_moments"]==108 and [u["nonzero_minors"] for u in f]==[6,52,408],"two squares and ladders")
    return ([p/(s+n+e) for p,s in ((b,""),(REV,"2026-12-14-")) for n in names for e in (".md",".py",".json")]
            + [b/"README.md", b/"fifth_endpoint.py", b/"fifth_endpoint.json"])


def verify_simultaneous_networks():
    b=ROOT/"explore/circuit-general/six-loop-three-dimensions/general/networks"
    x=read(b/"simultaneous.json")
    y=read(REV/"2026-12-14-simultaneous.json")
    require([x[n] for n in ("parents","child_loops","child_edges","chart_pairs","full_volume_determinants","scalings")]
            ==[54,16,49,162,14256,1620] and x["positive_chart_pairs"]==81,
            "all complete five-vertex parents and simultaneous scaling")
    require([y["beta"][n] for n in ("tests","nonzero","coefficients")]==[10125,4237,151875]
            and y["exterior"]==[45,245,1050,3906,13230,41910],"independent split and exterior verification")
    return [b/"README.md"]+[q/(n+e) for q,n in ((b,"simultaneous"),(REV,"2026-12-14-simultaneous")) for e in (".md",".json",".py")]


def verify_four_paths():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    rev="2026-12-14-z5-"
    x,y,z=[read(REV/(rev+n+".json")) for n in ("135","path","187")]
    a,c=read(b/"directions181.json"),read(b/"directions187.json")
    roots=[135,181,182,187]
    for i,r,n,s,w,m in zip(roots,[x["first"],y["first"],y["second"]["first"],z["integrals"]],
                          [14,6,14,5],[10400,5000,2600,2600],[169119,92108,273557,100158],[33,42,33,42]):
        g=read(b/("current_%d.json"%i))
        require(g["index"]==r["chart"]["index"]==i and g["rank"]==m and r["chart"]["solves"]==s and
                len(r["planes"])==len(g["integrals"])==n and len(g["currents"])==16 and
                sum(t["rows"] for t in r["planes"])==w,"complete original currents on graph %d"%i)
    require(y["counts"]["support"]==a["counts"] and a["classes"]==y["counts"]["classes"]==1628
            and z["supports"]["table"]==c["counts"] and z["supports"]["all"]==1141 and
            x["rank"]["real"]==4 and y["second"]["rank"]["real"]==2,"path directions and exceptional orbits")
    require(read(b/"matrix_product.json")["ranks"][6]["rank"]==414,"paired Mellin rank at level nine")
    return ([b/("current_%d.json"%i) for i in roots]+[b/(n+e) for n in ("matrix_product","directions181","directions187","pair_path") for e in (".py",".md",".json")]
            +[b/(n+e) for n in ("unit_135","unit_182") for e in (".json",".md")]
            +[b/"directions181_conics.json",b/"path_few.py",b/"path_square.py"]
            +[REV/(rev+n+e) for n in ("135","187","path") for e in (".py",".json",".md")])


def verify_strand_four():
    b=ROOT/"explore/five-d-cs-costello/order-six/paired-extra"
    a=read(b/"strand_four.json")
    require(a["rows"]==9716 and a["counts"]["product"]==190793805
            and a["answers"]["2"]["limits_milli"]==[-4905574,4905572]
            and a["answers"]["4"]["limits_milli"]==[-566167,566166],"joint fourth moments in both directions")
    require(a["threshold"]==2231 and a["scaled_upper_before"]>0 and
            a["scaled_upper_at_start"]==(4905572+566166*2231**2)*10**17-11384484505617481*2231**4<0,
            "negative sixth polynomial from 2231")
    return [b/n for n in ("strand_moment.hpp","strand_four.py","strand_four.md","strand_four.json","sweep.cpp")]


def verify_seventh_sign():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    p,q=read(b/"rank_seven.json"),read(b/"area_seven.json")
    require(p["counts"]=={"2":2,"4":50,"6":4420} and p["nonzero"]["6"]==[0,4128,4088,68] and
            p["t"]==q["t"]=="171/250" and p["divisor"]=="226962366093603/244140625000000",
            "seventh-order colour sum and determinant")
    require(p["bounds"]==[1,3303945,344103] and p["rank"]==115887
            and q["bounds"]==[1,43237,4290] and q["rank"]==12940,"two-source seventh-order bounds")
    return [b/(n+"_seven."+e) for n in ("rank","area") for e in ("py","cpp","json","md")]


def verify_direct_fifteen():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    x,y,z=[read(b/(n+".json")) for n in ("current_148","unit_148","direct_fifteen")]
    t=read(REV/"2026-12-14-z5-148.json")
    require(x["index"]==y["forest"]["index"]==t["index"]==148 and x["rank"]==33
            and len(x["currents"])==16 and x["checks"]["signs"].count(1)==18
            and len(t["first"]["planes"])==14 and sum(v["rows"] for v in t["first"]["planes"])==184503,
            "graph 148 original Euler checks")
    require(y["integral"]["slot"]=="11" and t["rank"]["test"]["determinant"]==843 and t["rank"]["real"]==4
            and len(set(z["indices"]))==len(z["primes"])==15,"fifteen direct exceptional fields")
    return ([b/n for n in ("current_148.json","unit_148.json","unit_148.md","direct_fifteen.py","direct_fifteen.json")]
            +[REV/("2026-12-14-z5-148"+e) for e in (".py",".md",".json")])


def verify_strand_paths():
    b=ROOT/"explore/five-d-cs-costello/order-six/paired-extra"
    x=read(b/"strand_paths.json")
    require(x["active"]==102641227 and x["gain_millionths"]==21137742761048 and x["threshold"]==1725
            and x["scaled_upper"]==(2895736+338623*1725**2)*10**17-11384484505617481*1725**4<0,
            "forbidden directed paths and all rank derivatives")
    return [b/n for n in ("strand_paths.hpp","strand_paths.py","strand_paths.md","strand_paths.json","sweep.cpp")]


def verify_all_heat_orders():
    b=ROOT/"explore/twistor-type-i/twistor/heat"
    names=("all_orders","all_uv","higher_sphere")
    tests=("2026-12-14-forward-all","2026-12-14-higher-sphere")
    x,y,z=[read(b/(n+".json")) for n in names]
    f,g=[read(REV/(n+".json")) for n in tests]
    require(x["types"]==22 and x["counts"]==dict(all=1333386,tadpole=650293,no_active=122604,leading_transport=2649)
            and len(x["possible"])==10 and [v["derivative"] for v in y]==[1,2,3,7,16,32]
            and y[0]["coefficient_times_pi_cubed"]=="-61/5184","topology count and ordered derivative bounds")
    require(z["multiplicities"]==[0,1] and z["signed_terms"]==[[2,-2],[1,4]] and len(z["gauge"])==11
            and g["ranks"]["diagonal"]==[15,16] and g["linear_tests"]==32
            and [f[k] for k in ("curvature","homotopy","gaussian")]==[24,1760,343]
            and f["marked"]["orientation"]==-1 and f["marked"]["cube"]=="2",
            "curvature, shell coefficients and independent five-vector test")
    return [b/"README.md"]+[q/(n+e) for q,lst in ((b,names),(REV,tests)) for n in lst for e in (".md",".json",".py")]


def verify_merged_three():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    a=read(b/"triangle_merge.json")
    require({int(i):len(x["placements"]) for i,x in a.items()}=={0:9,2:4,3:27,4:14,9:4} and
            sum(x["merged"]["rows"] for x in a.values())==26025729 and
            all(x["denominator"]==14370048000 for x in a.values()) and
            len({v["j"] for x in a.values() for v in x["placements"]})==58,
            "triangle fold over five edge orbits")
    return [b/("triangle_merge."+e) for e in ("py","md","json")]+[b/"cube_rank.py"]


def verify_gamma_initial():
    b=ROOT/"explore/circuit-general/rational-pole-closure"
    x=read(b/"initial.json")
    y=read(REV/"2026-12-14-initial.json")
    require(x["boxes"]==y["normalized_volume"]==42 and x["cells"]==[[1,30],[2,6]]
            and y["simplex_count"]=={"1":30,"2":6} and x["residue_power_ranks"]==[19,8,1,0]
            and x["log_degrees"]==[[0,4],[1,12],[2,20],[3,6]],"tetrahedral complete basis and nilpotent residue")
    require(x["gamma_products"]==1000 and x["total_derivatives"]==1764 and y["volume_ratio"]=="27/16"
            and str(y["second_order_pi_cubed"])=="-1","independent gamma, cone volume and second order")
    return [b/"README.md"]+[p/(n+e) for p,n in ((b,"initial"),(REV,"2026-12-14-initial")) for e in (".py",".md",".json")]


def verify_affine_flat():
    b=ROOT/"explore/twistor-type-i/twistor/heat"
    x=read(b/"flat_values.json")
    require(x["marks"]==247 and [a["marks"] for a in x["rows"]]==[3*j+1 for j in range(13)]
            and all(Fraction(row["density"]) for row in x["rows"]),"flat contacts and cycle minors")
    require([r[0] for r in x["disk"]]==list(range(9)) and
            all(Fraction(b1)-Fraction(b0)==Fraction(d) for _,b0,b1,d in x["disk"])
            and x["disk"][-1][-1]=="40872867840","two affine metric endpoints and labelled disks")
    return [b/("flat_values."+e) for e in ("py","md","json")]


def verify_z5_both():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    rev="2026-12-14-z5-"
    for i,m,n,s,w in ((171,39,8,2600,158305),(173,43,5,1250,105098)):
        g=read(b/("current_%d.json"%i))
        a=read(b/("directions%d.json"%i))
        r=read(REV/(rev+str(i)+".json"))
        t=r["integrals"]
        require(g["index"]==t["chart"]["index"]==i and g["rank"]==m and t["chart"]["solves"]==s and
                len(t["planes"])==len(g["integrals"])==n and len(g["currents"])==16 and
                sum(j["rows"] for j in t["planes"])==w and a["counts"]==r["counts"]["table"],"original graph %d"%i)
    x,y=read(b/"pair_148_171.json"),read(REV/(rev+"pair-148.json"))
    require(x["counts"]==y["counts"] and y["minimal"]==5 and y["full"]==23 and y["count"]==9 and
            a["relation"]==["15/8","0","-1","0","1"],"joint labels and character relation")
    return ([b/("current_%d.json"%i) for i in (171,173)]+[b/(n+e) for n in ("directions171","directions173","pair_148_171") for e in (".py",".json")]
            +[b/"paired_first.md",b/"paired_first.py",b/"directions171.md",b/"pair_148_171.md"]
            +[REV/(rev+n+e) for n in ("171","173","pair-148") for e in (".py",".md",".json")])


def verify_path_groups():
    b=ROOT/"explore/five-d-cs-costello/order-six/paired-extra"
    r=read(b/"strand_bypass.json")
    require(r["active"]==54723817 and r["single_millionths"]==5357188505211 and
            r["joint_millionths"]==886362254257 and r["threshold"]==1572 and
            r["scaled_upper"]==(2337306+281096*1572**2)*10**17-11384484505617481*1572**4<0
            and r["limits"]["4"]["limits_milli"]==[-281096,281096],"sixth joint bypass")
    return [b/"sweep.cpp",b/"strand_paths.hpp"]+[b/("strand_bypass"+e) for e in (".md",".py",".json",".hpp",".pairs")]


def verify_displacements():
    b=ROOT/"explore/circuit-general/rational-pole-closure"
    x=read(b/"displacement.json")
    require(x["tetrahedron_unit_cells"]==42 and [r["h"] for r in x["theta"]]==list(range(1,9))
            and sum(r["coefficients"] for r in x["theta"])==728 and sum(r["differential_rows"] for r in x["theta"])==516
            and all(r["orders"]==[(r["h"]+1)**2,(r["h"]+1)**2+1] for r in x["theta"]),
            "unit tetrahedron subdivision and all direct theta orders")
    return [b/"README.md",b/"seeds.md",REV/"2026-12-14-displacement.md"]+[b/("displacement"+e) for e in (".py",".md",".json")]


def verify_projective_marks():
    b=ROOT/"explore/twistor-type-i/twistor/heat"
    x,y=read(b/"theta4.json"),read(REV/"2026-12-14-theta4.json")
    z=read(b/"projective.json")
    require(x["colour"]["gauge_factor"]==y["gauge"]=="-15/32" and y["raw_colours"]==[-2304,1152,-168] and
            x["aggregate"]["gauge_test"]=="-5/32" and x["aggregate"]["disk_test"]=="-133/2592" and
            all(v==y["disks"]["".join(str(int(i)+1) for i in k)][2] for k,v in x["aggregate"]["disk"].items())
            and len(x["aggregate"]["disk"])==6,"curved two-loop theta")
    require([len(r["rows"]) for r in read(b/"theta5.json")]==[3,3] and z["two_site"]==["-1/3","-1/20","1/4","-2/5"],
            "five sites and mixed projective formula")
    return [a/(n+e) for a,n in ((b,"theta4"),(b,"theta5"),(b,"projective"),(REV,"2026-12-14-theta4")) for e in (".md",".py",".json")]


def verify_rank_systems():
    b=ROOT/"explore/five-d-cs-costello/order-six/paired-extra"
    a,c,d=[read(b/(n+".json")) for n in ("periods","cells","leading")]
    x,y=[read(REV/("2026-12-14-"+n+".json")) for n in ("periods","chain-leading")]
    require(len(a["cores"])==25 and sum(z["labels"] for z in a["cores"].values())==8971 and
            sum(z["graphs"] for z in a["cores"].values())==3966 and a["weights"]==[[2,8925],[4,8195],[6,68]]
            and a["signs"]==[[-1,4287],[0,355],[1,4329]] and len(x)==7 and sum(z["nodes"] for z in x)==3465,
            "all four positions and seven original segment checks")
    require(c["cores"].keys()==a["cores"].keys() and c["volume"]==sum(z["volume"] for z in c["cores"].values())==55151847512
            and d["coefficient"]==y["101"][1]=="-1/17280" and d["powers"]==y["101"][0],
            "combined volume and extremal coefficient")
    return ([b.parent/"README.md",b/"periods.md"]+[b/(n+e) for n in ("periods","cells","leading") for e in (".json",".py")]
            +[REV/("2026-12-14-"+n+e) for n in ("periods","chain-leading") for e in (".md",".json",".py")])


def verify_elliptic_displacement():
    b=ROOT/"explore/circuit-general/rational-pole-closure"
    x=read(b/"elliptic_theta.json")
    require(len(x)==15 and sum(r["pairs"] for r in x)==2494 and sum(r["order_bound"] for r in x)==3655 and
            all(len(r["over_pi"])==9 for r in x) and x[2]["lengths"]==[2,2,3] and
            x[2]["over_pi"][:3]==["1/3","-93/14","54073/756"],"paired elliptic reduction on all fifteen shapes")
    return [b/"README.md",REV/"2026-12-14-elliptic-theta.md"]+[b/("elliptic_theta"+e) for e in (".md",".py",".json")]


def verify_joint_failures():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    n="2026-12-14-z5-side-joint"
    x,y=read(REV/(n+".json")),read(REV/(n+"-long.json"))
    require(x["pairs"]==7875 and x["pair_degree"]==196875 and x["six"][1]==20160 and
            y["rank"]==9345 and y["zeros"]==0 and
            [sum(k*c for j,k,c in y["real"] if j==d) for d in (5,15,25)]==[506,14534,128473],
            "independent discriminants and all real charge failures")
    r=read(b/"paired_basis_large.json")
    require([(a["index"],a["input"],a["contracted"]) for a in r]==[(182,15890,7228),(171,276071,64612)]
            and len(read(b/"paired_basis.json"))==4,"paired coefficient bases")
    return ([REV/(n+e) for e in (".md",".py",".json","-long.json")]+[b/("paired_basis"+e) for e in (".md",".py",".json","_large.json")])


def verify_six_conditional():
    b=ROOT/"explore/five-d-cs-costello/order-six/paired-extra"
    c=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    x=read(b/"strand_condition.json")
    y=read(c/"triangle_prices.json")
    require(x["active"]==96421654 and x["extra_millionths"]==2872499940022 and x["threshold"]==1470
            and x["scaled_upper"]==(2058259+245998*1470**2)*10**17-11384484505617481*1470**4<0,"sixth conditional test")
    require(y["bounds12"][2]==[-8499406,-3156426] and len(y["streams"])==5 and
            sum(z["stream"]["rows"] for z in y["streams"].values())==26025729 and
            all(z["stream"]["missed"]==0 for z in y["streams"].values()),"triangle core bounds at all five placements of the mark")
    return ([c/"README.md"]+[c/("triangle_prices"+e) for e in (".md",".py",".json")]
            +[b/"sweep.cpp",b/"strand_bypass.hpp",b/"strand_bypass.py"]
            +[b/("strand_condition"+e) for e in (".hpp",".md",".py",".json")])


def verify_pair_orbits():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    x=read(b/"pair_orbits.json")
    y=read(REV/"2026-12-14-z5-pair-orbits.json")
    require(len(x["indices"])==15 and len(x["pairs"])==105 and x["real_counts"]==y["spectra"]["real"]
            and y["spectra"]["sign"][0]==120 and y["budget"]["certificates"]==4200 and
            y["spectra"]["directions"]==[[10,105]],"joint charge failures and label costs")
    return [d/(n+e) for d,n in ((b,"pair_orbits"),(REV,"2026-12-14-z5-pair-orbits")) for e in (".md",".py",".json")]


def verify_global_bcov():
    b=ROOT/"explore/iib-bcov/operator/fusion-general"
    x=read(b/"induction.json")
    y=read(b/"top.json")
    require([r["genus"] for r in x]==[4,5,6,7,8] and sum(r["minors"] for r in x)==280
            and all(r["external"]==2*r["genus"]+4 and Fraction(r["signed_test"])!=0 for r in x)
            and [sum(r["soft"][i] for r in x) for i in (0,1)]==[235,33],"mixed genus induction")
    require([r["dimension"] for r in y["ranks"]]==[1,3,7,17,35,76,149]
            and all(r["minor"] for r in y["ranks"]) and y["polarization"]["coefficients"]==read(REV/"2026-12-14-bcov-top.json"),
            "maximal simultaneous quadratic symbols")
    return ([b.parent/"README.md",b/"README.md",b/"global.md",REV/"2026-12-14-global-bcov.md",REV/"2026-12-14-bcov-induction.md"]
            +[REV/("2026-12-14-bcov-top"+e) for e in (".md",".json",".py")]
            +[b/(n+e) for n in ("top","induction") for e in (".md",".py",".json")])


def verify_undeformed_face():
    b=ROOT/"explore/five-d-cs-costello/order-six/paired-extra"
    x=read(b/"stars.json")
    y=read(REV/"2026-12-14-stars.json")
    z=read(REV/"2026-12-14-star-periods.json")
    r=read(b/"spectral.json")
    q=read(REV/"2026-12-14-spectral.json")
    a=read(b/"strand_span.json")
    require(x["monomials"]==y[0]["face"] and len(x["monomials"])==15 and y[0]["index"]==176 and
            x["integrals"]["center"]==z["center"]=="32/657029748375" and z["moments"]==36 and
            x["integrals"]["combined"]==["181758788384/246386155640625","0","-9718613/130024440000"],
            "original determinant face and integrated star weights")
    require(len(r["cores"])==25 and q["cores"].keys()==r["cores"].keys() and r["cotrees"]==sum(u["trees"] for u in q["cores"].values())==36480
            and [r["tail"][k]["matrix"][-1] for k in ("2","4","6")]==[1418,1409,1387]
            and len({u["floor"] for u in q["cores"].values()})==25 and r["active"]==[25,25,9],
            "physical deformation thresholds")
    require(a["graph"]==3871 and a["bypasses"]==57 and Fraction(a["determinant"])!=0,"single bypass periods")
    return ([b.parent/"README.md"]+[b/(n+e) for n in ("stars","spectral","strand_span") for e in (".py",".md",".json")]
            +[REV/("2026-12-14-"+n+e) for n in ("stars","spectral","star-periods") for e in (".md",".py",".json")])


def verify_reflected():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    n="2026-12-14-z5-reflection"
    rs=read(REV/(n+".json"))
    for r,(i,k,c,u,v) in zip(rs,((81,4,28,2928625,195698),(196,5,17,4518143,315269)),strict=True):
        g=read(b/("current_%d.json"%i))
        require(g["index"]==r["chart"]["index"]==i and g["rank"]==33 and r["chart"]["solves"]==2600
                and len(r["planes"])==len(g["integrals"])==14 and g["checks"]["row_rank"]==k
                and len(g["currents"])==16 and g["checks"]["signs"].count(1)==c and g["checks"]["signs"].count(-1)==48-c
                and sum(a["terms"] for a in r["chart"]["slots"])==u and sum(a["rows"] for a in r["planes"])==v,"reflected first currents")
    y=read(b/"direct_three.json")
    require(len(y["good"])==198 and len(y["classes"])==499 and y["low_rank"]==36
            and y["sizes"]==[[1,452],[2,3],[3,43],[7,1]],"common triples and septic field tests")
    return [b/"path_few.py",b/"current_81.json",b/"current_196.json"]+[p/(a+e) for p,a in ((b,"direct_three"),(REV,n)) for e in (".md",".py",".json")]


def verify_mixed_wheel():
    b=ROOT/"explore/five-d-cs-costello/order-six/paired-extra"
    x=read(b/"mixed_wheel.json")
    y=read(REV/"2026-12-14-wheels.json")
    require(len(x["terms"])==y["selected"]==66 and x["cotrees"]==1053 and len(x["costs"])==len(y["coframes"])==18
            and len(x["wheels"])==15 and y["terms"]==886 and sum(v[3] for row in y["harmonics"] for v in row["strips"])==22752
            and [row+["0"] for row in x["coefficients"]]==[y["physical"][j] for j in ("2","4","6")]
            and x["coefficients"][2]==["-121/185177664000000","-483479537/105176962695168000000","1192213/2532656315105280000"],
            "mixed wheel layers in all three physical coefficients")
    return [p/(n+e) for p,n in ((b,"mixed_wheel"),(REV,"2026-12-14-wheels")) for e in (".md",".json",".py")]


def verify_puncture_quantum():
    b=ROOT/"explore/twisted-holography-N4/symmetry"
    n="2026-12-14-flux-quantum"
    x,y,r=read(b/"quantum.json"),read(b/"fan.json"),read(REV/(n+".json"))
    require(x["exterior"]==dict(first=8400,last=8400,total=16800,orders=100)
            and x["simplex"]["nodes"]==84 and len(x["simplex"]["ordered"])==20
            and x["simplex"]["total"]==r["values"][0]=="1/24" and r["normal_class"]=="1/12"
            and [r["minors"],r["odd"],x["residues"]]==[47520,7920,455],"two-hit angular value")
    require([t["trees"] for t in y]==[3,8,21] and [t["residue"] for t in y]==r["angular"][:3]
            and len(r["angular"])==6 and all(Fraction(v)>0 for v in r["angular"])
            and [len(a) for a in r["tilt_unit"]]==[3,5,7,9,11,13]
            and all(sum(a)==0 and a[-1]==1 for a in r["tilt_unit"])
            and all(sum(map(Fraction,t["spokes"]))==(t["genus"]+1)*Fraction(t["residue"]) for t in y),
            "all-genus fan and closed normal values")
    return ([b/("quantum"+e) for e in (".md",".json",".py")]+[b/"fan.json",b/"fan.py"]
            +[REV/(n+e) for e in (".py",".md",".json")])


def verify_smooth_vacuum():
    b=ROOT/"explore/sugra-11d-qme/curvature-coupling/even-weights"
    a=ROOT/"explore/iib-bcov/operator/fusion-general"
    x=read(b/"components.json")
    y=read(a/"contrast.json")
    require(x["derivative_ranks_even_odd"]==[[0,0],[384,378],[3836,3816],[21488,21438]]
            and x["even_linear_classes"]==[6,24,70]
            and all(r[-1]==0 for r in x["one_form_before_after_diagonals_after_shears"])
            and x["cycle_coefficients"]==["1/792","45/8008","263/5720","12369/19448","7640703/369512"],
            "smooth one-loop representatives and vacuum test")
    require(y["orbit_span"]==[120,36,36] and y["gap"]["normalized_hessian_rank"]==11
            and y["four"][-1]==["3","6","12"], "two distinct soft directions")
    return [p/(n+e) for p,n in ((b,"components"),(a,"contrast")) for e in (".md",".py",".json")]+[REV/"2026-12-14-components.md"]


def verify_four_finals():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    n="2026-12-14-"
    z=read(REV/(n+"z5-last.json"))+[read(REV/(n+"z5-169.json"))]
    for r,(i,c,u,v) in zip(z,((109,17,2417515,133000),(152,24,8487364,419868),
                              (154,22,4192901,184841),(169,14,6600821,162443)),strict=True):
        g=read(b/("current_%d.json"%i))
        require(g["index"]==r["chart"]["index"]==i and r["tensor"]["rank"]==g["checks"]["row_rank"]==5-int(i==169)
                and len(r["planes"])==len(g["integrals"])==14 and r["tensor"]["signs"]==[c,48-c,0]
                and len(g["currents"])==16 and g["checks"]["signs"].count(1)==c
                and sum(a["terms"] for a in r["chart"]["slots"])==u and sum(a["rows"] for a in r["planes"])==v,"bulk3 first tensor")
    y=read(b/"direct_four.json")
    t=read(REV/(n+"four-direct.json"))
    require(len(y["generic"])+len(y["split"])==t["accepted"]==156 and len(y["joint"])==t["bare"]["joint"]==672
            and y["distinct"]==t["degrees"]==[[7,35],[14,2],[26,33],[33,103]]
            and t["bare"]["counts"]==[s["counts"] for s in y["supplied"]],"four independent charges")
    return ([b/"z5_more.py",REV/(n+"z5-last.md"),REV/(n+"z5-last.json")]+[b/("current_%d.json"%i) for i in (109,152,154,169)]
            +[p/(a+e) for p,a in ((b,"direct_four"),(REV,n+"four-direct"),(REV,n+"z5-169")) for e in (".md",".py",".json")])


def verify_21_graphs():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    n="2026-12-14-z5-"
    names=["z5_112.py","z5_end_square.py","z5_one_unit.py","path_square.py","pair_orbits.py"]
    r,p,q=map(lambda j:read(b/(j+".json")),("first_last","pair_twenty_one","joint_903"))
    t=read(REV/(n+"twenty-one.json"))
    require(len(r["profiles"])==len(p["indices"])==21 and r["real"]==102 and len(r["direct"])==19
            and len(p["pairs"])==210 and p["real_counts"]==t["spectra"]["real"]
            and sum(i*j for i,j in p["real_counts"])==1102 and len(q["pivots"])==903
            and t["spectra"]["sign"][0]==231 and t["budget"]["certificates"]==3780,"combined profiles on twenty-one graphs")
    paths=[b/v for v in names]+[b/("pair_twenty_one"+e) for e in (".md",".json")]
    for a,i in zip(r["extra"],(109,152,154,196),strict=True):
        x,y=b/("unit_%d.json"%i),REV/(n+str(i)+".json")
        require(a["index"]==read(x)["rank"]["index"]==i and a["rank"]==[4,7,8,9]
                and a["square"][-1]==read(y)["plane"]["rows"] and a["mean"]["ranks"]==[4,11,21,10],"direct square")
        paths.extend([x,y])
    return (paths+[REV/(n+"196"+e) for e in (".py",".md")]+
            [a/(v+e) for a,v in ((b,"first_last"),(b,"joint_903"),(REV,n+"twenty-one")) for e in (".md",".py",".json")])


def verify_odd_ends():
    b=ROOT/"explore/twisted-holography-N4/symmetry"
    n="2026-12-14-odd-"
    x,y,z=read(b/"ends.json"),read(REV/(n+"ends.json")),read(REV/(n+"cubature.json"))
    require(y["nonzero"]==75 and len(y["tests"])==36 and z["nodes"]==84 and z["moments"]==792
            and sum(i["calls"] for i in z["integrals"])==372960,"independent endpoint determinants")
    require([(len(i["left"]),len(i["right"])) for i in x]==[(i,j) for i in range(5) for j in range(max(1,i),5)]
            and [r["half"] for r in x]==[r["half"] for r in z["integrals"]]
            and all(Fraction(i["half"]) for i in x) and x[-1]["half"]=="1/1728","complete nonzero primary rank table")
    return [a/(v+e) for a,v in ((b,"ends"),(REV,n+"ends"),(REV,n+"cubature")) for e in (".md",".py",".json")]


def verify_all_marked():
    b=ROOT/"explore/five-d-cs-costello/order-six/cartan"
    n="2026-12-14-nonplanar"
    u,p,a,x,y=[read(b/(v+".json")) for v in ("nonplanar_merge","primal_prices","marked_prices","loop_split","loop_seven")]
    z=read(REV/(n+".json"))
    require(set(u)==set(p["streams"])=={"0:0","0:6","0:8","2:0","2:2"}
            and sum(len(i["placements"]) for i in u.values())==74
            and sum(i["merged"]["rows"] for i in u.values())==40687618,"all nonplanar placements")
    for k,f in u.items():
        h=p["streams"][k]["stream"]
        require(h["missed"]==0 and h["used"]==h["rows"]==f["merged"]["rows"]
                and h["sha256"]==f["merged"]["sha256"],"nonplanar pricing")
    j=a["0123"]
    require(j["start"]=="1831/50" and [v[-1] for v in (j["value"],j["slope"],j["powers"][-1])]==z["marked_upper"]
            and j["ranks"]["7"][1]==-2908973342 and z["edge8_lower"]==[47015590,84675],"marked sign at all ranks from seven")
    require([x["other83_upper20"],x["other84_20"][1],x["other85_20"][1]]+
            [x["phase"][k][1] for k in ("T20","sixth20","seventh20")]==z["loop_upper"]
            and y["rank"]==[12343,10078,7807,5520,3187,1,1] and x["sixth_rank"][0]==1470,"separate signs and derivative tests")
    return ([b/"primal_prices.hpp"]+[b/(v+e) for v in ("nonplanar_merge","primal_prices","marked_prices","loop_split","loop_seven")
            for e in (".json",".py",".md")]+[REV/(n+e) for e in (".json",".py",".md")])


def verify_positive_fifteen():
    a,b=ROOT/"explore/sugra-11d-qme/curvature-coupling/third-order/uniqueness",ROOT/"explore/sugra-11d-qme/curvature-coupling/even-weights"
    n="2026-12-14-positive"
    x,y,r=read(a/"positive.json"),read(b/"fifth.json"),read(REV/(n+".json"))
    require(x["profiles"]==182 and x["twelve_in"]["rank"]==334 and x["twelve_out"]["rank"]==1953
            and x["relative_upper"]["15"]==29094 and r["rows"]["15"]==[12807,16236,2338]
            and len(r["samples"])==2 and r["cap"]<r["prime"],"positive letters and adjacent minors")
    require(len(y["exterior"])==5 and y["four_forms"]==[0,0,0],"mass-five tangents")
    return [a/f for f in ("positive.cpp","positive2.txt","positive3.txt")]+[p/(s+e)
            for p,s in ((a,"positive"),(b,"fifth"),(REV,n)) for e in (".md",".py",".json")]


def verify_twelve_triangle():
    b=ROOT/"explore/circuit-general/bulk3-angular"
    u,v=read(b/"arms.json"),read(b/"arms_rational.json")
    n="2026-12-14-"
    a,t=read(REV/(n+"z5-arms.json")),read(REV/(n+"arms-rational.json"))
    require(len(u["graphs"])==len(a["topology"])==12 and u["graphs"].keys()==a["topology"].keys()
            and len(u["failures"])==6 and sum(u["degree_counts"].values())==554
            and len(u["active_successes"])==len(a["padding"])==62,"doubled triangle counts")
    require(v["successes"]==t["successes"]==141 and len(v["tests"])==t["nonics"]+t["rational"]==101
            and t["census"]==u["six"] and sum(t["census"].values())==8008,"rational common six-sets")
    return [p/(f+e) for p,f in ((b,"arms"),(b,"arms_rational"),(REV,n+"z5-arms"),(REV,n+"arms-rational"))
            for e in (".md",".json",".py")]


def verify_flux_growth():
    b=ROOT/"explore/twisted-holography-N4/symmetry"
    n="2026-12-14-flux-hits"
    x,y=read(b/"growth.json"),read(REV/(n+".json"))
    cases=[(g,k) for g in range(1,11) for k in range(2,g+2)]
    require([(v["genus"],v["hits"]) for v in x]==[tuple(t[:2]) for t in y]==cases
            and len(y)==len(x)==55 and all(Fraction(t[-1])!=0 for t in y),"angular tests")
    require(all(v["planar"]==2*v["genus"] and v["labels"]==v["planar"]+v["hits"]
                and Fraction(v["cofactor"])!=0 and v["subset"]<Fraction(v["attained"])<v["upper"]
                and Fraction(v["flux_voltage"])>0 for v in x),"five-dimensional witnesses")
    return [p/(a+e) for p,a in ((b,"growth"),(REV,n)) for e in (".md",".py",".json")]+[REV/"2026-12-14-one-hit.md"]


def verify_paired_faces():
    b=ROOT/"explore/five-d-cs-costello/order-six/paired-extra"
    def check_file(name):
        return read(REV/("2026-12-14-"+name+".json"))
    x=read(b/"extreme.json")
    e=read(b/"edge_layer.json")
    y=e["by_S5"]
    count=sum(x[s]["distinct"] for s in ("(6, 7, 14)","(9, 10, 13)","both_15"))
    require(count==36985 and len(x["moments"])==check_file("extreme")["moments"]==460
            and y["14"]+y["15"]==928 and e["moments"]==94 and len(check_file("edge-layer")["rows"])==6,
            "core 28 disjoint boundaries")
    i=read(b/"integer_wheel.json")
    j=check_file("integer-wheel")
    require(len(i["terms"])==190 and len(i["wheels"])==114 and i["coefficients"][:2]==j["combined"]
            and j["ordered"]==276672,"integer wheel integration")
    p=read(b/"prism.json")
    q=check_file("prism-wheel")
    z=read(b/"prism_lower.json")
    c=read(b/"prism_bound.json")
    require(p["value"]==q["value"] and q["paths"]==3260544 and p["distinct"]==q["wheels"]==492
            and z["accepted"]==len(z["terms"])==167 and len(z["remaining"])==41 and z["total"]==208
            and z["wheels"]=={"3":283,"4":18559} and c[1][0]>0 and c[2][1]<0,"prism and complete face signs")
    require(count+y["14"]+y["15"]+len(read(b/"mixed_wheel.json")["terms"])+len(i["terms"])+z["accepted"]==38336,
            "distinct integrated monomials across the four cores")
    return ([b.parent/"README.md",b/"extreme.cpp",b/"prism_bound.cpp"]
            +[b/(n+e) for n in ("extreme","edge_layer","integer_wheel","prism","prism_lower","prism_bound")
              for e in (".md",".json",".py")]
            +[REV/("2026-12-14-"+n+e) for n in ("extreme","integer-wheel","edge-layer","prism-wheel")
              for e in (".md",".json",".py")])


def verify_prism_fold():
    b=ROOT/"explore/five-d-cs-costello/order-six/paired-extra"
    z=read(b/"prism_fold.json")
    t=z["tests"]
    require([r[0] for r in t]==[0,33,71,181] and t[0][2]<0 and t[1][1]>0 and t[2][1]>0 and t[3][2]<0
            and all(lo<=hi for s,lo,hi in t),"two simple positive roots on core 59")
    a=z["bounds"]
    require(a[0][1]<0 and a[1][0]>0 and a[2][1]<0 and z["folded"]==780 and z["bounded"]==175
            and z["wheels"]=={"3":68,"4":925} and (z["margin"],z["gap"],z["order"])==(4,12,3),
            "signed five-vertex bounds")
    return [b/("prism_fold."+e) for e in ("md","json","py","cpp")]


def assessment():
    baseline = read(BASE)
    for name, expected in baseline["evidence_sha256"].items():
        require(digest(ROOT / name) == expected, name)
    scores = {k: Fraction(v) for k, v in baseline["row_scores"].items()}
    before = sum(scores.values())
    require(len(scores) == 18 and before == Fraction(baseline["after_total"]) == Fraction(187, 2),
            "Earlier ledger")
    evidence = [BASE] + verify_lift() + verify_currents() + verify_three_stars() + verify_plane()
    evidence += verify_span() + verify_six_d() + verify_tetrahedra() + verify_ten_d()
    evidence += verify_towers() + verify_bulk_angular()
    evidence += verify_continuations() + verify_exchange() + verify_minimal()
    evidence += verify_six_vertex()
    evidence += verify_twistor()
    evidence += verify_cuts()
    evidence += verify_even_arms() + verify_further_contacts()
    evidence += verify_quantum_brane()
    evidence += verify_diamonds()
    evidence += verify_high_four()
    evidence += verify_square_chains()
    evidence += verify_one_flavour()
    evidence += verify_parallel()
    evidence += verify_two_links()
    evidence += verify_rigidity()
    evidence += verify_crossing_four()
    evidence += verify_counterterm_weights()
    evidence += verify_repeated()
    evidence += verify_swap()
    evidence += verify_identity()
    evidence += verify_angular_tables()
    evidence += verify_wagner_320()
    evidence += verify_variation()
    evidence += verify_bending()
    evidence += verify_double_stars()
    evidence += verify_constant_rank()
    evidence += verify_persistence()
    evidence += verify_fixed_slots()
    evidence += verify_central_product()
    evidence += verify_mass_eight()
    evidence += verify_additional_stars()
    evidence += verify_negative_rows()
    evidence += verify_curvature_pairing()
    evidence += verify_density_recursion()
    evidence += verify_ordered_links()
    evidence += verify_compact_comparison()
    evidence += verify_signed_wagner()
    evidence += verify_classical_twist()
    evidence += verify_relative_fifteen()
    evidence += verify_ordered_reductions()
    evidence += verify_physical_eight()
    evidence += verify_five_spokes()
    evidence += verify_k5_three()
    evidence += verify_tensor_six()
    evidence += verify_annular()
    evidence += verify_punctured_annulus()
    evidence += verify_horizontal()
    evidence += verify_half_plane()
    evidence += verify_paired_rank()
    evidence += verify_aligned()
    evidence += verify_strict_primitive()
    evidence += verify_streamed_periods()
    evidence += verify_third_paper()
    evidence += verify_half_plane_five()
    evidence += verify_handle()
    evidence += verify_half_plane_cuts()
    evidence += verify_prism_words()
    evidence += verify_transverse_probe()
    evidence += verify_four_inputs()
    evidence += verify_five_paper()
    evidence += verify_single_ghost()
    evidence += verify_unmarked()
    evidence += verify_unaligned()
    evidence += verify_rational_poles()
    evidence += verify_first_level()
    evidence += verify_bipartite()
    evidence += verify_signed_spoke()
    evidence += verify_fusion_general()
    evidence += verify_planar_nine()
    evidence += verify_protected_actions()
    evidence += verify_wilson_hyperlogs()
    evidence += verify_triangle_recursion()
    evidence += verify_simultaneous()
    evidence += verify_current195()
    evidence += verify_uniform_lifts()
    evidence += verify_triangle_envelope()
    evidence += verify_normal_brackets()
    evidence += verify_axis_filter()
    evidence += verify_ward_tower()
    evidence += verify_current289()
    evidence += verify_mixed_rings()
    evidence += verify_ward_seven()
    evidence += verify_joined_disks()
    evidence += verify_spin_six()
    evidence += verify_shears()
    evidence += verify_level_eight()
    evidence += verify_sign_chambers()
    evidence += verify_special_fourth()
    evidence += verify_ordered_sign()
    evidence += verify_second_paper()
    evidence += verify_share_ranks()
    evidence += verify_hermite()
    evidence += verify_share_series()
    evidence += verify_cartan_insertions()
    evidence += verify_marked_trees()
    evidence += verify_abelian_tadpoles()
    evidence += verify_ghost_ideal()
    evidence += verify_level_ten()
    evidence += verify_six_soft()
    evidence += verify_universal_slots()
    evidence += verify_path_and_three()
    evidence += verify_mixing()
    evidence += verify_rank_six_tables()
    evidence += verify_cycle_paper()
    evidence += verify_current190()
    evidence += verify_rank_six_shift()
    evidence += verify_finite_endpoint()
    evidence += verify_current358()
    evidence += verify_dipole_and_bipolar()
    evidence += verify_dipole_coupling()
    evidence += verify_cartan_star()
    evidence += verify_marked_replacements()
    evidence += verify_core_and_sweep()
    evidence += verify_degree_three_level()
    evidence += verify_five_mark_integrals()
    evidence += verify_core_tripod()
    evidence += verify_orbit_ranks()
    evidence += verify_network_all()
    evidence += verify_four_lengths()
    evidence += verify_sharp_poles()
    evidence += verify_degree_three_d4()
    evidence += verify_support_minimum()
    evidence += verify_adjacent_pairs()
    evidence += verify_degree_three_six()
    evidence += verify_triangle_six()
    evidence += verify_direct_currents()
    evidence += verify_outer_periods()
    evidence += verify_current204()
    evidence += verify_spatial_ladders()
    evidence += verify_marked_angles()
    evidence += verify_response_fibers()
    evidence += verify_common_angles()
    evidence += verify_cartan_ninth()
    evidence += verify_source_completion()
    evidence += verify_spin_eleven()
    evidence += verify_current288()
    evidence += verify_minimal_words()
    evidence += verify_cartan_ten()
    evidence += verify_ghost_period()
    evidence += verify_one_ratio()
    evidence += verify_prism75()
    evidence += verify_remaining_shapes()
    evidence += verify_distinct_paths()
    evidence += verify_unit_tags()
    evidence += verify_twelve_direct()
    evidence += verify_twistor_first()
    evidence += verify_product_threshold()
    evidence += verify_reflected_stars()
    evidence += verify_auxiliary_frame()
    evidence += verify_paired_triangles()
    evidence += verify_mixed_entries()
    evidence += verify_affine_image()
    evidence += verify_elliptic_coverage()
    evidence += verify_dual_stars()
    evidence += verify_signed_inner()
    evidence += verify_current_descent()
    evidence += verify_twistor_wheels()
    evidence += verify_two_bridges()
    evidence += verify_cubebranches()
    evidence += verify_cayley()
    evidence += verify_initial_and_real()
    evidence += verify_local_descent()
    evidence += verify_three_star()
    evidence += verify_odd_tetra()
    evidence += verify_cubeone()
    evidence += verify_cube_first()
    evidence += verify_bulk_probe()
    evidence += verify_triangle_three()
    evidence += verify_primeproof()
    evidence += verify_complete_tetrahedral_first()
    evidence += verify_pathsplan()
    evidence += verify_markedbound()
    evidence += verify_planhulls()
    evidence += verify_vel_edge()
    evidence += verify_contact_length()
    evidence += verify_two_center_packing()
    evidence += verify_disk_edges()
    evidence += verify_contact_weights()
    evidence += verify_planar_variation()
    evidence += verify_cube_298_integral()
    evidence += verify_spectator_symbols()
    evidence += verify_disk_signs()
    evidence += verify_six_forks()
    evidence += verify_three_T()
    evidence += verify_classical_defect()
    evidence += verify_laplace_tail()
    evidence += verify_zigzag_first()
    evidence += verify_leading()
    evidence += verify_q_classes()
    evidence += verify_cut_height()
    evidence += verify_all_twistor_r1()
    evidence += verify_ring_pairing()
    evidence += verify_signed_tail_boundary()
    evidence += verify_two_zigzags()
    evidence += verify_dressing_formula()
    evidence += verify_sharp_dressing()
    evidence += verify_active_disk_poles()
    evidence += verify_integrated_fan()
    evidence += verify_twelve_irreducible_signs()
    evidence += verify_separation_and_rigidity()
    evidence += verify_mixed_zigzags()
    evidence += verify_coplanar_initial()
    evidence += verify_cycle_r1()
    evidence += verify_root_chains()
    evidence += verify_regular_action()
    evidence += verify_three_ghosts()
    evidence += verify_unrooted_disks()
    evidence += verify_two_ghosts()
    evidence += verify_quartic_signs()
    evidence += verify_ward_bridge()
    evidence += verify_six_disk_signs()
    evidence += verify_chord_height()
    evidence += verify_second_ward_triangle()
    evidence += verify_bare_ghosts()
    evidence += verify_marked_blocks_and_law()
    evidence += verify_triangle_first_and_exceptional_squares()
    evidence += verify_spoke_fractions()
    evidence += verify_square_opposite()
    evidence += verify_square_adjacent()
    evidence += verify_turn_chains()
    evidence += verify_triangle_scalar()
    evidence += verify_prism_wilson()
    evidence += verify_complete_four_spokes()
    evidence += verify_wilson_bipartite()
    evidence += verify_lift64()
    evidence += verify_one_z_square()
    evidence += verify_joint_turns()
    evidence += verify_chain_schur()
    evidence += verify_wilson_poles()
    evidence += verify_supports_size_five()
    evidence += verify_symmetric_period()
    evidence += verify_mark_root_profiles()
    evidence += verify_second_five_spokes()
    evidence += verify_wilson_all_jets()
    evidence += verify_repeat_chords()
    evidence += verify_wilson_derivative_families()
    evidence += verify_marked_link_integrations()
    evidence += verify_terminal_periods()
    evidence += verify_ordered_systems()
    evidence += verify_complete_five_spokes()
    evidence += verify_dipole_111_112()
    evidence += verify_one_matrix()
    evidence += verify_signed_orders()
    evidence += verify_order_four_jets()
    evidence += verify_original_labels()
    evidence += verify_signed1095()
    evidence += verify_terminal_blocks()
    evidence += verify_radial_insertion()
    evidence += verify_factorial_lift()
    evidence += verify_complete_direction_lists()
    evidence += verify_terminal_pair()
    evidence += verify_twistor_auxiliary_overlap()
    evidence += verify_path_taylor()
    evidence += verify_nonincident_triangles()
    evidence += verify_regular_flux_extension()
    evidence += verify_commuting_currents()
    evidence += verify_riesz_mesh()
    evidence += verify_two_terminal_horn_forms()
    evidence += verify_integrated_charges()
    evidence += verify_affine_all()
    evidence += verify_cartan_ball()
    evidence += verify_finite_wilson()
    evidence += verify_chain_radial()
    evidence += verify_sphere6()
    evidence += verify_first_scalar()
    evidence += verify_three_end_squares()
    evidence += verify_slope6()
    evidence += verify_forward_heat()
    evidence += verify_paired87()
    evidence += verify_open_spectrum()
    evidence += verify_ward_heat()
    evidence += verify_curve_h()
    evidence += verify_units_146_151()
    evidence += verify_gauge_ward()
    evidence += verify_closed_leg()
    evidence += verify_disk_marks()
    evidence += verify_mixed_ward()
    evidence += verify_signed_pentagon()
    evidence += verify_atlas32()
    evidence += verify_riesz_sign()
    evidence += verify_mixed_curves()
    evidence += verify_bound97()
    evidence += verify_cubetensor()
    evidence += verify_unit130()
    evidence += verify_lowclosed()
    evidence += verify_second_sphere()
    evidence += verify_rankcube()
    evidence += verify_pressure()
    evidence += verify_switches()
    evidence += verify_side9()
    evidence += verify_cotcap()
    evidence += verify_rank_prices()
    evidence += verify_spokes_nine()
    evidence += verify_degree_one()
    evidence += verify_all_chambers()
    evidence += verify_simultaneous_networks()
    evidence += verify_four_paths()
    evidence += verify_strand_four()
    evidence += verify_seventh_sign()
    evidence += verify_direct_fifteen()
    evidence += verify_strand_paths()
    evidence += verify_all_heat_orders()
    evidence += verify_merged_three()
    evidence += verify_gamma_initial()
    evidence += verify_affine_flat()
    evidence += verify_z5_both()
    evidence += verify_path_groups()
    evidence += verify_displacements()
    evidence += verify_projective_marks()
    evidence += verify_rank_systems()
    evidence += verify_elliptic_displacement()
    evidence += verify_joint_failures()
    evidence += verify_six_conditional()
    evidence += verify_pair_orbits()
    evidence += verify_global_bcov()
    evidence += verify_undeformed_face()
    evidence += verify_reflected()
    evidence += verify_mixed_wheel()
    evidence += verify_puncture_quantum()
    evidence += verify_smooth_vacuum()
    evidence += verify_four_finals()
    evidence += verify_21_graphs()
    evidence += verify_odd_ends()
    evidence += verify_all_marked()
    evidence += verify_positive_fifteen()
    evidence += verify_twelve_triangle()
    evidence += verify_flux_growth()
    evidence += verify_paired_faces()
    evidence += verify_prism_fold()
    increments = {"B1": Fraction(1,4), "A1": Fraction(23,64), "A2": Fraction(53,64),
                  "B4": Fraction(1,16), "B2": Fraction(37,128), "A3": Fraction(127,256),
                  "B5": Fraction(3071,8192), "B6": Fraction(1535,2048), "C4": Fraction(1), "A4": Fraction(511,2048), "D1": Fraction(1,8), "D2": Fraction(1,4), "D3": Fraction(5,8)}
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
