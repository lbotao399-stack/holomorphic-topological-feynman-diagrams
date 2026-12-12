"""Assemble every historical twistor value, retaining its original source data."""
from argparse import ArgumentParser
import csv
from fractions import Fraction
import io
import json

from complete import HERE, census, input_cases


def channels(values):
    return {str(weight):str(Fraction(values.get(str(weight),0))) for weight in (0,3,5,7)}


def build(previous_only=False):
    original,previous = census()
    inputs = {index:(graph,sources) for family,index,graph,sources in input_cases()
              if family == "twistor"}
    records = {}
    def add(index,values,evidence):
        value = channels(values)
        if index in records:
            if records[index]["channels"] != value:
                raise ArithmeticError("Independent historical value records disagree.")
            records[index]["certificates"].append(evidence)
            return
        graph,sources = inputs[index]
        full = sources + [[-sum(vector[j] for vector in sources) for j in range(3)]]
        records[index] = {"index":index,"classification":original[index]["cls"],
                          "core":original[index]["core"],
                          "original_edges":list(map(list,graph.edges)),
                          "full_balanced_sources":full,"channels":value,
                          "certificates":[evidence]}
    sp_path = HERE.parent / "five-loop-twistor-sp/kernels.json"
    sp = json.loads(sp_path.read_text())
    if {row["index"] for row in sp} != {i for i,row in enumerate(original) if row["cls"] == "SP"}:
        raise ArithmeticError("The original series-parallel census has changed.")
    historical = {row["idx"]:row for row in [json.loads(line) for line in
                  (HERE.parent / "fiveloop/d3_sp_twistor.jsonl").read_text().splitlines()]}
    for row in sp:
        prior = historical[row["index"]]["K"]
        if not prior.startswith("FAILED ") and Fraction(row["K"]) != Fraction(prior):
            raise ArithmeticError("A series-parallel kernel differs from its earlier independent calculation.")
        add(row["index"],{"0":row["K"]},"../five-loop-twistor-sp/kernels.json")
    for path in sorted((HERE.parent / "five-loop-twistor-polynomial").glob("bare_*.json")):
        row = json.loads(path.read_text())
        if original[row["index"]]["cls"] != "B":
            raise ArithmeticError("A polynomial-chart case has left its original class.")
        add(row["index"],{"0":row["bare"]},"../five-loop-twistor-polynomial/"+path.name)
    zero_path = HERE.parent / "fiveloop/source_rank/density_certificates.jsonl"
    for line in zero_path.read_text().splitlines():
        row = json.loads(line)
        if row["family"] == "twistor" and row["density_status"] == "zero":
            graph,sources = inputs[row["index"]]
            if row["edges"] != list(map(list,graph.edges)) or row["sources"] != sources:
                raise ArithmeticError("A zero-density certificate uses different original inputs.")
            add(row["index"],{},"../fiveloop/source_rank/density_certificates.jsonl")
    for index in (56,58,83,245,437):
        directory = "twistor-linear-height" if index == 58 else "twistor-wheel-periods"
        path = HERE.parent / directory / f"case_{index:03}.json"
        row = json.loads(path.read_text())
        if row["original_edges"] != list(map(list,inputs[index][0].edges)):
            raise ArithmeticError("A previous non-SP kernel changed the original graph.")
        sources = inputs[index][1]
        full = sources + [[-sum(vector[j] for vector in sources) for j in range(3)]]
        archived_sources = row.get("full_balanced_sources",row.get("sources"))
        if archived_sources not in (sources,full):
            raise ArithmeticError("A previous non-SP kernel changed the historical sources.")
        add(index,row["channels"],f"../{directory}/{path.name}")
    if set(records) != previous:
        raise ArithmeticError("The independently gathered previous census does not contain exactly136 entries.")
    if not previous_only:
        for path in sorted((HERE / "cases").glob("case_[0-9][0-9][0-9].json")):
            row = json.loads(path.read_text())
            if row["index"] in previous:
                raise ArithmeticError("A new case duplicates an already credited kernel.")
            graph,sources = inputs[row["index"]]
            full = sources + [[-sum(vector[j] for vector in sources) for j in range(3)]]
            if row["original_edges"] != list(map(list,graph.edges)) or row["full_balanced_sources"] != full:
                raise ArithmeticError("A new kernel changed the original graph or full balanced sources.")
            add(row["index"],row["channels"],"cases/"+path.name)
    return [records[index] for index in sorted(records)]


def csv_table(records):
    output = io.StringIO(newline="")
    writer = csv.writer(output,lineterminator="\n")
    writer.writerow(("original_index","classification","core","rational","zeta3","zeta5","zeta7"))
    for row in records:
        writer.writerow((row["index"],row["classification"],row["core"],
                         *(row["channels"][str(weight)] for weight in (0,3,5,7))))
    return output.getvalue()


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    parser.add_argument("--check-previous",action="store_true")
    args = parser.parse_args()
    records = build(previous_only=args.check_previous)
    if args.check_previous:
        print("All136 previously evaluated or zero original kernels have explicit matching records.")
    else:
        if len(records) != 555 or [row["index"] for row in records] != list(range(555)):
            raise ArithmeticError(f"The original table is not complete: {len(records)}/555 values are present.")
        json_path,csv_path = HERE / "kernels.json",HERE / "kernels.csv"
        csv_contents = csv_table(records)
        if args.write:
            json_path.write_text(json.dumps(records,indent=2)+"\n")
            csv_path.write_text(csv_contents)
        elif records != json.loads(json_path.read_text()) or csv_contents != csv_path.read_text():
            raise ArithmeticError("The full historical kernel table differs from its certificates.")
        print("Every original twistor value is present:555/555, with explicit rational zeta coefficients.")
