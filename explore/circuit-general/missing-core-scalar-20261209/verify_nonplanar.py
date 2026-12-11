"""Calibrate the graph-65 five-master cut on every archived level-three period."""

from argparse import ArgumentParser
from hashlib import sha256
from math import factorial, prod
from pathlib import Path
from tempfile import TemporaryDirectory
import json

import sympy as sp

from verify_recursive import check_patch
from batch_scalar import constrain_sort_buffers
from four_loop import FourLoopCut, read_vectors


HERE = Path(__file__).resolve().parent


def verify(executable, forcer, folder):
    table_path = HERE.parent / "fiveloop/tables/K33+e_q3.json"
    table = json.loads(table_path.read_text())
    baseline = json.loads((HERE / "z5_reduction.json").read_text())
    check_patch(forcer, baseline["toolchain"]["forcer_sources_sha256"])
    edges = table["edges"]
    degrees = {vertex: sum(vertex in edge for edge in edges)
               for vertex in {v for edge in edges for v in edge}}
    added_edges = [index for index, (u, v) in enumerate(edges)
                   if degrees[u] == degrees[v] == 4]
    if len(added_edges) != 1:
        raise ArithmeticError("The complete nonplanar core lost its distinguished added edge.")
    cut = added_edges[0]
    engine = FourLoopCut(edges, cut, folder, executable, forcer,
                         timeout=600, diamond_method=1, triangle_method=1)
    constrain_sort_buffers(engine)
    basis = engine.discover_basis()
    if len(engine.masters) != 5 or len(table["values"]) != 18:
        raise ArithmeticError("The full five-master or eighteen-period domain changed.")
    q = int(table["q"])
    terms = []
    for index, (powers, channels) in enumerate(table["values"]):
        if sum(powers) != 5*q or len(powers) != len(edges):
            raise ArithmeticError("An original scalar period is not homogeneous.")
        ordered = [powers[edge] for edge in engine.order]
        normalization = sp.Rational(prod(factorial(a-1) for a in powers), factorial(q-1))
        terms.append((index, f"({normalization})*({engine.propagators(ordered[1:])})"))
    reduced = read_vectors(engine.run("all_eighteen_original_periods", terms))
    checks = []
    for index, (powers, channels) in enumerate(table["values"]):
        value, depth = engine.evaluate_row(reduced.get(index, {}), q-2)
        reference = sum(sp.Rational(coefficient)*sp.sympify(label)
                        for label, coefficient in channels.items())
        if sp.expand(value-reference) != 0:
            raise ArithmeticError("A complete original nonplanar period changed.")
        checks.append({"powers": powers, "value": str(value),
                       "combined_master_coefficient_pole_order": depth})
        print(f"Complete nonplanar scalar period {index+1}/18 passed.", flush=True)
    unit_row = read_vectors(engine.run("unit_power_period", [
        (0, engine.propagators([1]*(len(edges)-1)))])).get(0, {})
    unit_value, unit_depth = engine.evaluate_row(unit_row, 0)
    if sp.expand(unit_value-36*sp.Symbol("z3")**2) != 0:
        raise ArithmeticError("The original dimension-four product period changed.")
    sources = [Path(__file__), HERE / "four_loop.py", HERE / "batch-form.set", table_path]
    return {"pass": True, "edges": edges, "cut": cut,
            "complete_original_level_three_periods": checks,
            "ordinary_basis_and_gram_insertions": basis,
            "unit_power_period": str(unit_value),
            "unit_power_master_coefficient_pole_order": unit_depth,
            "toolchain": engine.provenance,
            "source_sha256": {str(path.relative_to(HERE.parent)): sha256(path.read_bytes()).hexdigest()
                              for path in sources},
            "full_original_kernels_added": 0}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--form", type=Path, required=True)
    parser.add_argument("--forcer", type=Path, required=True)
    parser.add_argument("--workdir", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.workdir:
        result = verify(args.form.resolve(), args.forcer.resolve(), args.workdir)
    else:
        with TemporaryDirectory(prefix="htk-nonplanar-cut-control-") as folder:
            result = verify(args.form.resolve(), args.forcer.resolve(), folder)
    content = json.dumps(result, indent=2, sort_keys=True) + "\n"
    target = HERE / "nonplanar_verification.json"
    if args.write:
        target.write_text(content)
    elif target.read_text() != content:
        raise ArithmeticError("The complete nonplanar reference receipt changed.")
    print("All eighteen nonplanar periods and the unit-power product period agree.", flush=True)


if __name__ == "__main__":
    main()
