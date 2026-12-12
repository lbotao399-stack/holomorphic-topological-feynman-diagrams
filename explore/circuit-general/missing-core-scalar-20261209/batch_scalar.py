"""Bound memory by partitioning the complete original scalar contraction.

Every original scalar orbit is assigned to exactly one consecutive batch.
The complete rational master coefficients are added before dimension
transport or Laurent expansion.  A partial batch archive is never a value.
"""

from argparse import ArgumentParser
from hashlib import sha256
from math import lcm
from pathlib import Path
import gzip
import json

import complete_cases
import original
from four_loop import FIELD, FourLoopCut, rational, read_vectors


HERE = Path(__file__).resolve().parent


def constrain_sort_buffers(engine):
    """Use exact external sorting with a small, explicitly hashed buffer file."""
    source = HERE / "batch-form.set"
    target = engine.folder / "form.set"
    content = source.read_bytes()
    if target.exists() and target.read_bytes() != content:
        raise ArithmeticError("The scalar work directory has a different FORM setup.")
    target.write_bytes(content)
    engine.provenance["form_setup_sha256"] = sha256(content).hexdigest()


def encode_rational(value):
    if not value:
        return ["0", "1"]
    numerator = list(reversed(value.numer().to_list()))
    denominator = list(reversed(value.denom().to_list()))
    scale = lcm(*(int(coefficient.denominator) for coefficient in numerator + denominator))

    def polynomial(coefficients):
        terms = []
        for power, coefficient in enumerate(coefficients):
            integer = int(coefficient.numerator) * (scale // int(coefficient.denominator))
            if not integer:
                continue
            term = str(abs(integer)) + (f"*ep^{power}" if power else "")
            terms.append(("-" if integer < 0 else "+") + term)
        return "".join(terms).lstrip("+") or "0"

    result = [polynomial(numerator), polynomial(denominator)]
    if rational(result) != value:
        raise ArithmeticError("Exact rational master serialization changed its value.")
    return result


def add_rows(rows):
    result = {}
    for row in rows:
        for master, pair in row.items():
            result[master] = result.get(master, FIELD.zero) + rational(pair)
    return {master: encode_rational(value) for master, value in sorted(result.items()) if value}


def aggregate_expression(engine, items, denominator):
    return "(" + "\n+".join(f"({integer})*{engine.propagators(powers)}"
                              for powers, integer in items) + f")/{denominator}"


def atomic_json(path, value):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def reduce_batches(engine, items, denominator, batch_size, manifest_path, identity,
                   max_new_batches=None):
    if batch_size < 1 or denominator < 1:
        raise ValueError("A positive batch size and denominator are required.")
    if not items or len({tuple(powers) for powers, _ in items}) != len(items):
        raise ValueError("The scalar contraction must contain distinct nonempty orbits.")
    if any(not integer for _, integer in items):
        raise ValueError("Zero scalar orbits must be removed before partitioning.")
    identity = {**identity, "toolchain": engine.provenance,
                "diamond_method": engine.diamond_method,
                "triangle_method": engine.triangle_method,
                "scalar_orbits": len(items), "denominator": str(denominator),
                "batch_size": batch_size,
                "complete_ordered_contraction_sha256": sha256(
                    json.dumps(items, separators=(",", ":")).encode()).hexdigest()}
    total_batches = (len(items) + batch_size - 1) // batch_size
    manifest = {"identity": identity, "total_batches": total_batches,
                "completed_batches": [], "complete_master_vector": False,
                "complete_original_kernel_evaluated": False}
    if manifest_path.exists():
        previous = json.loads(manifest_path.read_text())
        if previous["identity"] != identity or previous["total_batches"] != total_batches:
            raise ArithmeticError("A batch checkpoint belongs to different original data.")
    new_batches = 0
    rows = []
    covered = 0
    for index, start in enumerate(range(0, len(items), batch_size)):
        stop = min(start + batch_size, len(items))
        name = f"batch_{index:05}"
        cached = (engine.folder / (name + ".manifest.json")).exists()
        if max_new_batches is not None and new_batches >= max_new_batches and not cached:
            atomic_json(manifest_path, manifest)
            return None, manifest
        output = engine.run(name, [(0, aggregate_expression(engine, items[start:stop], denominator))],
                            statistics=True)
        parsed = read_vectors(output)
        if parsed.keys() - {0}:
            raise ArithmeticError("A scalar batch contains an unexpected independent tag.")
        row = parsed.get(0, {})
        engine.vector(row, 0)
        rows.append(row)
        covered += stop - start
        manifest["completed_batches"].append({
            "index": index, "first_orbit": start, "stop_orbit": stop,
            "scalar_orbits": stop - start,
            "form_input_sha256": sha256((engine.folder / (name + ".frm")).read_bytes()).hexdigest(),
            "form_output_sha256": sha256(output.encode()).hexdigest(),
            "complete_rational_master_row": row,
        })
        atomic_json(manifest_path, manifest)
        new_batches += not cached
        print(f"complete scalar batch {index+1}/{total_batches}; original orbits {covered}/{len(items)}",
              flush=True)
    if covered != len(items) or len(rows) != total_batches:
        raise ArithmeticError("The full original scalar contraction has incomplete coverage.")
    combined = add_rows(rows)
    engine.vector(combined, 0)
    manifest["complete_master_vector"] = True
    manifest["complete_rational_master_row"] = combined
    atomic_json(manifest_path, manifest)
    return combined, manifest


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--index", type=int, required=True, choices=complete_cases.UNRESOLVED)
    parser.add_argument("--polynomial", type=Path, required=True)
    parser.add_argument("--form", type=Path, required=True)
    parser.add_argument("--forcer", type=Path, required=True)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--cut", type=int, default=0)
    parser.add_argument("--batch-size", type=int, default=2048)
    parser.add_argument("--max-new-batches", type=int)
    parser.add_argument("--timeout", type=int, default=600)
    args = parser.parse_args()
    record = json.loads(gzip.decompress(args.polynomial.read_bytes()))
    if record["index"] != args.index:
        parser.error("The complete original polynomial has a different graph index.")
    controls = complete_cases.check(record)
    weights, denominator, automorphisms = original.aggregate(record, args.cut)
    engine = FourLoopCut(record["core_edges"], args.cut, args.workdir, args.form,
                         args.forcer, timeout=args.timeout,
                         diamond_method=1, triangle_method=1)
    constrain_sort_buffers(engine)
    engine.discover_basis()
    identity = {"index": args.index, "cut": args.cut, "q": record["q"],
                "original_polynomial_sha256": sha256(args.polynomial.read_bytes()).hexdigest(),
                "coefficient_and_original_density_controls": controls,
                "core_automorphisms": automorphisms}
    combined, manifest = reduce_batches(engine, sorted(weights.items()), denominator,
                                         args.batch_size, args.workdir / "batches.json", identity,
                                         args.max_new_batches)
    if combined is None:
        print("Partial exact master archive saved; original kernel remains unresolved.", flush=True)
        return
    value, depth = engine.evaluate_row(combined, record["q"] - 2)
    result = {"identity": manifest["identity"], "value": str(value),
              "complete_original_kernel_evaluated": True, "remaining_integrals": 0,
              "completed_batches": manifest["total_batches"],
              "complete_master_coefficient_pole_order": depth,
              "batch_receipt_sha256": sha256((args.workdir / "batches.json").read_bytes()).hexdigest()}
    atomic_json(args.workdir / "kernel.json", result)
    print(json.dumps(result, indent=2, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
