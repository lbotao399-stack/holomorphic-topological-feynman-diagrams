"""Compare batched and unsplit complete reductions of all 74 known Z5 periods."""

from argparse import ArgumentParser
from hashlib import sha256
from math import factorial, prod
from pathlib import Path
from tempfile import TemporaryDirectory
import json

import sympy as sp

from verify_recursive import check_patch
from batch_scalar import aggregate_expression, constrain_sort_buffers, reduce_batches
from four_loop import FourLoopCut, rational, read_vectors


HERE = Path(__file__).resolve().parent


def verify(executable, forcer, folder):
    archived_path = HERE.parent / "fiveloop/tables/Z5_q3.json"
    archived = json.loads(archived_path.read_text())
    reference = json.loads((HERE / "z5_reduction.json").read_text())
    check_patch(forcer, reference["toolchain"]["forcer_sources_sha256"])
    engine = FourLoopCut(archived["edges"], 0, folder, executable, forcer,
                         timeout=600, diamond_method=1, triangle_method=1)
    constrain_sort_buffers(engine)
    engine.discover_basis()
    q = int(archived["q"])
    expected = 0
    items = []
    for index, (powers, channels) in enumerate(archived["values"]):
        if len(powers) != len(archived["edges"]) or sum(powers) != 5 * q:
            raise ArithmeticError("The complete reference period is not homogeneous.")
        weight = (-1)**index * (1 + index % 7)
        items.append((tuple(powers[1:]), weight * prod(factorial(a - 1) for a in powers)))
        expected += weight * sum(sp.Rational(coefficient) * sp.sympify(label)
                                 for label, coefficient in channels.items())
    items.sort()
    denominator = factorial(q - 1)
    combined, receipt = reduce_batches(engine, items, denominator, 11,
                                         Path(folder) / "batches.json",
                                         {"original_table_sha256": sha256(archived_path.read_bytes()).hexdigest()})
    if not receipt["complete_master_vector"] or len(items) != 74:
        raise ArithmeticError("The complete 74-period comparison was not reduced.")
    unsplit = read_vectors(engine.run("all_74_unsplit", [
        (0, aggregate_expression(engine, items, denominator))])).get(0, {})
    for master in combined.keys() | unsplit.keys():
        left = rational(combined[master]) if master in combined else 0
        right = rational(unsplit[master]) if master in unsplit else 0
        if left != right:
            raise ArithmeticError("Batching changed a complete rational master coefficient.")
    value, depth = engine.evaluate_row(combined, q - 2)
    if sp.expand(value - expected) != 0:
        raise ArithmeticError("The full batched finite value differs from the exact scalar table.")
    sources = (Path(__file__), HERE / "batch_scalar.py", HERE / "batch-form.set",
               HERE / "four_loop.py", archived_path)
    return {"pass": True, "original_scalar_periods": 74,
            "complete_batches": receipt["total_batches"],
            "complete_unsplit_master_vector_equal": True,
            "independent_scalar_table_combination_equal": True,
            "complete_master_coefficient_pole_order": depth,
            "value": str(value), "toolchain": engine.provenance,
            "full_original_kernels_added": 0,
            "source_sha256": {str(path.relative_to(HERE.parent)): sha256(path.read_bytes()).hexdigest()
                              for path in sources}}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--form", type=Path, required=True)
    parser.add_argument("--forcer", type=Path, required=True)
    parser.add_argument("--workdir", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.workdir:
        data = verify(args.form.resolve(), args.forcer.resolve(), args.workdir)
    else:
        with TemporaryDirectory(prefix="htk-original-batch-control-") as folder:
            data = verify(args.form.resolve(), args.forcer.resolve(), folder)
    target = HERE / "batch_verification.json"
    content = json.dumps(data, indent=2, sort_keys=True) + "\n"
    if args.write:
        target.write_text(content)
    elif target.read_text() != content:
        raise ArithmeticError("The complete batch comparison receipt changed.")
    print(content, flush=True)


if __name__ == "__main__":
    main()
