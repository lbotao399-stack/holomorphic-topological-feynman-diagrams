"""Check the exact recursive FORCER route against both archived scalar periods.

The pinned upstream source is recovered byte for byte by reversing precisely
one loop-variable correction.  The complete rational master vectors, not just
their finite values, are compared with the original default reduction.
"""

from argparse import ArgumentParser
from hashlib import sha256
from math import factorial, prod
from pathlib import Path
from tempfile import TemporaryDirectory
import json

import sympy as sp

from four_loop import FourLoopCut, rational
from verify import expected_value


HERE = Path(__file__).resolve().parent
OLD = b"    #if `$doloop'\n"
NEW = b"    #if `$`doloop''\n"


def check_patch(forcer, upstream_digest):
    digest = sha256()
    files = sorted([forcer / "forcer.h"] + [path for path in (forcer / "forcer").iterdir()
                                            if path.suffix in (".h", ".prc")])
    for path in files:
        data = path.read_bytes()
        if path.relative_to(forcer).as_posix() == "forcer/forcer-aux.h":
            start = data.index(b"#procedure triangleS1(")
            stop = data.index(b"#endprocedure", start)
            procedure = data[start:stop]
            if procedure.count(NEW) != 1 or OLD in procedure:
                raise ArithmeticError("The exact triangleS1 correction is absent or ambiguous.")
            data = data[:start] + procedure.replace(NEW, OLD) + data[stop:]
        digest.update(str(path.relative_to(forcer)).encode() + b"\0")
        digest.update(data)
    if digest.hexdigest() != upstream_digest:
        raise ArithmeticError("Reversing the one-line patch does not recover the pinned sources.")
    return digest.hexdigest()


def verify(executable, forcer, directory):
    archived = json.loads((HERE / "z5_reduction.json").read_text())
    original_digest = check_patch(forcer, archived["toolchain"]["forcer_sources_sha256"])
    engine = FourLoopCut(archived["edges"], archived["cut"], directory, executable,
                         forcer, timeout=3600, diamond_method=1, triangle_method=1)
    if engine.provenance["form_executable_sha256"] != archived["toolchain"]["form_executable_sha256"]:
        raise ArithmeticError("The FORM executable differs from the independent scalar archive.")
    basis = engine.discover_basis()
    if basis != archived["basis"]:
        raise ArithmeticError("The recursive ordinary basis or complete Gram insertion changed.")
    results = []
    for fixture in archived["periods"]:
        row = engine.period_rows([fixture["powers"]]).get(0, {})
        reference = fixture["master_row"]
        for master in row.keys() | reference.keys():
            actual_coefficient = rational(row[master]) if master in row else 0
            expected_coefficient = rational(reference[master]) if master in reference else 0
            if actual_coefficient != expected_coefficient:
                raise ArithmeticError("The complete recursive rational master vector changed.")
        actual, depth = engine.evaluate_row(row, fixture["q"] - 2)
        actual = sp.expand(actual * sp.Rational(
            prod(factorial(power - 1) for power in fixture["powers"]),
            factorial(fixture["q"] - 1)))
        if actual != expected_value(fixture["expected"]):
            raise ArithmeticError("The exact recursive scalar value changed.")
        results.append({"q": fixture["q"], "powers": fixture["powers"],
                        "value": str(actual), "complete_master_pole_order": depth,
                        "complete_rational_master_vector_equal": True})
        print(f"PASS complete recursive scalar at q={fixture['q']}: {actual}", flush=True)
    return {"pass": True, "toolchain": engine.provenance,
            "pinned_upstream_source_sha256": original_digest,
            "only_dependency_change": "triangleS1 loop test expands its existing doloop macro",
            "diamond_method": 1, "triangle_method": 1,
            "basis_and_every_gram_insertion_equal": True,
            "basis_masters": len(engine.masters), "scalar_periods": results,
            "complete_original_kernels_added": 0,
            "source_sha256": {path.name: sha256(path.read_bytes()).hexdigest()
                              for path in (Path(__file__), HERE / "four_loop.py",
                                           HERE / "z5_reduction.json")}}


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
        with TemporaryDirectory(prefix="htk-recursive-replay-") as directory:
            result = verify(args.form.resolve(), args.forcer.resolve(), directory)
    target = HERE / "recursive_verification.json"
    content = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.write:
        target.write_text(content)
    elif target.exists() and json.loads(target.read_text()) != result:
        raise ArithmeticError("The verified recursive receipt changed.")
    print("PASS pinned recursive reduction and complete scalar controls", flush=True)


if __name__ == "__main__":
    main()
