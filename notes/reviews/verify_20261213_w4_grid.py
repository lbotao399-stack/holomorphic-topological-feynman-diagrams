"""Reconstruct twistor graphs 433 and 434 on the full positive grid, read-only."""
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from math import prod
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASE = ROOT / "explore/circuit-general/twistor-completion"
sys.path.insert(0, str(BASE))
import complete
from joint_denominator import coefficient_certificate
from inspection import scalar_control


def check_case(index, graph, sources):
    reduction = complete.SeriesReduction(graph, sources)
    certificate = coefficient_certificate(reduction)
    plan = complete.reciprocal_plan(reduction)
    with redirect_stdout(sys.stderr):
        values, primes = complete.reconstruct(reduction, certificate, threads=2)
    path = BASE / "cases" / f"case_{index:03}.json"
    archive = json.loads(path.read_text())
    packed = gzip.decompress(path.with_suffix(".txt.gz").read_bytes())
    if complete.encode(values) != packed or prod(primes) <= 2 * int(certificate["coefficient_bound"]):
        raise ArithmeticError("Integer reconstruction mismatch or insufficient modulus.")
    with redirect_stdout(sys.stderr):
        record = complete.inspect(index, reduction, values, primes, certificate=certificate)
    if record != archive or record["core"] != "W4" or record["period_pole"] != 8:
        raise ArithmeticError("Receipt or wheel family mismatch.")
    # Every nonzero term via per5, in addition to the archive's 31 probes.
    powers = plan.period_powers(plan.exponents())
    total = Counter()
    count = 0
    for value, alpha in zip(values, powers, strict=True):
        if value:
            count += 1
            for key, scalar in scalar_control(plan.core_edges, tuple(map(int, alpha)), 8).items():
                weight = 0 if key == "1" else int(key[1:])
                total[weight] += value * Fraction(scalar)
    channels = {str(w): str(v / certificate["denominator"]) for w, v in sorted(total.items()) if v}
    if channels != record["channels"] or count != record["nonzero_coefficients"]:
        raise ArithmeticError("Full independent period sum mismatch.")
    return {"graph": index, "nodes_per_prime": len(values), "primes": primes,
            "modulus": str(prod(primes)), "bound": certificate["coefficient_bound"],
            "denominator": certificate["denominator"], "integer_sha256": sha256(packed).hexdigest(),
            "full_receipt_equal": True, "scalar_terms_checked": count, "channels": channels}


if __name__ == "__main__":
    inputs = {i: (g, s) for family, i, g, s in complete.input_cases() if family == "twistor"}
    cases = [check_case(i, *inputs[i]) for i in (433, 434)]
    print(json.dumps(cases, indent=2))
