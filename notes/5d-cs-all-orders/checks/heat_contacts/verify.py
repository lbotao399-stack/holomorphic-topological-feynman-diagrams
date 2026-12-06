"""Replay and compare the saved heat-contact certificate."""

import argparse
import json
from pathlib import Path

import component_integral
import covariance
import position
import wick


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="refresh the certificate")
    args = parser.parse_args()
    target = Path(__file__).resolve().parents[2] / "verification" / "heat_contacts.json"
    results = {
        "radial_primitive": covariance.check_radial(),
        "covariance": {name: covariance.audit(name) for name in wick.GRAPHS},
        "component_wick": {name: wick.audit(name) for name in wick.GRAPHS},
        "position_integrals": {name: position.audit(name) for name in ("133", "223")},
        "original_laplacian_probe": component_integral.audit(),
    }
    text = json.dumps(results, sort_keys=True, indent=2) + "\n"
    if args.write:
        target.write_text(text, encoding="utf-8")
    elif text != target.read_text(encoding="utf-8"):
        raise ArithmeticError("Saved heat-contact certificate differs from the replay.")
    for name in wick.GRAPHS:
        comparisons = sum(row["terms"] for row in results["component_wick"][name])
        contractions = sum(
            row["ward_components"] for row in results["covariance"][name]
        )
        print(
            f"{name}: {comparisons} signed component terms, {contractions} contraction equations"
        )
    for name, result in results["position_integrals"].items():
        print(
            f"{name}: seven symbolic marks, integrated coefficient {result['raw_coefficient']}"
        )
    print(
        "Original grounded-Laplacian probe: tree and fourteen marked components agree."
    )


if __name__ == "__main__":
    main()
