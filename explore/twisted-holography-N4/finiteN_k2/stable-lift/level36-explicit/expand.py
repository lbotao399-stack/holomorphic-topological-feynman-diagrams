"""Complete stable level-36 descent, or explicit resource failure.

Unfinished columns are never returned as representatives. The optional limit
is a caller resource budget, not a mathematical truncation.
"""

import argparse
import gzip
import json
from pathlib import Path
import time

from canonical_homotopy import ExpansionLimit, homotopy
from descent import classical, endpoint, trace_chain
from polarized import delta, extend
from primary import centered_level_36


def run(k=18, max_terms=None, max_columns=None):
    columns = [trace_chain(centered_level_36())]
    started = time.monotonic()
    print(json.dumps({"column": 0, "terms": len(columns[0])}), flush=True)
    while True:
        residual = {key: -value for key, value in classical(columns[-1]).items()}
        if not residual:
            return columns
        if max_columns is not None and len(columns) > max_columns:
            raise ExpansionLimit("caller column budget reached before terminal closure")
        n = len(next(iter(residual))[0])
        assert k >= n
        assert not endpoint(residual, delta, k, 2)
        initial = dict(residual)
        column = {}
        for y_degree in range(n):
            block = {key: value for key, value in residual.items()
                     if key[2].count("y") == y_degree}
            print(json.dumps({"column": len(columns), "y_degree": y_degree,
                              "input_terms": len(block), "remaining_terms": len(residual),
                              "elapsed_seconds": time.monotonic() - started}), flush=True)
            row = homotopy(block, k, max_terms)
            image = endpoint(row, delta, k, 2)
            extend(column, row)
            extend(residual, image, -1)
            if any(key[2].count("y") <= y_degree for key in residual):
                raise ArithmeticError("a completed endpoint degree has a nonzero residual")
            if max_terms is not None and max(len(residual), len(column)) > max_terms:
                raise ExpansionLimit(f"complete residual/column sizes {len(residual)}/{len(column)} exceed {max_terms}")
            print(json.dumps({"column": len(columns), "y_degree_completed": y_degree,
                              "homotopy_terms": len(row), "column_terms": len(column),
                              "remaining_terms": len(residual),
                              "elapsed_seconds": time.monotonic() - started}), flush=True)
        if residual:
            raise ArithmeticError("nonzero terminal all-meson residual")
        assert endpoint(column, delta, k, 2) == initial
        columns.append(column)
        print(json.dumps({"column_complete": len(columns) - 1, "terms": len(column),
                          "original_endpoint_equation_pass": True}), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-terms", type=int)
    parser.add_argument("--max-columns", type=int)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = run(max_terms=args.max_terms, max_columns=args.max_columns)
    if args.output:
        encoded = [
            [[list(letters), list(perm), marks, str(value)]
             for (letters, perm, marks), value in sorted(column.items())]
            for column in result
        ]
        with gzip.open(args.output, "wt") as stream:
            json.dump({"auxiliary_flavours": 18, "physical_rank": 2,
                       "all_columns_complete": True, "columns": encoded}, stream)
    print("PASS: complete stable canonical-diagram descent, including terminal physical closure.")
