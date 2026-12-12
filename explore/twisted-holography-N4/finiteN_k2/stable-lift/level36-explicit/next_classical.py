"""Compute the complete next classical residual of the archived first column.

All coefficients use the exact centred letters of primary.py.  This script
does not construct a second endpoint primitive or claim a complete lift.
"""

import argparse
from collections import Counter
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path

from factor_first import unpack
import original_words
import coefficient_archive

HERE = Path(__file__).resolve().parent


def pack(poly):
    return [[list(map(list, words)), str(value)] for words, value in sorted(poly.items())]


def load(path):
    document = coefficient_archive.verify(path)
    out = {}
    for chunk in document["chunks"]:
        for (words, value), _ in coefficient_archive.records(path.parent / chunk["file"]):
            out[tuple(map(tuple, words))] = Fraction(value)
    assert len(out) == document["complete_records"]
    return out


def literal_centered_trace_zero(poly):
    return {words: value for words, value in poly.items()
            if not any(len(word) == 1 and word[0] not in
                       (original_words.AUXILIARY_Y, original_words.AUXILIARY_H)
                       for word in words)}


def compute(max_terms):
    source_path = HERE / "first-endpoint-polarized.json.gz"
    with gzip.open(source_path, "rt") as stream:
        source = unpack(json.load(stream)["primitive"])
    first_column = original_words.from_diagrams({key: -value for key, value in source.items()})
    assert len(first_column) == len(source) == 174084
    print("complete first column", len(first_column), flush=True)
    image = original_words.classical(first_column, max_terms=max_terms, progress=True)
    before_literal_trace_zero = len(image)
    image = literal_centered_trace_zero(image)
    print("complete next classical residual", len(image), flush=True)
    path = HERE / "next-classical-centred.json.gz"
    with gzip.open(path, "wt") as stream:
        stream.write('{"basis":"exact centred letters; auxiliary words as in original_words.py",')
        stream.write('"meaning":"Q of C1; C1 is minus the first-endpoint archive","coefficients":[')
        for index, key in enumerate(sorted(image)):
            if index:
                stream.write(",")
            json.dump([list(map(list, key)), str(image[key])], stream)
        stream.write("]}")
    counts = Counter(tuple(sorted(a for word in words for a in word
                                  if a not in (100, 101))) for words in image)
    manifest_path = HERE / "next-classical-manifest.json"
    archive = coefficient_archive.split(path, manifest_path)
    assert archive["complete_records"] == len(image)
    path.unlink()
    receipt = {"source_sha256": hashlib.sha256(source_path.read_bytes()).hexdigest(),
               "complete_first_column_terms": len(first_column),
               "next_classical_terms_before_literal_trace_zero": before_literal_trace_zero,
               "complete_next_classical_terms": len(image),
               "complete_physical_multiset_blocks": len(counts),
               "block_term_counts": [[list(letters), count] for letters, count in sorted(counts.items())],
               "coefficient_manifest": manifest_path.name,
               "coefficient_manifest_sha256": hashlib.sha256(manifest_path.read_bytes()).hexdigest(),
               "ordered_record_sha256": archive["ordered_record_sha256"],
               "original_affine_expansion_performed": False,
               "second_endpoint_column_constructed": False,
               "complete_level36_lift": False,
               "new_score_credit": "0"}
    (HERE / "next-classical-checks.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-terms", type=int, default=4000000)
    args = parser.parse_args()
    compute(args.max_terms)
