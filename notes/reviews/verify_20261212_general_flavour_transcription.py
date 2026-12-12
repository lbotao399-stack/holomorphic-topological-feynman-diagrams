"""Independent mathematical-transcription and source-link audit.

This verifies fidelity to the already reviewed original proof. It does not
substitute a text scan for a mathematical proof or for external peer review.
"""

import argparse
from fractions import Fraction
import hashlib
import json
from math import factorial
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]
PAPER = ROOT / "papers/III_holography"
SOURCE = ROOT / "explore/twisted-holography-N4/finiteN_k2/determinant-sector/general-flavour-endpoint/recovered_comparison.md"
SUPPLEMENT = PAPER / "sections/general_flavour_supplement.tex"
SUMMARY = PAPER / "sections/general_flavour_cohomology.tex"
RECEIPT = Path(__file__).with_name("2026-12-12-general-flavour-transcription.json")


def display_math(text):
    pattern = r"\\\[(.*?)\\\]|\\begin\{equation\}(.*?)\\end\{equation\}"
    result = []
    for match in re.finditer(pattern, text, re.S):
        value = match[1] if match[1] is not None else match[2]
        value = re.sub(r"\\(?:label|tag)\{[^}]*\}", "", value)
        value = re.sub(r"\\eqref\{eq:gf-(\d+)\}", r"(\1)", value)
        result.append(re.sub(r"\s+", "", value))
    return result


def compute():
    source = SOURCE.read_text()
    source = source[source.index("The physical rank"):source.index("## Primary sources")]
    old = json.loads((ROOT / "notes/reviews/2026-12-09-general-flavour-root-replay.json").read_text())
    source_hash = hashlib.sha256(SOURCE.read_bytes()).hexdigest()
    assert source_hash == old["source_and_archive_sha256"][str(SOURCE.relative_to(ROOT))]
    supplement, summary = SUPPLEMENT.read_text(), SUMMARY.read_text()
    assert display_math(source) == display_math(supplement)
    assert len(display_math(source)) == 77
    assert re.findall(r"\\label\{eq:gf-(\d+)\}", supplement) == [str(i) for i in range(1, 32)]
    assert re.findall(r"\\label\{supp:gf-(\d+)\}", supplement) == [str(i) for i in range(1, 13)]
    old_inline = [re.sub(r"\s+", "", value) for value in re.findall(r"\\\((.*?)\\\)", source, re.S)]
    new_inline = [re.sub(r"\s+", "", value) for value in re.findall(r"\\\((.*?)\\\)", supplement, re.S)]
    index = 0
    for value in old_inline:
        while index < len(new_inline) and new_inline[index] != value:
            index += 1
        assert index < len(new_inline), value
        index += 1
    assert len(old_inline) == 287
    bibliography = (PAPER / "references.bib").read_text()
    bib_keys = set(re.findall(r"@\w+\s*\{\s*([^,]+),", bibliography))
    cites = set()
    for text in (summary, supplement):
        for keys in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}", text):
            cites.update(keys.split(","))
    assert cites <= bib_keys, sorted(cites - bib_keys)
    paths = dict(re.findall(r"\\@namedef\{ghpath@([^}]+)\}\{([^}]+)\}",
                            (PAPER / "repo_links.tex").read_text()))
    links = sorted(set(re.findall(r"\\ghkey\{([^}]+)\}", summary + supplement)))
    checked_links = {}
    for key in links:
        assert key in paths, key
        target = ROOT / paths[key]
        assert target.is_file(), (key, target)
        checked_links[key] = {"file": paths[key], "sha256": hashlib.sha256(target.read_bytes()).hexdigest()}
    threshold_rows = []
    for k in (1, 2, 3):
        letters = (k + 1) * (k + 3)
        specht = Fraction(factorial(letters))
        for j in range(k + 3):
            specht *= Fraction(factorial(j), factorial(k + 1 + j))
        assert specht.denominator == 1
        threshold_rows.append({"N": 2, "k": k, "letters": letters,
                               "ghost_degree": 1 - (k + 1)**2,
                               "specht_dimension": specht.numerator,
                               "complete_kernel_dimension": specht.numerator**2})
    assert [row["complete_kernel_dimension"] for row in threshold_rows] == [196, 36072036, 19664397929878416]
    hashed = (SOURCE, SUPPLEMENT, SUMMARY, PAPER / "main.tex", PAPER / "supplement.tex",
              PAPER / "references.bib", PAPER / "repo_links.tex")
    return {"date": "2026-12-12", "status": "PASS",
            "scope": "Independent transcription, exact hook arithmetic and source-link audit; mathematical assessment is in the accompanying review, PDF build/layout are separately reviewed.",
            "source_matches_previously_reviewed_proof": True,
            "complete_mathematical_sections": 12,
            "complete_numbered_equations": list(range(1, 32)),
            "complete_display_math_blocks": 77,
            "original_inline_formulas_retained_in_order": 287,
            "primary_bibliography_keys": sorted(cites),
            "checked_original_source_links": checked_links,
            "exact_rank_two_thresholds": threshold_rows,
            "source_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                              for path in hashed},
            "new_B6_scientific_credit": "0", "external_referee_approval": False}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = compute()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(RECEIPT.read_text())
    print(json.dumps(result, indent=2))
