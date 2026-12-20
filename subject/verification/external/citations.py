"""Check versioned pages of two external references to the marked product."""

import subprocess
import sys
from hashlib import sha256
from pathlib import Path

DOCS = {
    "2612.11948v1": (
        "66d1ed19e65978ca348f26cbe68b6d5cbcd7fc34e3b07520f63f4e72d7662a3a",
        {
            13: (
                "(2.36)",
                "[65] using Feynman diagrams with a marked edge",
                "(2.37)",
                "product satisfies for arbitrary A and B [65]",
            ),
            17: (
                "(3.6)",
                "perturbative product (2.36)",
                "defined on operator representatives",
                "partially closed series",
                "Leibniz rule (2.37)",
                "(3.7)",
            ),
            45: ("[65] B. Li, K. Liu", "2611.24160", "[66]"),
        },
    ),
    "2612.27358v1": (
        "1423db674fb781fcb8dd447782c8e344a9617fad627d51f37a7bcdedfbcad709",
        {
            7: (
                "[23] presented",
                "quantum product",
                "Accepting this completion",
                "perturbative completions are reported to exist [23, 24]",
            ),
            19: ("[23] B. Li, K. Liu", "2611.24160", "[24]"),
        },
    ),
}


def check(folder):
    for key, (digest, pages) in DOCS.items():
        path = folder / (key + ".pdf")
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Check the PDF version of {key}")
        for page, passages in pages.items():
            raw = subprocess.check_output(
                [
                    "pdftotext",
                    "-layout",
                    "-f",
                    str(page),
                    "-l",
                    str(page),
                    str(path),
                    "-",
                ],
                text=True,
            )
            text = " ".join(raw.split())
            offset = 0
            for item in passages:
                offset = text.index(item, offset) + len(item)
            print(key, "PDF page", page, "ordered anchors", len(passages))


if __name__ == "__main__":
    check(Path(sys.argv[1]))
