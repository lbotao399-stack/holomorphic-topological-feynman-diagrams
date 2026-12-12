"""Reproducible full proof transcription; no mathematical section is omitted."""

import hashlib
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[3]
PAPER = ROOT / "papers/III_holography"
SOURCE = ROOT / "explore/twisted-holography-N4/finiteN_k2/determinant-sector/general-flavour-endpoint/recovered_comparison.md"
OUTPUT = PAPER / "sections/general_flavour_supplement.tex"


def generate():
    text = SOURCE.read_text()
    body = text[text.index("The physical rank"):text.index("## Primary sources")].strip()
    assert re.findall(r"\\tag\{(\d+)\}", body) == [str(i) for i in range(1, 32)]
    sections = re.findall(r"^## (\d+)\. (.*)$", body, re.M)
    assert [number for number, _ in sections] == [str(i) for i in range(1, 13)]

    # External source pointers stay explicit before local section references
    # are converted into cross-references within this supplementary proof.
    substitutions = {
        "by Cheng–Kwon–Lam, Section 2.3": r"by \cite[\S2.3]{ChengKwonLam2008}",
        "Use Cheng–Kwon–Lam's Casimir normalization from Section 3.":
            r"Use the Casimir normalization of \cite[\S3]{ChengKwonLam2008}.",
        "The precise input from Cheng–Kwon–Lam is the following":
            r"The precise input from \cite{ChengKwonLam2008} is the following",
        "by Cheng–Kwon–Lam,\nCorollary 5.1":
            r"by \cite[Corollary~5.1]{ChengKwonLam2008}",
        "Akin–Weyman, equation (4')":
            r"\cite[equation~(4')]{AkinWeyman1997}",
        "Akin–Weyman,\nTheorem 4.4":
            r"\cite[Theorem~4.4]{AkinWeyman1997}",
        "supertranspose duality of Akin–Weyman, equations (47)–(48)":
            r"supertranspose duality of \cite[equations~(47)--(48)]{AkinWeyman1997}",
        "duality construction of Section 2":
            r"duality construction of \cite[\S2]{AkinWeyman1997}",
        "Raicu–Weyman, Section 2.3 and Theorem 3.1":
            r"\cite[\S2.3 and Theorem~3.1]{RaicuWeyman2017}",
        "Raicu–Weyman, Lemma 3.3":
            r"\cite[Lemma~3.3]{RaicuWeyman2017}",
        chr(96) + "../../stable-proof/stable_proof.tex" + chr(96) + ", also written in Paper III,\nSupplement S.3":
            r"Section~\ref{supp:stable}",
    }
    for old, new in substitutions.items():
        assert old in body, old
        body = body.replace(old, new)
    body = re.sub(r"^## (\d+)\. (.*)$",
                  lambda m: r"\subsection{" + m[2] + "}\n" + r"\label{supp:gf-" + m[1] + "}",
                  body, flags=re.M)
    for number in range(1, 13):
        body = body.replace("Section " + str(number) + " ",
                            r"Section~\ref{supp:gf-" + str(number) + "} ")
        body = body.replace("Section " + str(number) + ".",
                            r"Section~\ref{supp:gf-" + str(number) + "}.")
    body = body.replace("Sections 1–11", r"Sections~\ref{supp:gf-1}--\ref{supp:gf-11}")
    body = body.replace("Section 10 in", r"Section~\ref{supp:gf-10} in")
    body = body.replace("Section 9 proves", r"Section~\ref{supp:gf-9} proves")

    def display(match):
        formula = match[1]
        tags = re.findall(r"\\tag\{(\d+)\}", formula)
        if not tags:
            return match[0]
        assert len(tags) == 1
        formula = re.sub(r"\s*\\tag\{\d+\}", "", formula).strip()
        return ("\\begin{equation}\\label{eq:gf-" + tags[0] + "}\n" +
                formula + "\n\\end{equation}")
    body = re.sub(r"\\\[\s*(.*?)\s*\\\]", display, body, flags=re.S)
    body = re.sub(r"(?<!\\)\((\d+)\)",
                  lambda m: r"\eqref{eq:gf-" + m[1] + "}" if 1 <= int(m[1]) <= 31 else m[0],
                  body)
    for literal in ("L=0", "N=0", "c=0", "g=0", "r=Nk", "k(k+1)/2", "T=0", "-2NL"):
        body = body.replace("(" + literal + ")", r"\(" + literal + r"\)")
    body = body.replace("−36", r"\(-36\)")
    body = body.replace("–", "--").replace("—", "---")
    assert chr(96) not in body
    assert body.count(r"\label{eq:gf-") == 31
    assert body.count(r"\label{supp:gf-") == 12

    header = r"""\section{Arbitrary auxiliary flavour number: the full original comparison}
\label{supp:general-flavour}

This section supplies the complete argument for
Theorem~\ref{thm:general-flavour} and Theorem~\ref{conj:onset}
of the main text. It retains the original relative equations,
the induced linear maps, every nonlinear connecting map and the
zero-rank case. The polynomial model below is a chain isomorphism
after finite elimination of the original complex; its coordinates
do not assign numerical values to uncomputed physical diagrams.
The full proof source and its independent review are linked by
\ghkey{general-flavour-proof}{\cert{recovered_comparison.md}} and
\ghkey{general-flavour-review}{\cert{general-flavour review}}.

"""
    OUTPUT.write_text(header + body + "\n")
    receipt = {
        "source": str(SOURCE.relative_to(ROOT)),
        "source_sha256": hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
        "output": str(OUTPUT.relative_to(ROOT)),
        "output_sha256": hashlib.sha256(OUTPUT.read_bytes()).hexdigest(),
        "complete_mathematical_subsections": 12,
        "all_numbered_equations_retained": list(range(1, 32)),
        "changes": ["LaTeX section/equation labels", "explicit bibliography references",
                    "internal cross-references", "typographical punctuation"],
    }
    (PAPER / "verification/general-flavour-transcription.json").write_text(
        json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    generate()
