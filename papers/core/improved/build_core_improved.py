#!/usr/bin/env python3
"""Sequential build pipeline for the improved 24-section Master PDF and 11 standalone xr-hyper chapter PDFs."""
from __future__ import annotations

import os
import pathlib
import re
import shutil
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
PDFLATEX = shutil.which("pdflatex") or "/Library/TeX/texbin/pdflatex"
DELIV = HERE / "deliverables"
CHAP_DELIV = DELIV / "chapters"
CHAP_BUILD = HERE / "build_chapters"

# Standalone chapter/part definitions:
# (slug, output_pdf_name, subtitle, start_part_counter, start_section_counter, show_part_banner, section_files, include_index)
CHAPTER_SPECS: list[tuple[str, str, str, int, int, str | None, list[str], bool]] = [
    (
        "c01_framework",
        "01_Frontmatter_and_PartA_Framework_Sec1-3.pdf",
        "Frontmatter \\& Part~A (\\S\\S1--3): Spacetime \\& Heat-Kernel Setup, Projective Electrical-Network Kernel, and Admissible Graphs",
        0,
        0,
        "Framework",
        ["s00_abstract", "s00_intro", "PART_BANNER", "s01_axioms", "s02_kernel", "s03_counting"],
        False,
    ),
    (
        "c02_methods_1",
        "02_PartB_Methods_Representation_Locality_Moves_Sec4-7.pdf",
        "Part~B.1 (\\S\\S4--7): Unified Schwinger Representation, Vanishing \\& Locality, Network Moves, and Rational Series",
        1,
        3,
        "Methods (Representation, Locality, Moves, and Series)",
        ["PART_BANNER", "s04_representation", "s04n_nonlaman", "s05_vanishing", "s06_moves", "s07_series"],
        False,
    ),
    (
        "c03_methods_2",
        "03_PartB_Methods_Periods_Evaluator_Quantization_Sec8-11.pdf",
        "Part~B.2 (\\S\\S8--11): Feynman Periods, Evaluated Kernels, Unified Evaluator, and BV Quantization",
        1,
        7,
        None,
        ["s08_periods", "s09_values", "s10_evaluator", "s11_quantization"],
        False,
    ),
    (
        "c04_theories_1_4d",
        "04_PartC_LowDim_3d_4d_Theories_Sec12-14.pdf",
        "Part~C.1 (\\S\\S12--14): Low-Dimensional Theories, 3d $\\mathcal N=2$ Spin-11 Divergence, and 4d $\\mathcal N=4$ Thresholds",
        2,
        11,
        "Theories by dimension",
        ["PART_BANNER", "s12_low", "s13_three", "s14_four"],
        False,
    ),
    (
        "c05_flagship_5d_cs",
        "05_PartC_Flagship_5d_ChernSimons_Sec15.pdf",
        "Chapter (\\S15): Five-Dimensional Chern--Simons Classification, Vogel Plane, and Formal Quantization",
        2,
        14,
        None,
        ["s15_five"],
        False,
    ),
    (
        "c06_theories_6d",
        "06_PartC_6d_Chiral_and_hCS_Sec16.pdf",
        "Chapter~16 (\\S16): Six-Dimensional $\\mathbb C^{3|2}$ All-Order Nilpotency and $\\mathbb C^3$ Holomorphic Chern--Simons",
        2,
        15,
        None,
        ["s16_six"],
        False,
    ),
    (
        "c07_flagship_8d_9d_10d",
        "07_PartC_Flagship_8d_9d_D8_10d_Sec17.pdf",
        "Chapter (\\S17): 8d $\\mathbb C^{4|1}$, 9d Twisted SYM \\& D8-Brane Triple-Trace Residuals, and 10d $\\mathbb C^5$",
        2,
        16,
        None,
        ["s17_higher"],
        False,
    ),
    (
        "c08_flagship_11d_sugra",
        "08_PartC_Flagship_11d_Twisted_Supergravity_Sec18.pdf",
        "Chapter (\\S18): Twisted Eleven-Dimensional Supergravity and $\\mathcal C_3\\wedge X_8$ Mixed-Bracket Cancellation",
        2,
        17,
        None,
        ["s18_eleven"],
        False,
    ),
    (
        "c09_flagship_holo_branes_iib",
        "09_PartD_Flagship_Holography_Branes_IIB_Sec19-21.pdf",
        "Part~D.1 (\\S\\S19--21): All-Genus Fan Polynomials, Lascoux Giant-Graviton Brane Complexes, and Type~IIB Tests",
        3,
        18,
        "Holography, branes and line defects",
        ["PART_BANNER", "s19_holography", "s20_branes", "s21_bulk"],
        False,
    ),
    (
        "c10_flagship_4d_cs_lines",
        "10_PartD_Flagship_4d_CS_Wilson_Lines_Sec22.pdf",
        "Chapter (\\S22): Ordinary and Quantum Wilson-Line Crossings in 4d Chern--Simons Theory",
        3,
        21,
        None,
        ["s22_lines"],
        False,
    ),
    (
        "c11_results_open_index",
        "11_PartE_Master_Results_OpenProblems_Index_Sec23-24.pdf",
        "Part~E (\\S\\S23--24): Master Results Catalogue, Open Problems, Index of Notation, and Bibliography",
        4,
        22,
        "Results and open problems",
        ["PART_BANNER", "s23_results", "s24_open"],
        True,
    ),
]


def run_pdflatex(tex_name: str, cwd: pathlib.Path, extra_env: dict[str, str] | None = None) -> None:
    env = os.environ.copy()
    env["max_print_line"] = "10000"
    if extra_env:
        env.update(extra_env)
    proc = subprocess.run(
        [PDFLATEX, "-interaction=nonstopmode", "-halt-on-error", tex_name],
        cwd=cwd,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    if proc.returncode != 0:
        print(f"ERROR compiling {tex_name} in {cwd}:")
        print("\n".join(proc.stdout.splitlines()[-45:]))
        raise SystemExit(1)


def audit_log_summary(log_path: pathlib.Path) -> dict[str, int]:
    text = log_path.read_text(encoding="utf-8", errors="replace")
    return {
        "errors": len(re.findall(r"^! ", text, re.MULTILINE)),
        "undef": len(re.findall(r"LaTeX Warning: (?:Reference|Citation).*undefined", text)),
        "mult": len(re.findall(r"multiply defined", text)),
        "ohbox": len(re.findall(r"Overfull \\hbox", text)),
        "ovbox": len(re.findall(r"Overfull \\vbox", text)),
        "unk_u": len(re.findall(r"Unknown unified label", text)),
    }


def collect_local_labels(stems: list[str]) -> set[str]:
    labs: set[str] = set()
    expanded = list(stems)
    if "s17_higher" in expanded and "s17n_nine" not in expanded:
        expanded.append("s17n_nine")
    if "s00_intro" in expanded and "s00_matrix" not in expanded:
        expanded.append("s00_matrix")
    for st in expanded:
        if st == "PART_BANNER":
            continue
        p = HERE / "sections" / f"{st}.tex"
        if p.exists():
            labs |= set(re.findall(r"\\label\{([^}]*)\}", p.read_text(encoding="utf-8")))
    return labs


def write_filtered_aux(main_aux_text: str, drop_labels: set[str], dest: pathlib.Path) -> None:
    kept: list[str] = []
    for line in main_aux_text.splitlines():
        m = re.match(r"\\newlabel\{([^}]*)\}", line)
        if m:
            base = m.group(1)
            if base in drop_labels or (base.endswith("@cref") and base[:-5] in drop_labels):
                continue
        if line.startswith("\\@input{") or line.startswith("\\bibcite{"):
            continue
        kept.append(line)
    dest.write_text("\n".join(kept) + "\n", encoding="utf-8")


def write_chapter_bib(chap_aux: pathlib.Path, dest: pathlib.Path) -> None:
    cited: set[str] = set()
    if chap_aux.exists():
        for line in chap_aux.read_text(encoding="utf-8", errors="ignore").splitlines():
            for m in re.finditer(r"\\citation\{([^}]*)\}", line):
                cited.update(k.strip() for k in m.group(1).split(",") if k.strip())
    srcs = [(HERE / "bibliography_used.tex").read_text(encoding="utf-8")]
    items: list[tuple[str, str]] = []
    seen: set[str] = set()
    for s in srcs:
        for chunk in re.split(r"(?=\\bibitem\{)", s):
            m = re.match(r"\\bibitem\{([^}]*)\}", chunk)
            if not m:
                continue
            key = m.group(1)
            body = chunk.split("\\IfFileExists")[0].split("\\end{thebibliography}")[0].rstrip()
            if key in cited and key not in seen:
                items.append((key, body))
                seen.add(key)
    if not items:
        dest.write_text("", encoding="utf-8")
    else:
        dest.write_text(
            "\\begin{thebibliography}{99}\\small\n" + "\n".join(b for _, b in items) + "\n\\end{thebibliography}\n",
            encoding="utf-8",
        )


def build_master() -> None:
    DELIV.mkdir(parents=True, exist_ok=True)
    CHAP_DELIV.mkdir(parents=True, exist_ok=True)

    subprocess.run(["latexmk", "-pdf", "-interaction=nonstopmode", "-halt-on-error",
                    "main.tex"], cwd=HERE, check=True)
    stats = audit_log_summary(HERE / "main.log")
    shutil.copy2(HERE / "main.pdf", DELIV / "00_HT_Feynman_Core_Improved.pdf")
    print(f"[Master] -> deliverables/00_HT_Feynman_Core_Improved.pdf | stats={stats}")


def build_chapters() -> None:
    main_aux_text = (HERE / "main.aux").read_text(encoding="utf-8", errors="replace")
    CHAP_BUILD.mkdir(parents=True, exist_ok=True)

    for slug, pdf_name, subtitle, part_c, sec_c, part_banner, stems, inc_index in CHAPTER_SPECS:
        cdir = CHAP_BUILD / slug
        cdir.mkdir(parents=True, exist_ok=True)

        local_labs = collect_local_labels(stems)
        part_lab = f"part:{chr(ord('A') + part_c)}"
        if part_banner:
            local_labs.add(part_lab)
        if inc_index:
            local_labs.update(re.findall(r"\\label\{([^}]*)\}", (HERE / "appendix_notation.tex").read_text()))
        write_filtered_aux(main_aux_text, local_labs, cdir / "ext_main.aux")

        tex_lines = [
            r"\def\CoreDir{../../}",
            r"\input{../../preamble}",
            r"\externaldocument{ext_main}[../00_HT_Feynman_Core_Improved.pdf]",
            r"\title{\vspace{-2.5em}\textbf{\ArticleTitle}\\[4pt]"
            + r"{\large\normalfont\itshape "
            + subtitle
            + r"}}",
            r"\begin{document}",
            r"\maketitle",
            f"\\setcounter{{part}}{{{part_c}}}",
            f"\\setcounter{{section}}{{{sec_c}}}",
        ]
        for st in stems:
            if st == "PART_BANNER" and part_banner:
                tex_lines.append(f"\\part{{{part_banner}}}\\label{{{part_lab}}}")
            elif st != "PART_BANNER":
                tex_lines.append(f"\\input{{../../sections/{st}}}")

        if inc_index:
            tex_lines.append(r"\begin{proseexempt}")
            tex_lines.append(r"\clearpage\appendix\input{../../appendix_notation}\clearpage")
            tex_lines.append(r"\input{../../bibliography_used}")
            tex_lines.append(r"\end{proseexempt}")
        else:
            tex_lines.append(r"\begin{proseexempt}")
            tex_lines.append(r"\IfFileExists{chapter_bib.tex}{\input{chapter_bib}}{}")
            tex_lines.append(r"\end{proseexempt}")

        tex_lines.append(r"\end{document}")
        (cdir / "chapter.tex").write_text("\n".join(tex_lines) + "\n", encoding="utf-8")

        extra_env = {"TEXINPUTS": f".:{HERE}:{HERE / 'macros'}:"}
        (cdir / "chapter_bib.tex").write_text("", encoding="utf-8")
        run_pdflatex("chapter.tex", cdir, extra_env=extra_env)
        if not inc_index:
            write_chapter_bib(cdir / "chapter.aux", cdir / "chapter_bib.tex")
        run_pdflatex("chapter.tex", cdir, extra_env=extra_env)
        run_pdflatex("chapter.tex", cdir, extra_env=extra_env)

        stats = audit_log_summary(cdir / "chapter.log")
        shutil.copy2(cdir / "chapter.pdf", CHAP_DELIV / pdf_name)
        print(f"[Chapter] {pdf_name} | stats={stats}")


if __name__ == "__main__":
    os.chdir(HERE)
    build_master()
    if "--master" not in sys.argv:
        build_chapters()
    for log in [HERE / "main.log"] + ([] if "--master" in sys.argv else
                                    [CHAP_BUILD / spec[0] / "chapter.log" for spec in CHAPTER_SPECS]):
        if any(audit_log_summary(log).values()):
            raise SystemExit(f"Please inspect {log}: {audit_log_summary(log)}")
