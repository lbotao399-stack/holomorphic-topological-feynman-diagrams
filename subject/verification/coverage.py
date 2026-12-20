"""Map theorem environments in the checked foundations sources to their independent evidence."""

import re
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
SECTIONS = HERE.parent / "foundations" / "text" / "sections"
PATTERN = re.compile(
    r"\\begin\{(theorem|lemma|proposition|corollary)\}(?:\[[^\n]*?\])?\s*\\label\{([^}]+)\}"
)

# Labels rather than theorem numbers survive changes to adjacent calculations.
GROUPS = [
    (
        "CANON.md v12/graphs.md v1_counting_replay.log",
        "prop:basic prop:count prop:local",
    ),
    (
        "v12/heat.md v12/heat.log v12periods/current.md",
        "thm:uv thm:fixed thm:bdry thm:unified cor:T2limit",
    ),
    (
        "v12/vanishing.md v12/heat.log v11b_vanish_replay.log",
        "lem:traces thm:square cor:vanishing lem:column thm:dipole cor:fixedvanish thm:unifvanish prop:bdryclass",
    ),
    ("v12/heat.md v4_locality.log", "lem:elimination thm:locality"),
    (
        "v12/periods.md v4_locality.log v5_moves.log v6_periods.log",
        "prop:dressed thm:duality prop:shift",
    ),
    (
        "v12/graphs.md CANON.md v12/graphs.log",
        "prop:chain prop:ear prop:sourced-sp lem:reach-volume cor:reach-bivalent",
    ),
    (
        "v12/graphs.md v12/periods.md CANON.md v10f_reach_kernel_replay.log",
        "prop:reach-identities",
    ),
    (
        "v12/graphs.md v10a_moves_replay.log v10f_reach_kernel_replay.log",
        "lem:reach-critical thm:reach-nf prop:reach-spqr thm:reach cor:reach-kernel prop:reach-y0",
    ),
    (
        "v12/graphs.md v12/graphs.log",
        "lem:reach-states thm:reach-w cor:reach-w-core cor:reach-w prop:reach-w-obs cor:reach-w-kernel",
    ),
    (
        "v12/periods.md v11c_nspcost_replay.log",
        "prop:reach-cost prop:spcost prop:nspcost",
    ),
    (
        "v12periods/canon.md v12periods/radial.log v12periods/integer_cores.log v12periods/odd_cores.log v12periods/depth.log",
        "thm:finite thm:wheels thm:half thm:three",
    ),
    ("v12/periods.md v9_replay.log", "thm:sp cor:spkernel cor:lowloop cor:fourloop"),
    (
        "v12/periods.md v12/periods.log",
        "lem:ring-window lem:ring-weight lem:ring-monomial thm:ring",
    ),
    (
        "../evaluator/review3/bulk/periods.md ../evaluator/review3/bulk/semigroup.log",
        "lem:wordpole lem:orthant thm:allorders",
    ),
    (
        "v12/bv.md ../evaluator/review3/bulk/README.md v10b_sparsity_replay.log",
        "lem:V prop:matroid",
    ),
    (
        "v12/bv.md v12/bv.log",
        "thm:bv cor:bv prop:nilp cor:selection lem:parity thm:Qall cor:anom",
    ),
    (
        "v12/cubic.md v12/cubic.log v11d_twoloop_replay.log v11e_thetaT1_replay.log",
        "prop:G2 thm:theta lem:rank lem:weight thm:omega2 cor:anomall prop:G2T1 thm:thetaT1 thm:omega2T1",
    ),
    (
        "v12/vanishing.md v10c_dipoles_replay.log",
        "thm:A8int cor:A8int thm:A8ser cor:A8ser",
    ),
    ("INDEPENDENT.md v10d_atlas_zero_replay.log", "prop:A8atlas"),
    (
        "v12/heat.md v12/heat.log v12/bv.md v12/bv.log",
        "thm:orderedheat thm:reduced cor:correction thm:marked thm:cutoffs cor:profiles prop:transport",
    ),
    ("v12physical/wall.md v12physical/replay.log", "prop:bdrycycle prop:bdrypoly"),
    (
        "v12/graphs.md v12/vanishing.md v12/graphs.log ../physics/boundary03/corner.md",
        "prop:bdry03",
    ),
    ("CANON.md v10e_bdryhol_replay.log", "prop:bdryhol"),
    (
        "../physics/celestial/polarized.md ../physics/celestial/polarized.log",
        "prop:celgraphs",
    ),
    (
        "../physics/bps/BPS.md ../physics/bps/bps_d2.log ../physics/bps/bps_full.log v12physical/wall.md",
        "prop:bps-d2 prop:bps-full",
    ),
    ("v12physical/d8.md v12physical/replay.log", "prop:d8"),
]


def main():
    evidence = {}
    for files, labels in GROUPS:
        for name in files.split():
            assert (HERE / name).is_file(), name
        for label in labels.split():
            assert label not in evidence, label
            evidence[label] = files
    found = {}
    counts = Counter()
    for file in sorted(SECTIONS.glob("s*.tex")):
        source = re.sub(r"(?<!\\)%.*", "", file.read_text())
        hits = PATTERN.findall(source)
        assert len(hits) == len(
            re.findall(r"\\begin\{(?:theorem|lemma|proposition|corollary)\}", source)
        ), file
        for kind, label in hits:
            assert label not in found, label
            found[label] = file.name
            counts[kind] += 1
            print(file.name, kind, label, evidence[label])
    assert found.keys() == evidence.keys(), found.keys() ^ evidence.keys()
    print("Theorem environments", len(found), dict(sorted(counts.items())))
    print(
        "This checks label coverage and file presence. Proof assessment is in CANON.md."
    )


if __name__ == "__main__":
    main()
