# Tighter brackets and a fixed-source amplitude

> **Superseded fourteen-loop numeric evidence.** The missing fifth-coefficient term is corrected in the [erratum and cold phase replay](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/research/ht-kernel-frontiers-20261220/explore/ht-frontiers/physical_even_path_obstructions/n14_complete_source_phase/C5_ERRATUM_AND_REPAIRED_PHASE.md). The old numerical brackets below are historical, not the corrected certificates. Corrected upper-branch pair results are in [the new replay](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/research/ht-kernel-frontiers-20261220/explore/ht-frontiers/physical_even_path_obstructions/n16_source_recovery_design/CORRECTED_FOUR_LOOP_CROSSINGS.md).

Using the same exact directed box, the two reciprocal-gauge boundary values satisfy
```
0.00231445 < y_low  < 0.00231803
6.59954    < y_high < 6.91817
```
The count theorem already proves uniqueness and transverse signs on the two boundary regimes. The four new endpoint checks use only rational bounds. In raw gauge parameter g₀=1/y, outward threshold brackets are (0.1445,0.1516) and (431,433).

At ξ=1000 and g₀=1 the scaled, parity-normalized signed value A(1000/3,1) lies strictly between −1.3450×10¹⁸ and −1.2995×10¹⁸. This is in the fourteen-loop stripped scale defined in ALL_G_PHASE.md, not directly comparable in amplitude scale to a differently normalized graph. The source phase rendering labels the original return and path widths; it is not an extra graph calculation.

Replay: `python check_boundary_refinement.py coefficient_box.json`. The figure source `plot_source_phases.py` uses Matplotlib.
