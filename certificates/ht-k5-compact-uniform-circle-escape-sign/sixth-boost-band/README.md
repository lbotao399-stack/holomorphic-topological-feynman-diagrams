# Strict negative fixed-shape K5 mean on the sixth boost panel

Across the full closed interval [51001/110050,620060/1151501] the two-angle-averaged mode-one signed observable of the same fixed rational shape, with the common true phase included, belongs to the strict uniform interval

    [-244737695733520068,-204361412834871941] / 2^96.

The earlier abutting panels therefore give a continuous negative band from zero through 620060/1151501. This is the same fixed shape after both angular averages, not a sign for every individual placement or the remaining Haar integral.

The exact outer alias uses Rz=17/16 and Nz=1024. Its real weighted row sum is at most 15/8 times 12/8; both unmarked site factors use the pair bound. The uniform outer multiplicity bound uses the full paired exponent 20. The separate inner bound uses Rw=5/4 and Nw=256. The actual signed row powers are half-integers, and no fourth roots enter the evaluation. Both full circular grids are evaluated orbit by orbit under (z,w) -> (-conj z,-conj w). It exchanges the two axial anchors, preserves the third, permutes the labelled outer sites, and leaves the signed row weights unchanged by tilt negation. Every nonfixed pair is counted twice and all four fixed pairs once. This reduces evaluations, not the alias grid orders. Forty directed Chebyshev nodes and the independent E3 ellipse remainder give the strict continuum sign after 256 directed polynomial panels.

Build with `g++ -O3 -std=c++17 band.cpp -lgmpxx -lgmp -o check`, then run `./check > replay.log`. An independent clean run exited zero and matched the complete log byte for byte, SHA-256 `306f0c10ca905edbbd867b353800516349409f17e9c9880d771fcaea4d9b4859`.
