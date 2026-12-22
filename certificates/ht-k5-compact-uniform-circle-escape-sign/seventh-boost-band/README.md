# Strict negative fixed-shape K5 mean on the seventh boost panel

Across the full closed interval [620060/1151501,7352101/12135070] the two-angle-averaged mode-one signed observable of the same fixed rational shape, with the common true phase included, belongs to the strict uniform interval

    [-204482673998816505,-160878488043132795] / 2^96.

The earlier abutting panels therefore give a continuous negative band from zero through 7352101/12135070. This is the same fixed shape after both angular averages, not a sign for every individual placement or the remaining Haar integral.

The exact outer alias uses Rz=18/17 and Nz=768. Its real weighted row sum is at most 15/8; opposite-anchor product at most 1/4 and each scalar Poisson factor below 15. At each template site at most one anchor is within pi/4 of the boosted angle, so the hot paired exponent sums to at most 11 and the cold part to at least 9. The smaller cold factor is 34/31. The bound uses separate annuli. The separate inner bound uses Rw=5/4 and Nw=256. The actual signed row powers are half-integers, and no fourth roots enter the evaluation. Both full circular grids are evaluated orbit by orbit under (z,w) -> (-conj z,-conj w). It exchanges the two axial anchors, preserves the third, permutes the labelled outer sites, and leaves the signed row weights unchanged by tilt negation. Every nonfixed pair is counted twice and all four fixed pairs once. This reduces evaluations, not the alias grid orders. Forty directed Chebyshev nodes and the independent E3 ellipse remainder give the strict continuum sign after 256 directed polynomial panels.

Build with `g++ -O3 -std=c++17 band.cpp -lgmpxx -lgmp -o check`, then run `./check > replay.log`. An independent clean run exited zero and matched the complete log byte for byte, SHA-256 `77eab7074ab977a526532bc2f40d2d07d1944a11639c156e1a13d3bcb6185bc0`.
