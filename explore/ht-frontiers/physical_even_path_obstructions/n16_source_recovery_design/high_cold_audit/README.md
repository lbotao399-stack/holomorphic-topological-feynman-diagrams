# Frozen 14-loop cold audit of 16-loop high reconstruction

Copy this source-only packet to any directory and use Python 3, with assertions enabled:

    sha256sum -c SHA256SUMS
    python3 replay.py --prereq-root PREREQ_ROOT

Recreate the prerequisite tree inside any chosen PREREQ_ROOT using the published predecessor research artifacts. Paths in input_sha256.json are relative staging keys, not filesystem roots. Use identical reconstructed bytes, not output boxes or numerical substitutes. The whitelist of 24 hashes is the exact union of the 20 high/fixed-source dependencies (16-loop high_pins.json), the three additional frozen 14-loop low source arrays (14-loop source-only part2_digests/directed.sha256), and the static original 14-loop pilot log (14-loop source-only SHA256SUMS). The overlapping fourth low numerator (k=3) is checked to have the same pin in both manifests. Every listed file is consumed and checked by exact hash. The formula file recipe.json is the pinned 16-loop high reconstruction recipe, copied by matching SHA.

The audit uses exact rational arithmetic without a numerical quadrature or any newly prepared raw data. At each of three frozen widths from the 14-loop replay it independently removes the compact determinant and Bernstein 9-dilation, restores the common a^(-23/2)d^(-7) measure, undoes the finite-count 10^28 r^-7 convention, and reconstructs the high coefficients using Newton divided differences after subtracting the double-node limiting jet. All eight 14-loop channels must then match the independently frozen compact Wick oracle at both good primes, and all three exact F3+Q3 anchor equalities must hold. The 16-loop five high formulas are compared against the independently evaluated Hermite rule. Each heat moment E[(1000+V8)^k], k=0,...,7, is checked via the finite endpoint antiderivative of the eight-uniform cube integral, independently of the original repeated moment convolution.

This is a source normalization/chart/high recipe replay on frozen predecessor data. It does not open or build the 16-loop raw lattice, evaluate the finished 16-loop exact anchor, or establish physical phase thresholds.
