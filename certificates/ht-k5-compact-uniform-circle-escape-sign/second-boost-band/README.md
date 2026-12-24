# Strict signed K5 mean on the second abutting boost band

The same fixed labelled rational shape, original signed marked rows and true mode-one phase as the [initial continuous band](../initial-boost-band/README.md) give strict negativity on the full closed interval 1/10 <= tau <= 20/101. The exact directed phase-included enclosure is

    [-840366092559732303,-441051484688240582] / 2^96.

Together the first two bands cover the entire connected fixed-shape boost interval [0,20/101]. This is the normalized two-angle-averaged signed mean, not a sign per individual orientation, not the full remaining radial Haar integral, and not a statement for other shapes.

The exact parameter is v=(1−tau)/(1+tau)=(90/121)(1+x/10), x in [-1,1]. The 40 node evaluations and 256 rigorous between-node panels use the same independent E3 interpolation remainder below 2e-9 as the preceding band. For the real band the disk radius is less than 95851/116020 and the normalized Poisson upper bound is 211871/40338<6. The two-anchor pair bound ensures each real row is at most one and the original normalized absolute weighted sum is below 15/8. On the separate outer and inner angular annuli, use Rz=23/20 and Rw=5/4, relative denominator changes bounded by 287553/403380 and 751/996, and full degree 20. The code asserts the sum of the two geometric alias errors is below 10^-10. The strict continuum result includes both errors, not point samples alone.

Build with `g++ -O3 -std=c++17 band.cpp -lgmpxx -lgmp -o check`, then `./check > replay.log`. The clean directed cold replay exited zero and matched all logged nodes and the full continuum bounds byte for byte, SHA-256 `c9c63907a152d2d802bc8b6e1858477babe6fcb52b27cbc54fb135a49d54be17`.
