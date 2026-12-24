# Strict signed K5 mean through the fourth abutting boost panel

For the same fixed shape and mode, the true signed mean after both angular integrations is strictly negative on the entire closed band [301/1030,4040/10601]. Its uniform phase-included directed interval is

    [-316822010579260272,-275836727341295083] / 2^96.

Together with the [preceding verified bands](../third-boost-band/README.md) this proves the fixed-shape angular-averaged claim on the connected interval [0,4040/10601]. It does not assert the sign at every placement, for every shape, or after integrating the remaining radial Haar variable.

Use v=(1−tau)/(1+tau)=(7290/14641)(1+x/10). The exact upper boosted radius is less than 12001351/13635040, giving a normalized real Poisson bound below 8. By the two-anchor pair bound each site row remains at most one, and the absolute weighted sum below 15/8. The two separate annuli have parameters 35/32 and 5/4, relative denominator magnification factors 52278048/16273995 and 996/245, with 512 and 256 root-of-unity nodes. The exact total alias guard is below 10^-9. Forty directed Chebyshev nodes, exact DCT, 256 interval panels and the separate E3 remainder then yield the strict continuum inequality.

Build with `g++ -O3 -std=c++17 band.cpp -lgmpxx -lgmp -o check`, then `./check > replay.log`. The complete clean replay exited zero and matched all output byte for byte, SHA-256 `2f225e507625d5d6eb48f32b04667dfa462eea4ea3b2f5732bac44154889bf00`.
