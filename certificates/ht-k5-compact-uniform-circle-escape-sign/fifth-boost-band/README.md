# Strict negative K5 mean on the fifth abutting boost band

For the same fixed physical shape, original signed rows and mode one, the mean over both angular variables is strictly negative throughout the closed band [4040/10601,51001/110050]. The common true phase-included directed bound is

    [-276384828256413877,-244659836489133178] / 2^96.

Together with the [earlier adjoining panels](../fourth-boost-band/README.md), this covers [0,51001/110050] for this fixed shape. No sign is asserted for individual placements, other shapes, or the remaining radial Haar integral.

The affine Chebyshev coordinate is v=(1−tau)/(1+tau)=(65610/161051)(1+x/10). The real boost radius is below 133648550/148351751 and the resulting scalar Poisson bound below ten. Bounding the two unmarked-site product by 10/8 and the marked-site product by one gives ample margin in the absolute weighted row bound. The outer annulus is Rz=13/12, with relative factor below 88219206/21394931 and 768 nodes; the separate inner annulus has Rw=5/4 and 256 nodes. The original half-integer powers are checked before evaluating them with directed square roots. The node aliases and the E3 degree-39 interpolation remainder are bounded separately, followed by the full 256-cell continuum check.

Build with `g++ -O3 -std=c++17 band.cpp -lgmpxx -lgmp -o check` and run `./check > replay.log`. A clean independent replay matched the complete log byte for byte, SHA-256 `887edac6b40c7dcce4c6938849cac845aec6c2a810c50c49ca271c1d8a2ae4eb`.
